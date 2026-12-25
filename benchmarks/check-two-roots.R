#!/usr/bin/env Rscript
# R_LIBS=... Rscript --vanilla benchmarks/check-two-roots.R output.csv
# Analytic checks on disconnected blocks. Run separately from timing.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
options(eigencore.threads = 1L, eigencore.require_completeness = TRUE)

two_roots <- function(n, small, gap, kind, variant) {
  seed <- as.integer(330102 + 5 * n + match(kind, c("LA", "SA", "LM")) + 41 * variant)
  set.seed(seed)
  u <- c(rep(1 / sqrt(n - small), n - small), numeric(small))
  v <- c(numeric(n - small), rep(1 / sqrt(small), small))
  if (variant == 2L) {
    u <- rnorm(n)
    u[(n - small + 1L):n] <- 0
    v <- rnorm(n)
    v[seq_len(n - small)] <- 0
  } else if (variant == 3L) {
    u <- rank(runif(n))
    u[(n - small + 1L):n] <- 0
  }
  if (variant != 1L) {
    u <- u / sqrt(sum(u^2))
    v <- v / sqrt(sum(v^2))
  }
  second <- (if (kind == "LM") -1 else 1) * (1 - gap)
  A <- tcrossprod(u) + second * tcrossprod(v)
  noise <- c(0, 1e-4, .008)[variant]
  if (noise > 0) {
    # P D P with P = I - uu' - vv'. This preserves both roots and
    # confines every other eigenvalue to [-noise, noise].
    d <- runif(n, -noise, noise)
    w <- diag(d) - tcrossprod(u, d * u) - tcrossprod(v, d * v)
    A <- A + w - tcrossprod(w %*% u, u) - tcrossprod(w %*% v, v)
    A <- (A + t(A)) / 2
  }
  scale <- (if (kind == "SA") -1 else 1) * 2^c(0, -190, 170)[variant]
  target <- switch(kind, LA = largest(), SA = smallest(), LM = largest_magnitude())
  fit <- eig_partial(scale * A, 1L, target, seed = seed + 3109L,
                     allow_dense_fallback = "never")
  trial <- fit$restart$edge_trial
  cert <- fit$certificate
  proof <- cert$completeness
  pair_steps <- if (is.null(trial$pair_steps)) 0L else trial$pair_steps
  theta <- fit$values[[1L]] / scale
  x <- fit$vectors[, 1L]
  res <- sqrt(sum((A %*% x - theta * x)^2))
  error <- if (kind == "LM" && gap == 0) abs(abs(theta) - 1) else abs(theta - 1)
  alignment <- abs(sum(x * u))
  stopifnot(isTRUE(cert$passed), error < 1e-8, res <= 2e-8,
            abs(cert$residuals / abs(scale) - res) < 1e-12,
            gap == 0 || alignment > .9999,
            trial$steps <= fit$plan$controls$max_subspace,
            pair_steps + trial$single_steps <= trial$steps,
            trial$steps + trial$residual_checks + trial$probe_columns <= fit$operator_columns)
  counted <- identical(proof$proof, "frobenius_separation")
  if (gap == 0) stopifnot(!counted)
  if (trial$accepted && pair_steps > 0L) {
    stopifnot(counted, pair_steps %in% seq(3L, 11L, 2L),
              trial$steps + trial$residual_checks + trial$probe_columns == fit$operator_columns)
    inner <- proof$interior
    stopifnot(length(inner$values) == 1L,
              abs(inner$values - scale * second) <= inner$rho,
              abs(inner$values - fit$values) > inner$rho + proof$rho)
  }
  data.frame(n, small, gap, kind, variant, scale, seed, noise,
             pass = cert$passed, status = cert$target_completeness, counted,
             accepted = trial$accepted, steps = trial$steps, single = trial$single_steps,
             pair_steps, checks = trial$residual_checks, products = fit$matvecs,
             columns = fit$operator_columns, error, res, alignment)
}

rows <- list()
for (blocks in list(c(1040L, 16L), c(1041L, 42L), c(1181L, 71L), c(1507L, 91L))) {
  for (gap in c(.5, .045, 1.2e-4, 2.8e-6, 0)) {
    for (kind in c("LA", "SA", "LM")) {
      for (variant in seq_len(if (gap == 0) 1L else 3L)) {
        rows[[length(rows) + 1L]] <- two_roots(blocks[1], blocks[2], gap, kind, variant)
      }
    }
  }
}
out <- do.call(rbind, rows)
write.csv(out, args[1], row.names = FALSE)
print(with(out, table(gap, accepted, pair_steps > 0)))
cat(nrow(out), "solves, maximum error", max(out$error), "maximum residual", max(out$res), "\n")

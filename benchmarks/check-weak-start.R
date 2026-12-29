#!/usr/bin/env Rscript
# R_LIBS=... Rscript --vanilla benchmarks/check-weak-start.R output.csv
# Construct the spectrum *after* observing the random start. This deliberately
# adverse test measures neither failure rates on random data nor speed.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
out <- args[1L]
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
options(eigencore.threads = 1L, eigencore.require_completeness = TRUE,
        eigencore.completeness_inertia_seconds = 0,
        eigencore.completeness_inertia_ratio = 0)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

n <- 2048L
walsh <- function(x) {
  h <- 1L
  while (h < n) {
    dim(x) <- c(h, 2L, n %/% (2L * h))
    a <- x[, 1L, ]
    b <- x[, 2L, ]
    x[, 1L, ] <- a + b
    x[, 2L, ] <- a - b
    h <- 2L * h
  }
  as.vector(x)
}
index <- outer(0:(n - 1L), 0:(n - 1L), bitwXor) + 1L
u <- rep(c(-1, 1), n / 2) / sqrt(n)
reflect <- function(x) x - 2 * sum(x * u) * u

exercise <- function(id, run, third = FALSE) {
  gap <- 2^c(-25, -21, -17, -13, -10, -7)[(id - 1L) %% 6L + 1L]
  edge <- if (id %% 2L) 1 else -1
  bulk <- c(.9, .98, .998)[(id - 1L) %/% 6L %% 3L + 1L]
  side <- c(-1, 1)[(id - 1L) %/% 18L %% 2L + 1L]
  scale <- 2^c(-50, 0, 50)[(id - 1L) %% 3L + 1L]
  use_walsh <- id <= 36L
  coordinates <- if (use_walsh) function(x) walsh(x) / sqrt(n) else reflect
  seed <- 27107L + 373L * id + run
  set.seed(seed)
  start <- abs(coordinates(rnorm(n)))
  i <- which.min(start)
  j <- which.max(start)
  set.seed(id + 15193L)
  d <- round(runif(n, -bulk, bulk) * 2^28) / 2^28
  d[c(i, j)] <- edge * c(1, side * (1 - gap))
  if (third) {
    # A visible interior root on the same side as the hidden leader
    # can make both extremes of the small projection look converged.
    order_start <- order(start)
    d[order_start[n - 1L]] <- edge * (1 - c(.0005, .002, .008, .02)[(run - 1L) %% 4L + 1L])
    d[order_start[n - 2L]] <- -edge * .945
  }
  # Q diag(d) Q' with either Walsh sign products or a Householder reflector.
  if (use_walsh) {
    A <- matrix(walsh(d)[index] / n, n, n)
  } else {
    du <- d * u
    H <- tcrossprod(u, 2 * du - 2 * sum(u * du) * u)
    A <- diag(d) - (H + t(H))
  }
  A <- A * scale
  stopifnot(isSymmetric(A, tol = 0), which.max(abs(d)) == i,
            start[i] < .01 * start[j])
  targets <- list(largest_magnitude())
  if (!third) targets[[2L]] <- if (edge > 0) largest() else smallest()
  for (target in targets) {
    fit <- eig_partial(A, 1L, target, tol = 1e-8, seed = seed,
                       allow_dense_fallback = "never")
    x <- coordinates(drop(fit$vectors))
    value <- fit$values[1L] / scale
    residual <- sqrt(sum(((d - value) * x)^2))
    alignment <- abs(x[i])
    e <- fit$restart$edge_trial
    cert <- fit$certificate
    row <- data.frame(id, run, seed, third, target = target$kind, use_walsh, gap, bulk,
                      side, scale, edge, value, residual, alignment,
                      leading = start[i], runner_up = start[j],
                      passed = cert$passed, status = cert$target_completeness,
                      accepted = e$accepted, steps = e$steps, single = e$single_steps,
                      corrections = e$corrections, cg = e$cg_steps, screen = e$screen_steps,
                      probe = e$probe_columns, products = fit$operator_columns)
    write.table(row, out, append = file.exists(out), col.names = !file.exists(out),
                row.names = FALSE, sep = ",")
    stopifnot(isTRUE(cert$passed), cert$tolerance == 1e-8, e$factorizations == 0L,
              fit$plan$controls$max_subspace == 320L,
              e$probe_tolerance == 1e-8 / 2^20, e$corrections <= 3L,
              e$steps <= 384L, e$steps - e$cg_steps <= fit$plan$controls$max_subspace,
              e$cg_steps <= e$single_steps, e$single_steps <= e$steps,
              e$screen_steps <= 192L, e$screen_steps <= e$probe_columns,
              fit$operator_columns >= e$steps + e$probe_columns + e$residual_checks,
              abs(value - edge) < 1e-10, abs(sum(x^2) - 1) < 1e-10,
              alignment > 1 - 1e-7, residual < 1e-9)
  }
}
for (id in seq_len(72L)) {
  for (run in 1:2) exercise(id, run)
  if (id %% 12L == 0L) cat("Finished", id, "of 72 spectra\n")
}
# Extend both close same-sign gaps with independent starts. On the
# opposite side vary the third root's distance as well as the start.
for (id in c(19, 20, 25, 26, 31, 32, 55, 56, 61, 62, 67, 68)) {
  for (run in 3:12) exercise(id, run)
}
for (base in c(0, 6, 12, 36, 42, 48)) {
  for (id in base + 1:4) for (run in 3:10) exercise(id, run, third = TRUE)
}
z <- read.csv(out)
stopifnot(nrow(z) == 720L, !anyDuplicated(z[c("seed", "target")]))
print(with(z, table(target, status, accepted)))
print(range(z$residual))
print(range(z$alignment))

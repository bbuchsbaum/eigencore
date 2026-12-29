#!/usr/bin/env Rscript
# R_LIBS=... Rscript --vanilla benchmarks/check-concentrated-edge.R output.csv
# Supply --extended when the tested build uses single-threaded Linux arm64
# OpenBLAS. Other configurations must respect the ordinary packing limit.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2, !file.exists(args[1L]),
          length(args) == 1L || args[2L] == "--extended",
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
extended <- length(args) == 2L
options(eigencore.threads = 1L, eigencore.completeness_inertia_seconds = 0,
        eigencore.completeness_inertia_ratio = 0)
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")

# Prescribe the first column norm. The eigenvectors in Q have no coordinate
# in the null space. Both signs and all multiplicities are known exactly.
spectra <- list(isolated = (1:24)^-1.31, mixed = (-1)^(0:23) * (1:24)^-1.14,
                close = c(1, 1 - 2^-12, (3:24)^-.81),
                tied = c(1, 1, (3:24)^-.83),
                opposite = c(1, -2.5, (3:24)^-1.1))
exercise <- function(n, name, sign) {
  values <- sign * spectra[[name]]
  seed <- 126738L + n * 27L + 1349L * match(name, names(spectra))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  Q <- rbind(0, qr.Q(qr(matrix(rnorm((n - 1L) * length(values)), n - 1L))))
  Q[1L, 1L] <- .11
  Q[-1L, 1L] <- sqrt(1 - .11^2) * Q[-1L, 1L]
  d <- c(values, numeric(n - length(values)))
  center <- mean(d)
  spread <- sqrt(sum((d - center)^2))
  A <- tcrossprod(sweep(Q, 2L, values, "*"), Q)
  A <- (A + t(A)) / 2
  b <- max(sqrt(colSums(A^2)))
  stopifnot(b * sqrt(n) > 2 * spread, b < .2 * spread,
            abs(center) * sqrt(n) < .5 * spread)

  # Prevent the fallback solver from hiding a change in the switch point.
  # The mixed and isolated starts have a large first component. Even an
  # excellent Ritz vector at the opposite edge must not enable the switch.
  v <- Q[, 1L] + Q[, 2L] / 2 + Q[, 3L] / 3 + Q[, 7L] / 7 + Q[, 9L] / 9
  kind <- if (sign > 0) 1L else 2L
  direct <- function(limit = 256L, which = kind, tol = 1e-9) {
    z <- .Call(eigencore:::eigencore_lanczos_dense_edge,
               A, v, limit, which, tol, b, c(center, spread), FALSE)
    x <- attr(z, "edge_trial")
    stopifnot(x$steps <= limit, z$operator_bytes_allocated <= 33.5 * 2^20,
              z$operator_columns == x$steps + x$probe_columns + x$residual_checks)
    x
  }
  trial <- direct()
  if (n > 3452L) {
    should_pack <- extended && n <= 4096L && name %in% c("isolated", "mixed")
    stopifnot((trial$single_steps > 0L) == should_pack)
    if (should_pack) {
      stopifnot(trial$single_steps == trial$steps - 3L,
                direct(255L)$single_steps == 0L, direct(which = 3L)$single_steps == 0L,
                direct(tol = 1e-11)$single_steps == 0L)
    }
  }

  # The public call gets its own random start. Test against the generating
  # eigenspace and the original matrix, independent of the trial diagnostics.
  target <- if (sign > 0) largest() else smallest()
  scale <- 2^c(-48L, 0L, 48L)[1L + n %% 3L]
  fit <- eig_partial(scale * A, 1L, target, seed = seed + 1177L,
                     allow_dense_fallback = "never", tol = 1e-8)
  edge <- fit$restart$edge_trial
  cert <- fit$certificate
  x <- fit$vectors
  value <- fit$values[[1L]] / scale
  err <- abs(value - sign)
  basis <- Q[, values == sign, drop = FALSE]
  angle <- sqrt(sum((x - basis %*% crossprod(basis, x))^2))
  residual <- sqrt(sum((A %*% x - value * x)^2))
  counted <- identical(cert$completeness$proof, "frobenius_separation")
  stopifnot(isTRUE(cert$passed), err < 1e-9, residual < 1e-8,
            abs(sum(x^2) - 1) < 1e-10, angle < 1e-5, name != "tied" || !counted,
            fit$operator_columns >= edge$steps + edge$probe_columns + edge$residual_checks)
  if (n > 3452L && edge$single_steps > 0L) {
    stopifnot(extended, n <= 4096L, name %in% c("isolated", "mixed"),
              edge$single_steps == edge$steps - 3L)
  }
  data.frame(n, name, sign, scale, seed, direct_packed = trial$single_steps,
             counted, status = cert$target_completeness, error = err, residual, angle,
             packed = edge$single_steps, steps = edge$steps, products = fit$operator_columns)
}

for (n in c(3452L, 3453L, 3637L, 3999L, 4096L, 4097L)) {
  for (name in names(spectra)) for (sign in c(1, -1)) {
    row <- exercise(n, name, sign)
    out <- args[1L]
    write.table(row, out, append = file.exists(out), col.names = !file.exists(out),
                row.names = FALSE, sep = ",")
  }
  cat("Checked", n, "\n")
}

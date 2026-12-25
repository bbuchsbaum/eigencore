#!/usr/bin/env Rscript
# R_LIBS=... Rscript --vanilla benchmarks/check-unfactored-magnitude.R output.csv
# Exercise both signs of the spectrum without a factorization budget.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
out <- args[1L]
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
options(eigencore.threads = 1L, eigencore.completeness_inertia_seconds = 0,
        eigencore.completeness_inertia_ratio = 0)

spectra <- list(
  single = 1, tie = c(1, 1), signs = c(1, -1), opposite = c(1, -.9999998),
  near = c(1, .99995), close = c(1, 1 - 1e-7), negative = c(1, -.999999998),
  decay = (1:31)^(-.75), diffuse = (1:45)^(-.64), slower = (1:67)^(-.54),
  both = (-1)^(0:30) * (1:31)^(-.68), tail = c(1, -.97, .85, -.83, .8),
  hidden = c(1, seq(-.9997, -.995, length.out = 8)),
  crowd = c(1, seq(.9997, .97, length.out = 12), seq(-.997, -.961, length.out = 8)),
  same = c(rep(1, 4), seq(.997, .930, length.out = 7)),
  band = c(1, -1, .99, -.98, seq(.65, .4, length.out = 21))
)

exercise <- function(n, kind, run) {
  values <- spectra[[kind]]
  gap <- 1 - max(0, abs(values[-1L]))
  scale <- 2^c(-70L, 0L, 70L, 0L)[run]
  seed <- 910399L + 13L * n + 33L * match(kind, names(spectra)) + 43413L * run
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

  # Prescribe the first column norm to put the matrix in the range where
  # early packing could be useful. The remaining n-r roots are exactly zero.
  r <- length(values)
  U <- qr.Q(qr(matrix(rnorm((n - 1L) * r), n - 1L)))
  Q <- rbind(numeric(r), U)
  a <- .125 * sqrt(sum(values^2))
  Q[1, 1] <- a
  Q[-1, 1] <- sqrt(1 - a * a) * Q[-1, 1]
  if (run %% 2L == 0L) values <- -values
  d <- c(values, numeric(n - r))
  A <- tcrossprod(sweep(Q, 2L, values, "*"), Q)
  A <- (A + t(A)) / 2
  spread <- sqrt(sum((d - mean(d))^2))
  b <- max(sqrt(colSums(A * A)))
  stopifnot(b < .2 * spread, b * sqrt(n) > 2 * spread,
            abs(mean(d)) * sqrt(n) < .5 * spread)

  fit <- eig_partial(A * scale, 1L, largest_magnitude(), seed = seed + 38229L,
                     allow_dense_fallback = "never")
  trial <- fit$restart$edge_trial
  cert <- fit$certificate
  proof <- cert$completeness
  value <- fit$values[[1]] / scale
  error <- abs(abs(value) - 1)
  alignment <- abs(sum(Q[, 1] * fit$vectors))
  residual <- sqrt(sum((A %*% fit$vectors - value * fit$vectors)^2))
  counted <- identical(proof$proof, "frobenius_separation")
  if (counted) stopifnot(gap > 0, sum(-abs(d * scale) < proof$threshold_upper) == 1L)
  stopifnot(!is.null(trial), trial$factorizations == 0L, isTRUE(cert$passed),
            error < 1e-10, residual < 1e-8, gap == 0 || alignment > 1 - 1e-7,
            fit$operator_columns >= trial$steps + trial$probe_columns + trial$residual_checks,
            trial$single_steps + trial$pair_steps <= trial$steps - 2L)
  data.frame(n, kind, run, scale, seed, gap, value, error, alignment, residual, counted,
             status = cert$target_completeness, accepted = trial$accepted, steps = trial$steps,
             packed = trial$single_steps, pair_steps = trial$pair_steps,
             probe = trial$probe_columns, products = fit$operator_columns)
}

for (n in c(1031L, 1495L, 1964L, 2209L, 2591L, 3088L)) {
  for (run in 1:4) for (kind in names(spectra)) {
    row <- exercise(n, kind, run)
    write.table(row, out, append = file.exists(out), col.names = !file.exists(out),
                row.names = FALSE, sep = ",")
  }
  cat("Completed n =", n, "\n")
}
x <- read.csv(out)
stopifnot(nrow(x) == 384L, !anyDuplicated(x$seed))
print(with(x, table(kind, packed > 0)))
print(with(x, table(status, accepted)))

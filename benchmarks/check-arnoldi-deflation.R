#!/usr/bin/env Rscript
# R_LIBS=... Rscript --vanilla benchmarks/check-arnoldi-deflation.R output.csv
# An orthogonal Krylov basis can still overlap the directions it must exclude.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
ns <- asNamespace("eigencore")
out <- args[1L]

check_basis <- function(task, kind, seed, scale, spread, D, X, defect,
                        columns = 0L, breakdowns = 0L) {
  data.frame(task, kind, seed, scale, spread, n = nrow(X), excluded = ncol(D),
             kept = ncol(X), columns, breakdowns,
             orthogonality = max(abs(crossprod(X) - diag(ncol(X)))),
             overlap = max(abs(crossprod(D, X))), defect)
}

probe <- function(n, d, kind, spread, i) {
  seed <- 981459L + 761L * i
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  scale <- 2^(70 * ((i %/% 3L) %% 3L - 1L))
  D <- qr.Q(qr(matrix(rnorm(n * d), n)))
  A <- Diagonal(x = .9 + spread * seq(1, 0, length.out = n))
  if (kind == "upper") {
    A <- A + sparseMatrix(i = seq_len(n - 1L), j = 2:n, x = spread * 2 / n,
                          dims = c(n, n))
  } else if (kind == "repeated") {
    A <- Diagonal(x = .9 + spread * (seq_len(n) %% 7L) / 7)
  } else if (kind == "invariant") {
    # D spans exactly the d smallest roots. The next one is known.
    U <- qr.Q(qr(matrix(rnorm(n * n), n)))
    A <- tcrossprod(sweep(U, 2L, .9 + spread * seq(0, 1, length.out = n), "*"), U)
    D <- U[, seq_len(d), drop = FALSE]
  }
  if (i %% 3L == 1L) {
    At <- as(t(Matrix(A * scale, sparse = TRUE)), "generalMatrix")
    op <- list("csc", At@i, At@p, At@x, At@Dim, TRUE)
  } else {
    op <- list("dense", as.matrix(A * scale))
  }
  start <- rnorm(n)
  run <- function(full) {
    width <- if (full) n - d else 24L
    fit <- .Call(ns$eigencore_arnoldi_ks_deflated, op, start, 6L, width,
                 1L, 1e-10, if (full) 1L else 4L, D)
    X <- fit$V[, seq_len(fit$iterations), drop = FALSE]
    AX <- as.matrix(A %*% X)
    projected <- AX - D %*% crossprod(D, AX)
    defect <- max(abs(projected - fit$V %*% (fit$H / scale)))
    roots <- fit$schur_values / scale
    stopifnot(ncol(X) >= 6L, max(Mod(roots)) <= .9 + spread * (1 + 2 / n) + 1e-10)
    if (full) {
      stopifnot(fit$matvecs == n - d)
      if (kind == "invariant") {
        stopifnot(abs(min(Re(roots)) - (.9 + spread * d / (n - 1L))) < 1e-11)
      }
    }
    check_basis(if (full) "full" else "limited", kind, seed, scale, spread, D, X,
                defect, fit$matvecs, fit$breakdowns)
  }
  rbind(run(TRUE), run(FALSE))
}

# A repair can add a direction that is nearly in the span of two blocks.
# Check the space against the actual input as well as against D.
merge_columns <- function(seed, scale, spread, d) {
  set.seed(seed, "Mersenne-Twister", "Inversion", "Rejection")
  n <- d + 30L
  D <- qr.Q(qr(matrix(rnorm(n * d), n)))
  U <- qr.Q(qr(matrix(rnorm(n * 3L), n)))
  X <- cbind(U[, 1] + D[, 1], U[, 1] + spread * U[, 2] + .3 * D[, 2],
             U[, 1] + spread * U[, 3] + .5 * D[, 1])
  Y <- ns$nonsym_orthonormalize(X * scale, D)
  stopifnot(ncol(Y) == 3L)
  Z <- cbind(D, Y)
  check_basis("merge", "close", seed, scale, spread, D, Y, max(abs(X - Z %*% crossprod(Z, X))))
}

rows <- list()
for (d in c(2L, 8L, 32L, 33L, 52L, 177L, 341L)) {
  for (n in d + c(32L, 58L, 80L)) for (spread in c(1, 1e-3, 1e-9)) {
    for (kind in c("diagonal", "upper", "repeated", "invariant")) {
      i <- length(rows) + 1L
      rows[[i]] <- probe(n, d, kind, spread, i)
    }
  }
}
grid <- expand.grid(seed = c(1689L, 89799L, 7123L), scale = 2^c(0, 80, -80),
                    spread = c(1e-7, 1e-8, 1e-9), d = c(2L, 16L, 33L, 145L))
merges <- Map(merge_columns, grid$seed, grid$scale, grid$spread, grid$d)
x <- do.call(rbind, c(rows, merges))
write.csv(x, out, row.names = FALSE)
print(aggregate(cbind(orthogonality, overlap, defect) ~ task, x, max))
stopifnot(nrow(x) == 612L, !anyNA(x), any(x$breakdowns > 0L),
          max(x$orthogonality, x$overlap, x$defect) < 1e-10)

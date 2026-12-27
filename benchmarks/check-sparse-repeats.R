# Rscript --vanilla benchmarks/check-sparse-repeats.R checks.csv
# Directly challenge the extra check. Each proposed set consists of exact
# eigenvectors, including the ones missing a more preferred eigenvalue.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
options(eigencore.threads = 1L)
out <- args[1L]
print(sessionInfo())
set.seed(5238205)
cases <- expand.grid(type = c("largest", "smallest", "largest_magnitude"),
                     size = 1:3, situation = c("clear", "close", "tie", "miss",
                       "outlier", "opposite", "many"), stringsAsFactors = FALSE)

one <- function(i) {
  z <- cases[i, ]
  n <- c(1025L, 2059L, 8191L)[z$size]
  k <- c(8L, 12L, 28L)[z$size]
  s <- 2^c(-250, -70, 0, 70, 250)[1L + (i %% 5L)]
  sign <- if (z$type == "smallest") -1 else 1
  proposed <- seq(2, 1, length.out = k)
  proposed[2L] <- proposed[1L]
  if (z$type == "largest_magnitude") proposed[3L] <- -proposed[3L]
  delta <- switch(z$situation, clear = 0.5, close = 1 - 1e-8, tie = 1,
                  miss = 1 + 1e-10, outlier = 2, opposite = -2, many = 1 + 1e-7)
  copies <- if (z$situation == "many") k - 2L else 1L
  p <- sample.int(n)
  # Mix the requested subspace without touching any of the hidden coordinates.
  Q <- matrix(0, n, k)
  Q[p[seq_len(k)], ] <- qr.Q(qr(matrix(rnorm(k * k), k)))
  t <- p[k + seq_len(k + copies)]
  # Make the first k starts orthogonal to every hidden direction. The
  # additional stream must find even a single root just over the edge.
  Z <- eigencore:::completeness_probe_start(n, k, 977L)
  U <- qr.Q(qr(Z[t, , drop = FALSE]), complete = TRUE)[, k + seq_len(copies), drop = FALSE]
  hidden <- max(abs(crossprod(U, Z[t, , drop = FALSE])))
  stopifnot(hidden < 1e-11)
  values <- rep(.25, n)
  values[p[seq_len(k)]] <- 0
  L <- sparseMatrix(i = t[row(U)], j = c(col(U)), x = c(U), dims = c(n, copies))
  B <- tcrossprod(Matrix(Q, sparse = TRUE) %*% Diagonal(x = proposed),
                  Matrix(Q, sparse = TRUE))
  A <- Diagonal(x = values) + B + (delta - .25) * tcrossprod(L)
  A <- methods::as(forceSymmetric(A) * (sign * s), "generalMatrix")
  stopifnot(max(abs(as.matrix(A %*% Q) / s - sweep(Q, 2L, sign * proposed, "*"))) < 1e-12,
            max(abs(as.matrix(A %*% L) / s - sign * delta * as.matrix(L))) < 1e-12)
  kind <- z$type
  edge <- if (kind == "smallest") -s else s
  state <- .Random.seed
  trial <- eigencore:::repeated_sparse_probe(as_operator(A), Q, kind, edge,
                                              64 * .Machine$double.eps * s)
  stopifnot(identical(.Random.seed, state), !is.null(trial),
            trial$width == k + 4L, trial$columns == trial$steps * trial$width)
  data.frame(i, n, k, type = kind, situation = z$situation, scale = s, copies,
             overlap = hidden, columns = trial$columns, steps = trial$steps,
             norm = trial$final_norm, accepted = trial$passed)
}

rows <- do.call(rbind, lapply(seq_len(nrow(cases)), one))
write.csv(rows, out, row.names = FALSE)
print(with(rows, table(situation, accepted)))
stopifnot(all(rows$accepted == (rows$situation == "clear")))

# Run from a source tree against its installed copy in R_LIBS.
# Rscript --vanilla benchmarks/check-sparse-lanczos.R results.csv
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
out <- args[1L]
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
# Fix the probe so even small blocks use the independent complement.
# Continue to require the complete set and the original residual.
options(eigencore.threads = 1L, eigencore.target_completeness = "probe")
design <- expand.grid(type = c("LA", "SA", "LM"), size = 1:4,
                      style = c("separated", "cluster", "repeated"),
                      span = c(7L, 13L, 16L, 24L), stringsAsFactors = FALSE)

# A block-orthogonal similarity and a random permutation give independent
# reference eigenvalues. A last partial block exercises the scalar rows.
one <- function(i) {
  z <- design[i, ]
  n <- c(513L, 1019L, 2053L, 4097L)[z$size]
  k <- c(8L, 20L, 36L, 60L)[z$size]
  scale <- 2^c(-70, 0, 70)[1L + (i + z$size + z$span) %% 3L]
  set.seed(643175L + i, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  target <- switch(z$type, LA = largest(), SA = smallest(), LM = largest_magnitude())
  top <- seq(3, 1.25, length.out = k)
  if (z$style == "repeated") top[2:3] <- top[1]
  tail <- runif(n - k, -1, 1)
  if (z$style == "cluster") {
    top[k - 1L] <- top[k] + 2e-5
    tail[1:2] <- top[k] - c(2e-5, 3e-5)
  }
  if (z$type == "SA") top <- -top
  if (z$type == "LM") top[seq.int(2L, k, 2L)] <- -top[seq.int(2L, k, 2L)]
  truth <- sample(c(top, tail))
  groups <- split(truth, (seq_len(n) - 1L) %/% z$span)
  Q <- qr.Q(qr(matrix(rnorm(z$span^2), z$span)))
  block <- function(d) {
    m <- length(d)
    U <- if (m == z$span) Q else qr.Q(qr(matrix(rnorm(m^2), m)))
    forceSymmetric(U %*% (d * t(U)), uplo = "U")
  }
  A <- bdiag(lapply(groups, block))
  p <- sample.int(n)
  A <- methods::as(A[p, p] * scale, "generalMatrix")
  state <- .Random.seed
  fit <- eig_partial(A, k, target, seed = 31154L + i, allow_dense_fallback = "never")
  stopifnot(identical(state, .Random.seed), isTRUE(fit$plan$controls$adaptive_sparse),
            length(fit$values) == k, identical(dim(fit$vectors), c(n, k)))
  vals <- fit$values / scale
  Y <- fit$vectors
  delta <- max(abs(sort(vals) - sort(top))) / max(abs(truth))
  r <- as.matrix(A %*% Y) / scale - sweep(Y, 2L, vals, "*")
  backward <- max(sqrt(colSums(r^2)) / ((max(abs(truth)) + abs(vals)) * sqrt(colSums(Y^2))))
  orth <- max(abs(crossprod(Y) - diag(k)))
  rec <- fit$certificate$completeness
  data.frame(i, type = z$type, style = z$style, n, k, scale, span = z$span,
             entries = length(A@x), set_error = delta, backward, orth,
             certified = isTRUE(fit$certificate$passed),
             status = fit$certificate$target_completeness,
             reused = isTRUE(rec$initial_basis_reused),
             columns = fit$operator_columns, bytes = fit$operator_bytes_allocated)
}

for (i in seq_len(nrow(design))) {
  row <- one(i)
  write.table(row, out, sep = ",", row.names = FALSE,
              col.names = i == 1L, append = i != 1L)
  if (i %% 24L == 0L) cat(i, "of", nrow(design), "\n")
}
x <- read.csv(out)
print(with(x, table(style, status)))
print(apply(x[c("set_error", "backward", "orth")], 2, max))
stopifnot(nrow(x) == nrow(design), all(x$certified), all(x$set_error <= 1e-7),
          all(x$backward <= 1e-8), all(x$orth <= 1e-7),
          all(x$bytes <= 16 * 2^20))

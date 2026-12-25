# Recognise all four-vertex patterns independently via transitive closure.
# Larger examples also cross the 16- and 32-row scan boundaries.
suppressPackageStartupMessages(library(eigencore))
stopifnot(dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
accepted <- rejected <- 0L
worst <- 0
check <- function(A, components) {
  n <- nrow(A)
  k <- min(4L, n)
  dense <- .Call("eigencore_dense_triangular", A, k, 0L, 2L, PACKAGE = "eigencore")
  rows <- which(A != 0, arr.ind = TRUE)
  ptr <- as.integer(c(0, cumsum(tabulate(rows[, 2L], n))))
  sparse <- .Call("eigencore_csc_triangular", rows[, 1L] - 1L, ptr, A[rows],
                  k, 0L, 2L, PACKAGE = "eigencore")
  if (is.null(components)) {
    stopifnot(is.null(dense), is.null(sparse))
    rejected <<- rejected + 1L
    return(invisible(NULL))
  }
  stopifnot(is.list(dense), is.list(sparse), identical(dense[[1L]], as.integer(components)),
            identical(dense[[1L]], sparse[[1L]]), identical(dense[[2L]], sparse[[2L]]))
  for (out in list(dense, sparse)) {
    V <- out[[3L]]
    W <- out[[4L]]
    stopifnot(is.matrix(V), is.matrix(W),
              min(colSums(Mod(V)^2), colSums(Mod(W)^2)) > 1 - 1e-12)
    right <- A %*% V - sweep(V, 2L, out[[2L]], "*")
    left <- t(A) %*% W - sweep(W, 2L, out[[2L]], "*")
    err <- max(Mod(right), Mod(left))
    stopifnot(err < 1e-11)
    worst <<- max(worst, err)
  }
  accepted <<- accepted + 1L
}

for (mask in 0:4095) {
  A <- diag(1:4 + 0.)
  A[row(A) != col(A)] <- as.integer(intToBits(mask)[1:12]) * 2^-7
  reach <- A != 0
  for (i in 1:4) reach <- reach | outer(reach[, i], reach[i, ], "&")
  sizes <- rowSums(reach & t(reach))
  check(A, if (max(sizes) <= 2) sum(sizes == 2) / 2 else NULL)
}
cat(accepted, "accepted and", rejected, "rejected four-vertex graphs\n")
stopifnot(accepted + rejected == 4096L)
set.seed(761312)
for (n in c(15L, 16L, 17L, 31L, 32L, 33L, 65L, 131L, 257L)) {
  for (density in c(0, .015, .25, .8, 1)) for (trial in 1:6) {
    A <- diag(sample.int(n) - 1.)
    A[lower.tri(A)] <- runif(n * (n - 1) / 2, -.02, .02) *
      (runif(n * (n - 1) / 2) < density)
    pairs <- sample(seq.int(4L, n - 1L, 2L), floor(n / 5))
    for (i in pairs) {
      A[i, i + 1L] <- -.1
      A[i + 1L, i] <- .2
    }
    for (p in list(seq_len(n), n:1, sample.int(n))) {
      check(A[p, p], length(pairs))
      cycle <- A
      cycle[cbind(1:3, c(2L, 3L, 1L))] <- 2^-1000
      check(cycle[p, p], NULL)
    }
  }
}
stopifnot(accepted + rejected == 5716L)
cat(accepted, "accepted and", rejected, "rejected in total. Maximum residual entry", worst, "\n")

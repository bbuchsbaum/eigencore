#!/usr/bin/env Rscript
# Randomly relabeled disconnected problems with independently computed
# component spectra. Also compare both sides of stochastic walks against
# the spectrum of the original symmetric weights. Use one BLAS thread.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
graph <- function(n) {
  i <- seq_len(n - 1L)
  M <- Matrix::sparseMatrix(i = i, j = i + 1L, x = 1, dims = c(n, n))
  T <- Matrix::triu(abs(Matrix::rsparsematrix(n, n, 3/n)), 2L)
  X <- M + T
  X@x[] <- 1
  X + Matrix::t(X)
}
problem <- function(G, kind) {
  d <- Matrix::rowSums(G)
  D <- Matrix::Diagonal(x = 1 / sqrt(d))
  if (kind == "laplacian") {
    W <- G
    W@x <- runif(length(W@x), .1, 1)
    W <- Matrix::forceSymmetric(W)
    return(Matrix::Diagonal(x = Matrix::rowSums(W)) - W)
  }
  H <- Matrix::forceSymmetric(D %*% G %*% D)
  if (kind == "normal") H else Matrix::Diagonal(nrow(G)) - H
}
one <- function(seed, count, kind, scale) {
  set.seed(seed)
  sizes <- sample(135:188, count)
  graphs <- lapply(sizes, graph)
  pieces <- lapply(graphs, problem, kind = kind)
  M <- methods::as(Matrix::bdiag(pieces), "generalMatrix")
  p <- sample.int(nrow(M))
  A <- scale * M[p, p]
  high <- (kind == "normal") == (scale > 0)
  target <- if (high) largest() else smallest()
  reference <- sort(unlist(lapply(pieces, function(H) {
    scale * eigen(as.matrix(H), symmetric = TRUE, only.values = TRUE)$values
  })), decreasing = high)
  do.call(rbind, lapply(unique(c(2L, count, count + 1L, count + 6L)), function(k) {
    fit <- eig_partial(A, k, target = target, seed = seed + k,
                       allow_dense_fallback = "never")
    value <- fit$values
    V <- fit$vectors
    op <- Matrix::norm(A, "I")
    res <- as.matrix(A %*% V) - sweep(V, 2L, value, "*")
    err <- max(abs(value - reference[seq_len(k)])) / op
    backward <- max(sqrt(colSums(res^2)) / (op + abs(value)))
    orth <- max(abs(crossprod(V) - diag(k)))
    ok <- isTRUE(fit$certificate$passed) && length(value) == k &&
      (k > count || identical(fit$restart$kind, "component_edge")) &&
      err <= 1e-8 && backward <= 1e-8 && orth <= 1e-7
    if (!isTRUE(ok)) {
      stop(sprintf(paste("Failure at seed=%d count=%d k=%d type=%s scale=%g",
                         "err=%g backward=%g orth=%g"), seed, count, k,
                   kind, scale, err, backward, orth))
    }
    c(error = err, backward = backward, orth = orth,
      direct = identical(fit$restart$kind, "component_edge"))
  }))
}
cases <- expand.grid(count = c(2L, 4L, 7L),
                     kind = c("laplacian", "normal", "normalized_laplacian"),
                     scale = c(1, -1, 1e-6, -1e6), stringsAsFactors = FALSE)
checks <- do.call(rbind, lapply(seq_len(nrow(cases)), function(j) {
  one(72329L + j, cases$count[j], cases$kind[j], cases$scale[j])
}))
stopifnot(nrow(checks) == 132L)
cat("Passed", nrow(checks), "component windows including",
    sum(checks[, "direct"]), "direct solves.\n")
print(apply(checks[, 1:3], 2L, max))

weighted_graph <- function(kind, trial) {
  set.seed(7172L + 31L * trial)
  n <- c(157L, 239L, 320L, 456L, 578L, 707L)[trial]
  i <- seq_len(n - 1L)
  j <- i + 1L
  x <- runif(n - 1L, 0.1, 2)
  if (kind == "bottleneck") x[floor(n / 2)] <- 1e-5
  if (kind == "periodic") {
    n <- 4L * ceiling(n / 4L)
    i <- seq_len(n)
    j <- c(2:n, 1L)
    x <- rep(c(1, 1, 2, 3), n / 4L)
  }
  if (kind == "branches") {
    # Identical arms share a hub. Some of the nonstationary roots
    # have multiplicity arms - 1 irrespective of the row permutation.
    arms <- c(3L, 4L, 6L, 9L, 12L, 17L)[trial]
    len <- floor(n / arms)
    n <- 1L + arms * len
    j <- 2:n
    i <- j - 1L
    i[seq.int(1L, n - 1L, by = len)] <- 1L
    x <- rep(runif(len, 0.5, 2), arms)
  }
  G <- sparseMatrix(i = i, j = j, x = x, dims = c(n, n))
  if (kind == "random") {
    H <- rsparsematrix(n, n, 4 / n)
    G <- G + abs(H)
  }
  G <- G + t(G)
  if (kind == "lazy") G <- G + Diagonal(x = runif(n, 0.25, 3))
  p <- sample.int(n)
  G[p, p]
}

residual <- function(A, V, d) {
  r <- (as.matrix(A %*% Re(V)) + 1i * as.matrix(A %*% Im(V))) - sweep(V, 2L, d, "*")
  max(sqrt(colSums(Mod(r)^2)) / ((norm(A, "I") + abs(d)) * sqrt(colSums(Mod(V)^2))))
}
rows <- list()
for (kind in c("path", "periodic", "lazy", "bottleneck", "branches", "random")) {
  for (trial in 1:6) {
    G <- weighted_graph(kind, trial)
    d <- rowSums(G)
    P <- as(Diagonal(x = 1 / d) %*% G, "CsparseMatrix")
    oracle <- eigen(as.matrix(G) / sqrt(outer(d, d)), symmetric = TRUE,
                    only.values = TRUE)$values
    for (column in c(FALSE, TRUE)) {
      A <- if (column) t(P) else P
      for (k in c(1L, 5L, 14L)) {
        fit <- eig_partial(A, k, largest_real(), seed = 840L + trial + 10L * column + k,
                           allow_dense_fallback = "never")
        err <- max(abs(fit$values - oracle[seq_len(k)]))
        r <- residual(A, fit$vectors, fit$values)
        l <- residual(t(A), fit$left_vectors, fit$values)
        dual <- max(abs(crossprod(fit$left_vectors, fit$vectors) - diag(k)))
        pass <- isTRUE(fit$certificate$passed) && isTRUE(fit$certificate$target_passed) &&
          isTRUE(fit$left_certificate$passed) &&
          length(fit$values) == k && err < 1e-7 && max(r, l) < 1e-8 && dual < 1e-7
        rows[[length(rows) + 1L]] <- data.frame(
          kind, trial, n = nrow(P), k, column, method = fit$method, err, r, l, dual, pass
        )
        if (!isTRUE(pass)) print(rows[[length(rows)]])
      }
    }
  }
}
out <- do.call(rbind, rows)
print(table(out$method, out$kind))
print(apply(out[c("err", "r", "l", "dual")], 2, max))
stopifnot(nrow(out) == 216L, all(out$pass))
cat("216 reversible windows passed.\n")

test_that("automatic scalar Lanczos respects explicit controls and extra sparse storage", {
  n <- 30000L
  A <- Matrix::sparseMatrix(
    i = c(1L, 2L, 3L, 10L), j = c(26L, 9L, 10L, 71L),
    x = c(-1, 2, 0.5, 1.5), symmetric = TRUE, dims = c(n, n)
  )
  A <- methods::as(A, "generalMatrix")
  problem <- eigen_problem(A, target = largest_magnitude())
  fit <- plan_solver(problem, k = 40L)
  expect_true(fit$controls$adaptive_sparse)
  m <- fit$controls$max_subspace
  expect_gt(m, 81L)
  expect_lte(16 * n * (m - 81L), 32 * 2^20)
  expect_gt(16 * n * (m + 1L - 81L), 32 * 2^20)
  fixed <- plan_solver(problem, k = 40L, method = lanczos(max_subspace = 174L))
  expect_equal(fixed$controls$max_subspace, 174L)
  expect_null(fixed$controls$adaptive_sparse)
  limit <- plan_solver(problem, k = 40L, maxit = 3L)
  expect_null(limit$controls$adaptive_sparse)
  manual <- plan_solver(problem, k = 40L, method = auto(max_subspace = 115L))
  expect_equal(manual$controls$max_subspace, 115L)
  expect_null(manual$controls$adaptive_sparse)
  A[1L, 26L] <- A[1L, 26L] + 1e-10
  near <- plan_solver(eigen_problem(A, target = largest_magnitude()), k = 40L)
  expect_null(near$controls$adaptive_sparse)
})

test_that("dense scalar panels handle a short last panel on a known spectrum", {
  n <- 1411L
  set.seed(4721)
  u <- rnorm(n)
  u <- u / sqrt(sum(u^2))
  # A Householder similarity gives the leading direction independently
  # of Lanczos, even when the last panel is incomplete.
  v <- -2 * u[1] * u
  v[1] <- v[1] + 1
  for (top in c(1e4, 3.1)) {
    d <- c(top, seq(-3, 3, length.out = n - 1L))
    A <- diag(d) - 2 * (tcrossprod(d * u, u) + tcrossprod(u, d * u)) +
      (4 * sum(d * u^2)) * tcrossprod(u)
    A <- (A + t(A)) / 2
    fit <- eig_partial(A, 1L, largest(), seed = 319L, allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    expect_equal(fit$values, top, tolerance = 1e-11)
    expect_gt(abs(sum(v * fit$vectors)), 1 - 1e-9)
    expect_lt(sqrt(sum((A %*% fit$vectors - top * fit$vectors)^2)) / top, 3e-8)
    expect_lte(fit$operator_bytes_allocated, 24 * 2^20)
    expect_equal(fit$operator_allocations, as.numeric(fit$operator_bytes_allocated > 0))
    if (top == 1e4) expect_equal(fit$operator_bytes_allocated, 0)
  }
})

test_that("automatic high-rank restarts recover the requested sparse window", {
  set.seed(5361)
  n <- 761L
  k <- 21L
  A <- Matrix::rsparsematrix(n, n, 9 / n, symmetric = TRUE)
  A <- methods::as(A + Matrix::Diagonal(x = runif(n)), "generalMatrix")
  truth <- eigen(as.matrix(A), symmetric = TRUE, only.values = TRUE)$values
  for (target in list(largest(), smallest(), largest_magnitude())) {
    ref <- switch(target$kind, largest = sort(truth, decreasing = TRUE),
                  smallest = sort(truth),
                  largest_magnitude = truth[order(-abs(truth))])[seq_len(k)]
    fit <- eig_partial(A, k, target, seed = 327, allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    expect_equal(fit$values, ref, tolerance = 1e-9)
    expect_lt(max(abs(crossprod(fit$vectors) - diag(k))), 1e-7)
    r <- as.matrix(A %*% fit$vectors) - sweep(fit$vectors, 2, fit$values, "*")
    observed <- sqrt(colSums(r^2))
    expect_lt(max(observed / (max(abs(truth)) + abs(fit$values))), 1e-8)
    expect_lt(max(abs(observed - fit$certificate$residuals)), 1e-12)
    expect_gte(fit$certification_operator_columns, k)
    history <- fit$convergence_history
    expect_gt(nrow(history), 1L)
    expect_lte(max(history$m_active), fit$restart$max_subspace)
    expect_lt(history$m_active[1L], fit$restart$max_subspace)
    expect_true(fit$plan$controls$adaptive_sparse)
    vals <- eig_partial(A, k, target, seed = 327, vectors = FALSE,
                        allow_dense_fallback = "never")
    expect_null(vals$vectors)
    expect_equal(vals$values, ref, tolerance = 1e-9)
    expect_lt(max(abs(observed - vals$certificate$residuals)), 1e-12)
  }
  warm <- eig_partial(A, k, initial_subspace = matrix(rnorm(n), n), seed = 855)
  expect_null(warm$plan$controls$adaptive_sparse)
})

test_that("repeated sparse roots keep independent copies across permuted components", {
  old <- options(eigencore.target_completeness = "auto")
  on.exit(options(old), add = TRUE)
  set.seed(911)
  block <- Matrix::rsparsematrix(151, 151, 0.07, symmetric = TRUE)
  truth <- eigen(as.matrix(block), symmetric = TRUE, only.values = TRUE)$values
  k <- 12L
  for (copies in c(5L, 16L)) {
    A <- Matrix::kronecker(Matrix::Diagonal(copies), block)
    p <- sample.int(nrow(A))
    A <- methods::as(A[p, p], "generalMatrix")
    ref <- rep(truth[order(-abs(truth))], each = copies)[seq_len(k)]
    fit <- eig_partial(A, k, target = largest_magnitude(), seed = 372,
                       allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    expect_equal(fit$values, ref, tolerance = 1e-8)
    expect_lt(max(abs(crossprod(fit$vectors) - diag(k))), 1e-7)
    expect_identical(fit$method, fit$plan$method)
    expect_lt(max(abs(as.matrix(A %*% fit$vectors) -
                        sweep(fit$vectors, 2L, ref, "*"))), 2e-7)
    if (copies == 5L) {
      vals <- eig_partial(A, k, target = largest_magnitude(), seed = 372,
                          vectors = FALSE, allow_dense_fallback = "never")
      expect_null(vals$vectors)
      expect_equal(vals$values, fit$values, tolerance = 1e-10)
      expect_equal(vals$certificate$residuals, fit$certificate$residuals)
    } else {
      # The short complement probe alone missed four copies in this case.
      options(eigencore.target_completeness = "probe")
      probed <- eig_partial(A, k, target = largest_magnitude(), seed = 372,
                            allow_dense_fallback = "never")
      expect_true(probed$certificate$passed)
      expect_equal(probed$values, ref, tolerance = 1e-8)
      expect_lt(max(abs(crossprod(probed$vectors) - diag(k))), 1e-7)
    }
  }
})

test_that("a connected sparse grid retains a repeated leading window", {
  g <- 42L
  D <- Matrix::bandSparse(g, k = -1:1,
    diagonals = list(rep(-1, g - 1L), rep(2, g), rep(-1, g - 1L)))
  I <- Matrix::Diagonal(g)
  A <- Matrix::kronecker(D, I) + Matrix::kronecker(I, D)
  set.seed(584)
  p <- sample.int(nrow(A))
  A <- A[p, p]
  w <- 2 - 2 * cos(pi * seq_len(g) / (g + 1))
  ref <- sort(as.vector(outer(w, w, "+")), decreasing = TRUE)[1:12]
  fit <- eig_partial(A, 12L, target = largest(), seed = 739,
                     allow_dense_fallback = "never")
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, ref, tolerance = 1e-9)
  expect_lt(max(abs(crossprod(fit$vectors) - diag(12))), 1e-7)
})

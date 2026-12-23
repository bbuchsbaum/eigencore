test_that("an exact change of units preserves a separated leading eigenpair", {
  A <- diag(128L) + 4 / 128
  for (s in 2^c(0, -600, 600)) {
    fit <- eig_partial(s * A, 1L, largest(), seed = 71)
    expect_true(fit$certificate$passed)
    expect_true(fit$certificate$target_passed)
    expect_equal(fit$values / s, 5, tolerance = 1e-10)
    v <- fit$vectors[, 1L]
    expect_lt(sqrt(sum((A %*% v - 5 * v)^2)), 1e-8)
  }
})

test_that("the two-norm error cannot turn a wrong pair into a pass", {
  x <- matrix(c(1, 0))
  for (s in 2^c(-600, 600)) {
    A <- s * diag(c(2, 1))
    for (op in list(A, Matrix::Matrix(A, sparse = TRUE))) {
      cert <- eigencore:::certify_eigen_operator(as_operator(op), s, x)
      expect_false(cert$passed)
      expect_equal(cert$residuals / s, 1)
      expect_equal(cert$backward_error, 1/3, tolerance = 1e-14)
    }
    expect_equal(eigencore:::col_norms(matrix(s * (3 + 4i))) / s, 5)
  }
  # Both terms fit in a double separately. Their sum does not.
  bad <- eigencore:::certify_eigen(diag(c(1.4e308, 1e308)), 1e308, x)
  expect_false(bad$passed)
  expect_equal(bad$backward_error, 1/6, tolerance = 1e-12)
})

test_that("sparse symmetry is relative to the largest entry", {
  rotation <- Matrix::sparseMatrix(i = c(1, 2), j = c(2, 1), x = c(-1, 1))
  for (s in 2^c(-600, 0, 600)) {
    expect_identical(as_operator(s * rotation)$structure$kind, "general")
  }
})

test_that("Lanczos preserves the requested window and residual units at extreme scales", {
  set.seed(2711)
  n <- 527L
  i <- seq_len(n - 7L)
  S <- Matrix::sparseMatrix(i = i, j = i + 7L, x = runif(length(i), -0.2, 0.2),
                            dims = c(n, n))
  d <- c(seq(5, 2.3, length.out = 17L), runif(n - 17L, -1, 1))
  A <- S + Matrix::t(S) + Matrix::Diagonal(x = d)
  ref <- eigen(as.matrix(A), symmetric = TRUE, only.values = TRUE)$values
  for (k in c(1L, 14L, 3L)) {
    X <- if (k == 1L) as.matrix(A) else A
    for (scale in 2^c(-600, 600)) {
      fit <- if (k == 3L) {
        eig_partial(scale * X, k, largest(), seed = 71,
                    method = lanczos(block = 2L, max_subspace = 28L),
                    allow_dense_fallback = "never")
      } else {
        eig_partial(scale * X, k, largest(), seed = 71,
                    allow_dense_fallback = "never")
      }
      expect_true(fit$certificate$passed)
      expect_false(isTRUE(fit$restart$fallback_used))
      expect_equal(fit$values / scale, ref[seq_len(k)], tolerance = 1e-8)
      r <- as.matrix(X %*% fit$vectors) - sweep(fit$vectors, 2L, fit$values / scale, "*")
      expect_lt(max(abs(fit$certificate$residuals / scale - sqrt(colSums(r^2)))), 1e-12)
      recorded <- fit$convergence_history$max_residual / scale
      backward <- fit$convergence_history$max_backward_error
      expect_true(length(recorded) > 0L && all(is.finite(recorded)))
      expect_true(all(recorded >= 0))
      # The lock scale is a lower bound on ||A||_2 plus |theta|.
      expect_true(all(recorded <= (2 + 1e-7) * max(abs(ref)) * backward))
    }
  }
})

test_that("Arnoldi preserves the Schur window at very small and large scales", {
  set.seed(78)
  n <- 164L
  A <- matrix(rnorm(n * n), n) / sqrt(n)
  S <- A
  S[abs(S) < 0.153] <- 0
  for (X in list(A, Matrix::Matrix(S, sparse = TRUE))) {
    # Include both members of each conjugate pair at the boundary.
    k <- if (is.matrix(X)) 4L else 5L
    wanted <- eigen(as.matrix(X), only.values = TRUE)$values[seq_len(k)]
    for (scale in 2^c(-990, -600, 600)) {
      fit <- eig_partial(scale * X, k, largest_magnitude(), seed = 71,
                         allow_dense_fallback = "never")
      expect_true(fit$restart$krylov_schur)
      expect_true(fit$certificate$passed)
      expect_true(fit$left_certificate$passed)
      distance <- Mod(outer(fit$values / scale, wanted, "-"))
      expect_lt(max(apply(distance, 2L, min)), 1e-7)
    }
  }
})

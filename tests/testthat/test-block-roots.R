test_that("a tiny root competes with nearby singleton blocks on its own scale", {
  # The roots have product m, sum 2m+1. A subtraction of the two
  # O(m) terms in the quadratic formula loses the entire small root.
  m <- 2^52
  root <- 1 / (1 + 1 / (2 * m) + sqrt(1 + (1 / (2 * m))^2))
  A <- diag(rep(10, 134))
  A[1:2, 1:2] <- rbind(c(m, m), c(m, m + 1))
  A[4, 1] <- m / 4
  for (edge in c(.45, .55)) {
    A[3, 3] <- edge
    # The singleton feeds the nearly singular pair. This also checks
    # the determinant of a shifted block during substitution.
    A[1, 3] <- as.double(edge < root)
    for (B in list(A, t(A))) for (op in list(B, methods::as(B, "dgCMatrix"))) {
      fit <- eig_partial(op, k = 1L, target = smallest_real(), left_vectors = "compute")
      expect_identical(fit$certificate$target_completeness, "exact")
      expect_true(fit$certificate$passed && fit$left_certificate$passed)
      expect_equal(fit$values, min(root, edge), tolerance = 1e-14)
      expect_equal(drop(t(fit$left_vectors) %*% fit$vectors), 1, tolerance = 1e-12)
    }
  }
})

test_that("a last-bit perturbation distinguishes real from conjugate block roots", {
  m <- 2^52
  for (step in c(-1, 1)) {
    A <- diag(rep(-10, 134))
    A[1:2, 1:2] <- rbind(c(m, m + step), c(-m, -m))
    A[4, 1] <- m / 4
    # The block squares to -step*m times the identity.
    target <- if (step < 0) largest_real() else largest_imaginary()
    root <- if (step < 0) 2^26 else 2^26 * 1i
    for (s in 2^c(-600, 0, 600)) for (op in list(A, methods::as(A, "dgCMatrix"))) {
      fit <- eig_partial(op * s, 1L, target, left_vectors = "none")
      expect_identical(fit$certificate$target_completeness, "exact")
      expect_true(fit$certificate$passed)
      expect_equal(fit$values / s, root, tolerance = 1e-14)
    }
  }
})

test_that("a block can be much smaller than the rest of the matrix", {
  tri <- function(A, target) .Call("eigencore_dense_triangular", A, 1L, target, 0L,
                                  PACKAGE = "eigencore")
  A <- diag(rep(1, 160))
  A[1:2, 1:2] <- 2^-850 * rbind(c(4, 2), c(3, 3))
  expect_equal(tri(A, 1L)[[2L]] / 2^-850, 1+0i, tolerance = 1e-14)
  A[1:2, 1:2] <- rbind(c(0, 2^-1020), c(-2^20, 0))
  expect_equal(tri(A, 3L)[[2L]] / 2^-500, 1i, tolerance = 1e-14)
  A[1:2, 1:2] <- rbind(c(1, 2^-1020), c(-2^-1020, 0))
  expect_null(tri(A, 1L))
  # A small root below the double range cannot be reported as zero.
  A[1:2, 1:2] <- rbind(c(1, 2^-600), c(-2^-600, 0))
  expect_null(tri(A, 1L))
})

test_that("an Arnoldi fallback cannot certify a conflicting set of block roots", {
  checked <- function(x, expected, passed = TRUE) {
    iter <- list(values = x, certificate = list(passed = passed,
                 target_completeness = "probed", completeness = list()))
    eigencore:::check_block_targets(iter, expected, 1e-8)$certificate
  }
  roots <- c(2 + 1i, 2 - 1i, .5)
  expect_true(checked(rev(roots), roots)$passed)
  expect_false(checked(roots, roots, FALSE)$passed)
  for (trial in list(roots[c(1, 1, 3)], roots[1:2], c(roots[1:2], .55))) {
    cert <- checked(trial, roots)
    expect_true(cert$residual_passed)
    expect_false(cert$passed)
    expect_identical(cert$target_completeness, "inconclusive")
    expect_identical(cert$completeness$block_values, roots)
  }
  A <- diag(rep(1, 140))
  A[1L, 2L] <- 1
  plan <- plan_solver(eigen_problem(A), 1L, left_vectors = "none")
  expect_match(plan$method, "Arnoldi")
  expect_equal(plan$controls$block_values, 1+0i)
})

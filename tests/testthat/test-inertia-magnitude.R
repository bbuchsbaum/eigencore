test_that("a rounded factor must fit its recorded diagonal allowance", {
  # Exercise the verifier even on providers without the optional kernel.
  n <- 769L
  ctx <- list(kind = "dense", generalized = FALSE, complex = FALSE,
              B = NULL, n = n, normA = 1)
  x <- matrix(c(1, numeric(n - 1L)), n, 1L)
  # The reference operator is diag(1, 0, ..., 0). Removing the first
  # direction leaves no eigenvalue above the cutoff.
  trial <- list(accepted = TRUE, factored = TRUE, guarded_attempts = 1L,
                guarded_factors = 1L, factorizations = 1L,
                sign = -1, shift = -.999, bump = .1,
                deflator_norm2 = 1, factor_norm2 = n,
                update_width = 128L, diagonal_guard = 2e-4)
  verify <- function(bound) {
    trial$rounded_factor_bound <- bound
    eigencore:::inertia_deflated_cholesky_check(
      ctx, "largest", 1, x, -1, 1e-12, 1e-10, -1, trial)
  }
  expect_null(verify(NULL))
  expect_null(verify(c(1e-4, 2e-4)))
  expect_null(verify("1e-4"))
  expect_true(verify(1e-4)$verified)
  expect_true(verify(2e-4)$reused)
  for (bad in c(-1e-4, 0, 2.001e-4, Inf, NA_real_, NaN)) {
    expect_null(verify(bad))
  }
})

test_that("deflated Cholesky reports the trace and smallest squared pivot", {
  factor_stats <- function(A, X, sign, shift, gamma) {
    .Call("eigencore_dense_deflated_cholesky", A, X, sign, shift, gamma,
          PACKAGE = "eigencore")
  }
  set.seed(489L)
  # Include a power of two and an odd leading dimension in the range
  # where the Cholesky workspace can have a different stride from A.
  for (n in c(1L, 7L, 8L, 9L, 17L, 65L, 512L, 519L)) {
    A <- crossprod(matrix(rnorm(n * n), n)) / n
    for (k in c(0L, 1L, 3L)) {
      X <- matrix(rnorm(n * k), n, k)
      H <- A + diag(2, n)
      if (k > 0L) H <- H + 0.25 * tcrossprod(X)
      stats <- factor_stats(-A, X, -1, -2, 0.25)
      expect_equal(stats[[1L]], 0)
      expect_equal(stats[[2L]], sum(diag(H)), tolerance = 1e-12)
      expect_equal(stats[[3L]], min(diag(chol(H))^2), tolerance = 1e-12)
    }
  }

  # The only negative direction lies in the deflated space.
  A <- diag(c(-1, rep(2, 16L)))
  X <- diag(17)[, 1, drop = FALSE]
  expect_gt(factor_stats(A, X, 1, 0, 0.5)[[1L]], 0)
  expect_equal(factor_stats(A, X, 1, 0, 2), c(0, 33, 1), tolerance = 1e-12)
})

test_that("a dense magnitude certificate checks both tails, including an empty one", {
  old <- options(eigencore.completeness_cholesky_min_n = 10)
  on.exit(options(old), add = TRUE)
  set.seed(334)
  n <- 75L
  Q <- qr.Q(qr(matrix(rnorm(n * n), n)))
  for (edges in list(c(10, -9, 8, -7), c(-10, 9, -8, 7),
                     c(10, 9, 8, -7), c(-10, -9, -8, 7))) {
    d <- c(edges, seq(6, -5, length.out = n - length(edges)))
    A <- Q %*% (d * t(Q))
    op <- as_operator((A + t(A)) / 2)
    ctx <- eigencore:::inertia_context(op)
    check <- function(idx, min_n, residual = 1e-12) {
      options(eigencore.completeness_cholesky_min_n = min_n)
      eigencore:::inertia_completeness_check(
        op, d[idx], rep(residual, length(idx)), 0, largest_magnitude(),
        ctx = ctx, vectors = Q[, idx, drop = FALSE]
      )
    }
    for (idx in list(1L, 1:3, 2L, c(1L, 3L, 4L), 2:4)) {
      fast <- check(idx, 10)
      counted <- check(idx, Inf)
      expect_identical(fast$status, counted$status)
      if (identical(idx, seq_along(idx))) {
        expect_identical(fast$status, "inertia_verified")
        expect_identical(fast$record$proof, "deflated_cholesky")
        expect_equal(fast$record$factorizations, 2)
        expect_lt(fast$record$cholesky_delta, fast$record$margin)
        expect_gt(fast$record$threshold_upper, fast$record$edge + fast$record$rho)
      } else {
        expect_identical(fast$status, "inertia_failed")
        expect_null(fast$record$proof)
      }
    }
    expect_null(check(1:3, 10, residual = 0.8)$record$proof)
  }
})

test_that("dense leading-vector plans check early without overriding caller controls", {
  n <- 527L
  v <- sin(seq_len(n))
  v <- v / sqrt(sum(v^2))
  A <- diag(n) - 5 * tcrossprod(v)
  problem <- eigen_problem(A, target = largest_magnitude())
  plan <- plan_solver(problem, k = 1L)
  expect_equal(plan$controls$check_stride, 4L)
  expect_equal(plan$controls$max_subspace, 192L)
  fit <- eig_partial(A, 1L, largest_magnitude(), seed = 248L)
  expect_true(fit$certificate$passed)
  expect_identical(fit$certificate$target_completeness, "inertia_verified")
  expect_equal(fit$values, -4, tolerance = 1e-12)
  expect_lt(max(abs(A %*% fit$vectors + 4 * fit$vectors)), 1e-11)
  expect_lt(fit$restart$final_active_subspace, plan$controls$max_subspace)
  expect_lte(fit$restart$final_active_subspace, 10L)
  fixed <- plan_solver(problem, k = 1L, method = auto(max_subspace = 53L))
  expect_equal(fixed$controls$max_subspace, 53L)
  expect_equal(fixed$controls$check_stride, 0L)
  explicit <- plan_solver(problem, k = 1L, method = lanczos(check_stride = 7L))
  expect_equal(explicit$controls$check_stride, 7L)
  expect_equal(plan_solver(problem, 1L, maxit = 3L)$controls$check_stride, 0L)
  expect_equal(plan_solver(problem, 1L, initial_subspace = matrix(v, n))$controls$check_stride, 0L)
})

test_that("a centered norm proves a single dense edge only when separated", {
  n <- 513L
  for (scale in 2^c(-600, 0, 600)) {
    for (sgn in c(-1, 1)) {
      A <- diag(rep(sgn * scale, n))
      A[1, 1] <- -sgn * 5 * scale
      for (target in list(largest_magnitude(), if (sgn > 0) smallest() else largest())) {
        fit <- eig_partial(A, k = 1L, target = target, seed = 387L)
        check <- fit$certificate$completeness
        expect_true(fit$certificate$passed)
        expect_identical(check$proof, "frobenius_separation")
        expect_equal(check$count_upper, 1L)
        expect_equal(check$factorizations, 0L)
        expect_equal(fit$values / scale, -sgn * 5, tolerance = 1e-11)
      }
    }
  }
  # An exact eigenpair need not be the leading one. Equal magnitudes
  # on opposite ends also preclude a proof of a unique dominant root.
  for (d in list(c(5, -6), c(5, -5), c(5, 5), c(5, 6))) {
    A <- diag(c(d, numeric(n - 2L)))
    op <- as_operator(A)
    cert <- eigencore:::certify_eigen_operator(op, 5, diag(n)[, 1L, drop = FALSE])
    expect_null(eigencore:::inertia_dense_separation(op, largest_magnitude(), 5, cert))
  }
})

test_that("the exact dense scan covers short tiles and rejects matching infinities", {
  for (n in c(256L, 257L, 319L, 321L, 512L, 519L, 521L)) {
    X <- diag(n)
    X[1L, n] <- -0
    inspect <- eigencore:::dense_finite_symmetric
    expect_identical(inspect(X), c(TRUE, TRUE, TRUE))
    X[n, 1L] <- 1e-11
    expect_identical(inspect(X), c(TRUE, TRUE, FALSE))
    X[n, 1L] <- 1e-4
    expect_identical(inspect(X), c(TRUE, FALSE, FALSE))
    X[n, 1L] <- X[1L, n] <- Inf
    expect_false(inspect(X)[[1L]])
    X[n, 1L] <- X[1L, n] <- 0
    X[n, n] <- NaN
    expect_false(inspect(X)[[1L]])
  }
})

test_that("the exact scan catches an isolated difference in either row of a tile", {
  inspect <- eigencore:::dense_finite_symmetric
  A <- diag(521L)
  for (i in 255:256) for (j in 505:512) {
    A[i, j] <- -0
    expect_identical(inspect(A), c(TRUE, TRUE, TRUE))
    A[i, j] <- if (j %% 2L) .Machine$double.xmin else -.Machine$double.xmin
    expect_identical(inspect(A), c(TRUE, TRUE, FALSE))
    expect_identical(inspect(A, tol = 0), c(TRUE, FALSE, FALSE))
    A[j, i] <- A[i, j] <- Inf
    expect_identical(inspect(A), rep(FALSE, 3L))
    A[j, i] <- A[i, j] <- 0
  }
})

test_that("dense symmetric panel products include both halves and the short panel", {
  n <- 1427L
  A <- diag(seq(0.1, 1, length.out = n))
  # One member of every isolated pair is in the incomplete last panel.
  j <- c(1L, 512L, 513L, 1024L)
  i <- n - seq_along(j) + 1L
  A[cbind(i, i)] <- A[cbind(j, j)] <- 0
  A[cbind(i, j)] <- A[cbind(j, i)] <- 5:2
  fit <- eig_partial(A, k = 4L, seed = 109, allow_dense_fallback = "never")
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, 5:2, tolerance = 1e-8)
  expect_lt(max(abs(A %*% fit$vectors - sweep(fit$vectors, 2, fit$values, "*"))),
            1e-7)
  A[n, 1] <- A[n, 1] + 1e-9
  expect_false(eigencore:::dense_exact_symmetric_flag(as_operator(A)))
  near <- eig_partial(A, k = 4L, seed = 109)
  residual <- A %*% near$vectors - sweep(near$vectors, 2, near$values, "*")
  expect_equal(near$residuals, sqrt(colSums(residual^2)), tolerance = 1e-10)
})

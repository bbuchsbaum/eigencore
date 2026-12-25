# Each dense four-by-four diagonal block has the two supplied roots and
# their conjugates. A real orthogonal change of basis hides the 2x2 blocks.
filter_blocks <- function(z) {
  U <- qr.Q(qr(matrix(rnorm(16), 4L)))
  block <- function(z) matrix(c(Re(z), Im(z), -Im(z), Re(z)), 2L)
  blocks <- lapply(seq.int(1L, length(z), 2L), function(i) {
    M <- matrix(0, 4L, 4L)
    M[1:2, 1:2] <- block(z[i])
    M[3:4, 3:4] <- block(z[i + 1L])
    U %*% M %*% t(U)
  })
  methods::as(Matrix::bdiag(blocks), "generalMatrix")
}

test_that("the sparse trial respects requests for ordinary Arnoldi", {
  set.seed(927)
  A <- Matrix::rsparsematrix(525L, 525L, 6 / 525)
  P <- eigen_problem(A, target = largest_real())
  trial <- function(...) {
    plan_solver(P, k = 4L, left_vectors = "none", ...)$controls$polynomial_trial
  }
  expect_identical(trial()$polynomial, "taylor")
  magnitude <- eigen_problem(A, target = largest_magnitude())
  width <- function(k) {
    plan_solver(magnitude, k = k, left_vectors = "none")$controls$polynomial_trial$width
  }
  expect_gt(width(8L), width(4L))
  steps <- function(problem = magnitude, ...) {
    plan_solver(problem, k = 4L, left_vectors = "none", ...)$controls$complement_power
  }
  expect_identical(steps(), 144L)
  large <- Matrix::rsparsematrix(1300L, 1300L, 6 / 1300)
  expect_identical(steps(eigen_problem(large, target = largest_magnitude())), 384L)
  expect_null(steps(P))
  expect_null(steps(maxit = 1L))
  expect_null(steps(method = auto(max_subspace = 28L)))
  expect_null(steps(certify = FALSE))
  expect_null(trial(method = auto(max_subspace = 28L)))
  expect_null(trial(maxit = 1L))
  expect_null(trial(certify = FALSE))
  expect_null(trial(vectors = FALSE))
  expect_null(plan_solver(P, k = 4L, left_vectors = "compute")$controls$polynomial_trial)
  old <- options(eigencore.nonsym_probe_subspace = 61L)
  on.exit(options(old))
  expect_null(trial())
  expect_null(steps())
})

test_that("the retained trial space preserves residuals on the unscaled operator", {
  set.seed(377L)
  A <- Matrix::rsparsematrix(571L, 571L, 5 / 571L)
  for (goal in list(largest_magnitude(), smallest_real())) {
    problem <- eigen_problem(A, target = goal)
    plan <- plan_solver(problem, k = 4L, left_vectors = "none")
    filter <- plan$controls$polynomial_trial
    expect_false(is.null(filter))
    start <- rnorm(nrow(A))
    cycle <- eigencore:::sparse_arnoldi_trial_space(
      problem$A, start / sqrt(sum(start^2)), 4L, filter, 1e-8
    )
    m <- cycle$iterations
    X <- cycle$V
    H <- cycle$H
    expect_equal(dim(X), c(nrow(A), m))
    expect_equal(dim(H), c(2L * m, m))
    expect_equal(crossprod(X), diag(m), tolerance = 1e-11)
    AX <- as.matrix(A %*% X)
    expect_equal(H[seq_len(m), ], crossprod(X, AX), tolerance = 1e-12)
    # The trailing rows stand for the residual outside span(X).
    y <- rnorm(m) + 1i * rnorm(m)
    theta <- -1.3 + 2.4i
    r <- AX %*% y - theta * (X %*% y)
    small <- H %*% y - theta * c(y, numeric(m))
    expect_equal(sum(Mod(small)^2), sum(Mod(r)^2), tolerance = 1e-11)
  }
})

test_that("projection on A distinguishes aliases of the search polynomial", {
  for (degree in c(7L, 13L)) {
    set.seed(842)
    z <- 2 * exp(2i * pi * (1:3) / degree)
    A <- filter_blocks(c(z, 1.91 + .1i, runif(252, -.9, .9) + .11i))
    fit <- eig_partial(A, 6L, largest_magnitude(), seed = 88L, left_vectors = "none",
                       allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    ref <- c(z, Conj(z))
    dist <- Mod(outer(ref, fit$values, "-"))
    expect_true(all(rowSums(dist < 1e-7) == 1L))
    expect_true(all(colSums(dist < 1e-7) == 1L))
    tr <- fit$restart$polynomial_trial
    expect_identical(tr$polynomial, "power")
    expect_equal(tr$attempt$matvecs, tr$degree * tr$filtered_products + tr$projection_columns)
    expect_equal(work(fit)$operator_columns, fit$matvecs)
    expect_lt(work(fit)$operator_block_calls, fit$matvecs)
  }
})

test_that("two probes agree on a tied ring behind thirteenth-power aliases", {
  set.seed(8345)
  z <- 2 * exp(1i * (.027 + 2 * pi * (0:3) / 13))
  next_ring <- 1.9995 * exp(1i * seq(.27, 2.74, length.out = 8L))
  bulk <- runif(256, .6, 1.15) * exp(1i * runif(256, .18, 2.82))
  A <- filter_blocks(c(z, next_ring, bulk))
  fit <- eig_partial(A, 8L, largest_magnitude(), tol = 1e-8, seed = 350L,
                     left_vectors = "none", allow_dense_fallback = "never")
  expect_true(fit$certificate$passed)
  dist <- Mod(outer(c(z, Conj(z)), fit$values, "-"))
  expect_true(all(rowSums(dist < 1e-7) == 1L))
  expect_true(all(colSums(dist < 1e-7) == 1L))
})

test_that("a failed Taylor trial charges residual, merge and norm checks separately", {
  # A borderline trial can fail its initial residual test, or pass that
  # test and fail the unfiltered probe. Count the actual calls on this BLAS.
  residual <- eigencore:::general_ritz_norms
  estimate <- eigencore:::two_norm_krylov_compute
  testthat::local_mocked_bindings(
    general_ritz_norms = function(...) {
      checks <<- checks + 1L
      residual(...)
    },
    two_norm_krylov_compute = function(target, ...) {
      forward <- target$apply
      adjoint <- target$adjoint
      target$apply <- function(X) {
        norm_cols <<- norm_cols + ncol(X)
        forward(X)
      }
      target$adjoint <- function(X) {
        adj_cols <<- adj_cols + ncol(X)
        adjoint(X)
      }
      estimate(target, ...)
    },
    .package = "eigencore"
  )
  set.seed(841)
  z <- c(1.7 + .3i, 1.5 + .1i, seq(3.65, 2.60, length.out = 21) * 1i,
         runif(233, -.99, 1) + .03i)
  A <- filter_blocks(z)
  for (s in c(2^-190, 2^190)) {
    checks <- norm_cols <- adj_cols <- 0L
    state <- .Random.seed
    fit <- eig_partial(A * s, 4L, largest_real(), seed = 88L, left_vectors = "none",
                       allow_dense_fallback = "never")
    expect_identical(.Random.seed, state)
    tr <- fit$restart$polynomial_trial
    expect_identical(tr$polynomial, "taylor")
    expect_false(tr$accepted)
    expect_true(fit$certificate$passed)
    expect_equal(Re(fit$values) / s, rep(c(1.7, 1.5), each = 2), tolerance = 1e-7)
    expect_equal(abs(Im(fit$values)) / s, rep(c(.3, .1), each = 2), tolerance = 1e-7)
    expect_equal(fit$matvecs, tr$matvecs + sum(fit$restart$attempt_history$matvecs) +
                   fit$certificate$completeness$operator_columns)
    attempts <- 1L + nrow(fit$restart$attempt_history)
    merges <- tr$merge_certifications + fit$certificate$completeness$merge_certifications
    expect_equal(checks, attempts + merges)
    expect_equal(work(fit)$operator_columns, fit$matvecs - 4L * merges)
    expect_equal(work(fit)$certification_operator_columns, 4L * checks + norm_cols)
    expect_equal(work(fit)$certification_operator_block_calls, checks + norm_cols)
    expect_equal(work(fit)$certification_adjoint_columns, adj_cols)
  }
})

test_that("a successful filtered search certifies the original matrix", {
  set.seed(843)
  z <- c(2 + .7i, 1.98 + .2i, 1.97 + .06i, runif(253, -1, 1) + .71i)
  A <- filter_blocks(z)
  for (sign in c(1, -1)) {
    target <- if (sign == 1) largest_real() else smallest_real()
    fit <- eig_partial(sign * A, 4L, target, seed = 88L, left_vectors = "none",
                       allow_dense_fallback = "never")
    trial <- fit$restart$polynomial_trial
    expect_true(trial$accepted)
    expect_identical(fit$certificate$target_completeness, "probed")
    expect_true(fit$certificate$passed)
    expect_gt(trial$probe_columns, 0L)
    expect_equal(fit$matvecs, trial$attempt$matvecs + trial$probe_columns)
    expect_equal(sign * Re(fit$values), rep(c(2, 1.98), each = 2), tolerance = 1e-8)
    X <- fit$vectors
    AX <- as.matrix(A %*% Re(X)) + 1i * as.matrix(A %*% Im(X))
    residuals <- sqrt(colSums(Mod(sign * AX - sweep(X, 2, fit$values, "*"))^2))
    expect_lt(max(residuals), 1e-8)
    expect_lt(max(abs(fit$certificate$residuals - residuals)), 1e-12)
    expect_lt(max(abs(fit$restart$refined_residual_estimates - residuals)), 1e-12)
  }
})

test_that("a sparse real edge keeps all six pairs across coupled diagonal blocks", {
  set.seed(1385)
  wanted <- seq(2, 1.7, length.out = 6L) + 1i * seq(.1, .72, length.out = 6L)
  z <- c(wanted, 1.6995 + .81i, runif(255, -1, 1) + .64i)
  A <- filter_blocks(z)
  # Coupling above the diagonal blocks preserves their spectrum.
  n <- nrow(A)
  A <- A + Matrix::sparseMatrix(i = seq_len(n - 4L), j = 5:n,
                                x = runif(n - 4L, -.12, .12), dims = c(n, n))
  for (sign in c(1, -1)) {
    target <- if (sign == 1) largest_real() else smallest_real()
    fit <- eig_partial(sign * A, 12L, target, seed = 79L, left_vectors = "none",
                       allow_dense_fallback = "never")
    tr <- fit$restart$polynomial_trial
    expect_true(fit$certificate$passed)
    expect_equal(tr$attempt$matvecs, tr$degree * tr$filtered_products + tr$projection_columns)
    expect_gt(fit$certificate$completeness$operator_columns, 0L)
    roots <- sign * fit$values
    for (positive in c(TRUE, FALSE)) {
      half <- roots[(Im(roots) > 0) == positive]
      expect_equal(half[order(-Re(half))], if (positive) wanted else Conj(wanted),
                   tolerance = 1e-8)
    }
  }
})

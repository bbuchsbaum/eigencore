# The three diagonal blocks have spectra 4 +/- 2i, 6 and 1, -3 +/- 3i.
# Fill the rest of one triangle to exercise the full substitutions.
dense_triangular_example <- function(n = 143L) {
  set.seed(621063L)
  A <- matrix(runif(n * n, -.025, .025), n)
  A[upper.tri(A)] <- 0
  diag(A) <- seq(-.4, .6, length.out = n)
  A[22:23, 22:23] <- rbind(c(5, -2), c(2.5, 3))
  A[40:41, 40:41] <- rbind(c(4, 2), c(3, 3))
  A[77:78, 77:78] <- rbind(c(-3, 6), c(-1.5, -3))
  A[114L, 114L] <- -7
  A
}

test_that("dense real blocks give the requested roots and both vector bases", {
  A <- dense_triangular_example()
  p <- sample.int(nrow(A))
  cases <- list(
    list(largest_real(), c(6, 4 + 2i, 4 - 2i)),
    list(smallest_real(), c(-7, -3 + 3i, -3 - 3i)),
    list(largest_magnitude(), c(-7, 6, 4 + 2i, 4 - 2i, -3 + 3i, -3 - 3i)),
    list(largest_imaginary(), c(-3 + 3i, 4 + 2i)),
    list(smallest_imaginary(), c(-3 - 3i, 4 - 2i))
  )
  for (B in list(A, t(A), A[p, p])) for (case in cases) {
    k <- length(case[[2L]])
    saved <- B + 0
    fit <- eig_partial(B, k, case[[1L]], left_vectors = "compute", allow_dense_fallback = "never")
    expect_identical(fit$method, "dense block triangular substitution")
    expect_identical(fit$plan$controls$two_by_two_blocks, 3L)
    expect_identical(fit$certificate$target_completeness, "exact")
    expect_true(fit$certificate$passed && fit$left_certificate$passed)
    expect_identical(operator_identity(fit$plan)$A, operator_identity(as_operator(B)))
    expect_equal(rowSums(Mod(outer(case[[2L]], fit$values, "-")) < 1e-11), rep(1, k))
    V <- fit$vectors
    W <- fit$left_vectors
    expect_lt(max(Mod(B %*% V - sweep(V, 2L, fit$values, "*"))), 1e-11)
    expect_lt(max(Mod(t(B) %*% W - sweep(W, 2L, fit$values, "*"))), 1e-11)
    expect_lt(max(Mod(t(W) %*% V - diag(k))), 1e-11)
    expect_equal(fit$work$operator_columns, 0L)
    expect_equal(fit$work$certification_operator_columns, 2L * k)
    expect_equal(fit$work$certification_adjoint_columns, 2L * k)
    expect_identical(B, saved)
  }
})

test_that("dense substitution rescales reversibly and separates planning from execution", {
  A <- dense_triangular_example(519L)
  p <- sample.int(nrow(A))
  A <- A[p, p]
  for (s in 2^c(-600, 0, 600)) {
    problem <- eigen_problem(A * s, target = largest_magnitude())
    fit <- solve(problem, k = 4L, left_vectors = "none")
    expect_identical(fit$method, "dense block triangular substitution")
    expect_true(fit$certificate$passed)
    expect_equal(sort(Mod(fit$values / s)), c(sqrt(20), sqrt(20), 6, 7))
    expect_null(fit$left_vectors)
    expect_equal(fit$work$certification_adjoint_columns, 0L)
    plan <- plan_solver(problem, 4L, left_vectors = "none")
    expect_identical(fit$plan, plan)
    replay <- solve(unserialize(serialize(plan, NULL)))
    expect_identical(replay$values, fit$values)
    expect_identical(replay$vectors, fit$vectors)
  }
  x <- eig_partial(A, 1L, vectors = FALSE)
  expect_equal(x$values, 6)
  expect_null(x$vectors)
  expect_null(x$left_vectors)
  expect_true(x$certificate$passed)
  expect_equal(x$work$certification_operator_columns, 1L)
})

test_that("dense triangular recognition declines unsafe structure and honors explicit budgets", {
  tri <- function(x, k = 1L, target = 0L, sides = 0L)
    .Call("eigencore_dense_triangular", x, k, target, sides, PACKAGE = "eigencore")
  A <- dense_triangular_example()
  plan <- function(B, ...) plan_solver(eigen_problem(B), 1L, ...)
  expect_match(plan(A, maxit = 10L)$method, "Arnoldi")
  expect_match(plan(A, method = auto(max_subspace = 25L))$method, "Arnoldi")
  expect_match(plan(A, certify = FALSE)$method, "Arnoldi")
  for (delta in c(0, 1e-12)) {
    B <- A
    B[99L, 99L] <- 6 + delta
    expect_match(plan(B)$method, "Arnoldi")
  }
  B <- A
  B[124L, 126L] <- 2^-1074
  expect_null(tri(B))
  expect_match(plan(B)$method, "Arnoldi")
  B <- A * 2^700
  B[101L, 1L] <- 2^-1074
  expect_null(tri(B))
  expect_error(tri(matrix(1, 3, 4)), "invalid dense triangular")
  expect_error(tri(A, nrow(A) + 1L), "controls")
  expect_error(tri(A, target = 5L), "controls")
  expect_error(tri(A, sides = -1L), "controls")
  A[22, 22] <- NaN
  expect_error(tri(A), "finite")
})

test_that("the frozen Arnoldi fallback survives failed dense substitution", {
  A <- dense_triangular_example()
  p <- plan_solver(eigen_problem(A, target = largest_magnitude()), 4L,
                   left_vectors = "none", allow_dense_fallback = "never")
  expect_identical(p$method, "dense block triangular substitution")
  wrong <- eigencore:::triangular_blocks(p$problem, 4L, 1L)
  wrong[[3L]][, 1L] <- 1
  expect_null(eigencore:::solve_block_triangular(p, wrong))
  testthat::local_mocked_bindings(triangular_blocks = function(...) NULL, .package = "eigencore")
  set.seed(5501)
  fit <- solve(p)
  expect_true(fit$certificate$passed && fit$fallback_used)
  expect_identical(fit$actual_method, p$fallback)
  expect_equal(sort(Mod(fit$values)), c(sqrt(20), sqrt(20), 6, 7), tolerance = 1e-8)
})

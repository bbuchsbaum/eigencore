test_that("small automatic sparse searches near zero can span a singular spectrum", {
  n <- 120L
  A <- Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = c(-59:-1, 0, 0, 1:59))
  p <- eigen_problem(A, target = smallest_magnitude())
  plan <- plan_solver(p, k = 2L, allow_dense_fallback = "never")
  expect_equal(plan$controls$max_subspace, n)
  set.seed(45L)
  fit <- solve(plan)
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, c(0, 0), tolerance = 1e-10)
  expect_equal(crossprod(fit$vectors), diag(2L), tolerance = 1e-12)
  expect_identical(fit$plan, plan)
  expect_identical(plan_solver(p, 2L, method = auto(max_subspace = 50L))$controls$max_subspace, 50L)
  expect_lt(plan_solver(p, 2L, method = lanczos())$controls$max_subspace, n)
  expect_lt(plan_solver(p, 2L, maxit = 1L)$controls$max_subspace, n)
})

test_that("a failed small generalized interior search can retry at zero", {
  # Extended oracle case 14376. A is indefinite and the wanted eigenvalue
  # lies on the negative side of zero.
  z <- oracle_build(oracle_case(14376L))
  prob <- eigen_problem(z$obj, metric = z$Bobj, target = smallest_magnitude())
  plan <- plan_solver(prob, 1L, tol = 1e-12, allow_dense_fallback = "never")
  expect_equal(plan$controls$retry_zero$max_subspace, 8L)
  R <- chol(z$B)
  X <- backsolve(R, diag(nrow(R)))
  val <- eigen(crossprod(X, z$A %*% X), symmetric = TRUE, only.values = TRUE)$values
  for (vectors in c(TRUE, FALSE)) {
    fit <- eig_partial(z$obj, 1L, B = z$Bobj, target = smallest_magnitude(),
                       tol = 1e-12, vectors = vectors, seed = 24376L, allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    expect_true(fit$certificate$target_passed)
    expect_equal(fit$values, val[which.min(abs(val))], tolerance = 1e-10)
    expect_identical(is.null(fit$vectors), !vectors)
    expect_identical(fit$plan$controls, plan$controls)
    expect_identical(fit$planned_method, plan$method)
    if (isTRUE(fit$fallback_used)) {
      expect_identical(fit$fallback_reason$code, "certificate_failed")
      expect_identical(fit$sigma, 0)
      attempt <- fit$restart$attempted_lobpcg
      expect_gt(fit$iterations, attempt$iterations)
      expect_gt(fit$matvecs, attempt$matvecs)
      expect_equal(work(fit)$legacy_matvecs, fit$matvecs)
      expect_gt(work(fit)$operator_columns, attempt$work$operator_columns)
    }
  }
  expect_null(plan_solver(prob, 1L, maxit = 1L)$controls$retry_zero)
  expect_null(plan_solver(prob, 1L, method = lobpcg())$controls$retry_zero)
  expect_null(plan_solver(prob, 1L, method = auto(max_subspace = 5L))$controls$retry_zero)
  expect_null(plan_solver(prob, 1L, method = shift_invert(0))$controls$retry_zero)
  expect_null(plan_solver(prob, 1L, certify = FALSE)$controls$retry_zero)
  old <- options(eigencore.lobpcg_maxit = 10L)
  on.exit(options(old), add = TRUE)
  expect_null(plan_solver(prob, 1L)$controls$retry_zero)
  old_mode <- options(eigencore.target_completeness = "none")
  on.exit(options(old_mode), add = TRUE)
  expect_false(isTRUE(solve(plan)$fallback_used))
})

test_that("a singular optional shift keeps the first generalized result", {
  n <- 12L
  mat <- function(d) Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = d)
  A <- mat(c(-6:-1, 0, 1:5))
  B <- mat(seq(1, 2, length.out = n))
  target <- smallest_magnitude()
  plan <- plan_solver(eigen_problem(A, metric = B, target = target), 1L)
  first <- eig_partial(A, 1L, target, B = B, method = lobpcg(maxit = 1L), seed = 7L)
  expect_false(first$certificate$passed)
  expect_error(eig_partial(A, 1L, target, B = B, method = shift_invert(0)),
               class = "eigencore_sparse_shift_error")
  fit <- eigencore:::retry_sparse_zero(plan, first)
  expect_match(fit$restart$attempted_shift$error, "could not factor|singular")
  expect_identical(fit$values, first$values)
  expect_identical(fit$certificate, first$certificate)
  expect_identical(fit$work, first$work)
})

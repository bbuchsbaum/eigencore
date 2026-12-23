# Use permuted, independently sized, nonregular components. None of the
# examples below requires a data file or a second eigensolver package.
component_stars <- function(sizes = c(7, 9, 13, 15)) {
  starts <- cumsum(c(0L, sizes[-length(sizes)]))
  i <- rep(starts + 1L, sizes - 1L)
  j <- setdiff(seq_len(sum(sizes)), starts + 1L)
  G <- Matrix::sparseMatrix(i = i, j = j, x = 1, symmetric = TRUE,
                            dims = rep(sum(sizes), 2L))
  D <- Matrix::Diagonal(x = 1 / sqrt(Matrix::rowSums(G)))
  as_csc <- function(M) methods::as(methods::as(M, "generalMatrix"), "CsparseMatrix")
  list(normal = as_csc(D %*% G %*% D), unscaled = as_csc(G))
}

test_that("independent components supply both signs of a repeated edge", {
  X <- component_stars()
  set.seed(529)
  p <- sample.int(nrow(X$normal))
  M <- X$normal[p, p]
  label <- eigencore:::component_edge_label()
  for (s in c(1, -1)) {
    target <- if (s > 0) largest() else smallest()
    A <- s * M
    a <- eigen_problem(A, target = target)
    plan <- plan_solver(a, 3L, allow_dense_fallback = "never")
    expect_identical(plan$method, label)
    expect_identical(plan$controls$component_edge$scaling, "sqrt_degree")
    expect_equal(plan$controls$component_edge$count, 4L)
    f <- solve(plan)
    expect_true(f$certificate$passed && f$certificate$target_passed)
    expect_equal(f$values, rep(s, 3L), tolerance = 1e-13)
    expect_equal(crossprod(f$vectors), diag(3), tolerance = 1e-13)
    expect_lt(max(abs(A %*% f$vectors - s * f$vectors)), 1e-13)
    expect_equal(work(f)$operator_columns, 1L)
    expect_equal(work(f)$certification_operator_columns, 3L)
    only <- solve(a, k = 3L, vectors = FALSE)
    expect_null(only$vectors)
    expect_true(only$certificate$passed)
    expect_equal(only$values, f$values)
  }
  # A partial cluster still needs iteration. Explicit budgets and starts
  # also retain the ordinary solver.
  a <- eigen_problem(M)
  expect_false(identical(plan_solver(a, 5L)$method, label))
  expect_false(identical(plan_solver(a, 3L, method = lanczos())$method, label))
  expect_false(identical(plan_solver(a, 3L, method = auto(18L))$method, label))
  expect_false(identical(plan_solver(a, 3L, maxit = 3L)$method, label))
  expect_false(identical(plan_solver(a, 3L, certify = FALSE)$method, label))
  expect_false(identical(plan_solver(a, 3L, initial_subspace = matrix(rnorm(nrow(M))))$method, label))
  B <- M
  B@x[1L] <- B@x[1L] + 1e-12
  expect_false(identical(plan_solver(eigen_problem(B), 3L)$method, label))
})

test_that("the component bound handles isolated vertices and ignores stored zeros", {
  G <- component_stars()$unscaled
  L <- Matrix::Diagonal(x = Matrix::rowSums(G)) - G
  L <- methods::as(Matrix::bdiag(L, Matrix::Diagonal(x = c(0, 0))), "generalMatrix")
  L[1, 8] <- L[8, 1] <- 1
  L[1, 8] <- L[8, 1] <- 0
  f <- eig_partial(L, 6L, target = smallest())
  expect_true(f$certificate$passed)
  expect_identical(f$restart$scaling, "constant")
  expect_equal(f$values, rep(0, 6L), tolerance = 1e-13)
  expect_equal(crossprod(f$vectors), diag(6), tolerance = 1e-13)
})

test_that("a missing component basis retains the frozen Lanczos fallback", {
  A <- component_stars()$normal
  plan <- plan_solver(eigen_problem(A), 3L)
  expect_identical(plan$method, eigencore:::component_edge_label())
  testthat::local_mocked_bindings(sparse_component_edge = function(...) NULL,
                                 .package = "eigencore")
  set.seed(131)
  fit <- solve(plan)
  expect_true(fit$fallback_used)
  expect_identical(fit$plan, plan)
  expect_identical(fit$actual_method, plan$fallback)
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, rep(1, 3L), tolerance = 1e-10)
})

test_that("component discovery rejects invalid input and separated scales", {
  scan <- function(i, p, x, s = 1L) .Call(
    "eigencore_csc_edge_components", i, p, x, s, PACKAGE = "eigencore"
  )
  expect_error(scan(2L, c(0L, 1L), 1), "component row")
  expect_error(scan(0L, c(0L, 2L, 1L), 1), "component pointers")
  expect_error(scan(0L, c(0L, 1L), 1, 0L), "component pointers or sign")
  expect_error(scan(1L, c(0L, 1L), numeric()), "component inputs")
  expect_null(scan(0L, c(0L, 1L), NA_real_))
  # A distant, negative singleton must not loosen the row equality test.
  M <- component_stars()$normal
  M[44, 30] <- M[30, 44] <- 0.9
  M <- methods::as(Matrix::bdiag(M, Matrix::Diagonal(x = -1e18)), "generalMatrix")
  expect_null(eigencore:::sparse_component_edge(eigen_problem(M), 3L))
})

weighted_walk_fixture <- function(n = 163L) {
  set.seed(151)
  G <- Matrix::sparseMatrix(i = seq_len(n), j = c(2:n, 1L),
                            x = runif(n, 0.2, 1), dims = c(n, n))
  G <- G + Matrix::t(G) + Matrix::Diagonal(x = runif(n, 0.1, 0.5))
  Matrix::Diagonal(x = 1 / Matrix::rowSums(G)) %*% G
}

test_that("reversible weighted walks recover both original vector bases", {
  P <- weighted_walk_fixture()
  orig <- as.matrix(P)
  ref <- eigen(orig, symmetric = FALSE, only.values = TRUE)$values
  k <- 6L
  expected <- sort(Re(ref), decreasing = TRUE)[seq_len(k)]
  for (A in list(P, Matrix::t(P))) {
    plan <- plan_solver(eigen_problem(A, target = largest_real()), k,
                        allow_dense_fallback = "never")
    expect_match(plan$method, "reversible")
    fit <- eig_partial(A, k, largest_real(), seed = 54, allow_dense_fallback = "never")
    expect_identical(fit$method, plan$method)
    expect_identical(fit$plan$controls, plan$controls)
    expect_equal(fit$values, expected, tolerance = 1e-10)
    expect_true(fit$certificate$passed && fit$left_certificate$passed)
    expect_lt(max(abs(crossprod(fit$left_vectors, fit$vectors) - diag(k))), 1e-8)
    expect_equal(colSums(fit$vectors^2), rep(1, k), tolerance = 1e-12)
    check <- function(M, V) {
      r <- as.matrix(M %*% V) - sweep(V, 2L, fit$values, "*")
      expect_lt(max(sqrt(colSums(r^2) / colSums(V^2))), 2e-8)
    }
    check(A, fit$vectors)
    check(Matrix::t(A), fit$left_vectors)
    single <- eig_partial(A, k, largest_real(), seed = 54, left_vectors = "none", allow_dense_fallback = "never")
    expect_equal(single$values, fit$values)
    expect_equal(single$vectors, fit$vectors)
    expect_null(single$left_vectors)
    expect_null(single$left_certificate)
    expect_equal(work(single)$operator_columns, work(fit)$operator_columns)
    expect_equal(work(single)$certification_adjoint_columns, 0L)
    expect_equal(work(fit)$certification_adjoint_columns, k)
    expect_gte(work(fit)$certification_operator_columns, 2L * k)
    expect_gt(plan$controls$walk$shift, 1)
    expect_identical(fit$certificate$completeness$method, "reversible_similarity")
    expect_true(fit$certificate$target_passed)
    top <- eig_partial(A, 1L)
    expect_equal(top$values, 1)
    expect_true(top$certificate$passed && top$left_certificate$passed)
    expect_equal(work(top)$operator_columns, 0L)
    expect_null(top$plan$controls$walk$shift)
  }
  expect_identical(as.matrix(P), orig)
  bare <- eig_partial(P, k, seed = 54, vectors = FALSE)
  expect_equal(bare$values, expected, tolerance = 1e-10)
  expect_true(bare$certificate$passed)
  expect_null(bare$vectors)
  expect_null(bare$left_vectors)
})

test_that("a stochastic pattern alone does not establish reversibility", {
  P <- weighted_walk_fixture()
  planned <- function(A, target = largest()) plan_solver(eigen_problem(A, target = target), 3L)$method
  # Keep the support and row sums but violate detailed balance around a cycle.
  bad <- P
  bad[1, 2] <- bad[1, 2] - 1e-9
  bad[1, 1] <- bad[1, 1] + 1e-9
  expect_lt(max(abs(Matrix::rowSums(bad) - 1)), 1e-12)
  expect_match(planned(bad), "Arnoldi")
  bad <- P
  bad[1, 1] <- bad[1, 1] + bad[1, 2]
  bad[1, 2] <- 0
  expect_match(planned(Matrix::drop0(bad)), "Arnoldi")
  expect_match(planned(2 * P), "Arnoldi")
  expect_match(planned(-P), "Arnoldi")
  expect_match(planned(Matrix::bdiag(P, P)), "Arnoldi")
  expect_match(planned(P, largest_magnitude()), "Arnoldi")
  expect_match(planned(P, smallest_real()), "Arnoldi")
  bounded <- eig_partial(P, 3L, seed = 172, maxit = 32L)
  expect_match(bounded$method, "Arnoldi")
  expect_error(eig_partial(P, 3L, initial_subspace = matrix(1, nrow(P), 1L)),
               "initial_subspace")
  old <- options(eigencore.arnoldi_max_restarts = 4L)
  on.exit(options(old))
  expect_match(planned(P), "Arnoldi")
})

test_that("a repeated boundary in a reversible walk has independent left vectors", {
  n <- 160L
  # Match the first periodic graph in benchmarks/check-graph-windows.R,
  # where the generator draws path weights before replacing them.
  set.seed(7172L + 31L)
  invisible(runif(156L))
  G <- Matrix::sparseMatrix(i = seq_len(n), j = c(2:n, 1L),
                            x = rep(c(1, 1, 2, 3), n / 4L), dims = c(n, n))
  G <- G + Matrix::t(G)
  p <- sample.int(n)
  G <- G[p, p]
  d <- Matrix::rowSums(G)
  P <- Matrix::Diagonal(x = 1 / d) %*% G
  ref <- eigen(as.matrix(G) / sqrt(outer(d, d)), symmetric = TRUE, only.values = TRUE)$values
  expect_lt(abs(ref[14] - ref[15]), 1e-12)
  fit <- eig_partial(P, 14L, largest_real(), seed = 855L, left_vectors = "compute")
  expect_true(fit$certificate$passed && fit$left_certificate$passed)
  expect_lt(max(abs(fit$values - ref[1:14])), 1e-9)
  expect_lt(max(abs(crossprod(fit$left_vectors, fit$vectors) - diag(14))), 1e-8)
  expect_gte(fit$restart$inner_requested, 14L)
  expect_equal(work(fit)$iterations, fit$iterations)
  expect_equal(work(fit)$legacy_matvecs, fit$matvecs)
})

test_that("an inaccurate walk basis is rejected and its work is retained", {
  A <- weighted_walk_fixture()
  plan <- plan_solver(eigen_problem(A, target = largest_real()), 3L, left_vectors = "none")
  expect_match(plan$method, "reversible")
  original <- eigencore:::reversible_walk
  testthat::local_mocked_bindings(reversible_walk = function(...) {
    w <- original(...)
    w$w[1L] <- 10 * w$w[1L]
    w
  }, .package = "eigencore")
  set.seed(28)
  fit <- solve(plan)
  expect_identical(fit$plan, plan)
  expect_identical(fit$actual_method, plan$fallback)
  expect_true(fit$fallback_used)
  first <- fit$restart$attempted_walk
  expect_equal(first$right, 3L)
  expect_gt(first$matvecs, 0L)
  expect_gt(fit$matvecs, first$matvecs)
  expect_equal(work(fit)$legacy_matvecs, fit$matvecs)
  expect_gte(work(fit)$certification_operator_columns, 9L)
})

test_that("reversible CSC inspection validates storage before pairing entries", {
  probe <- function(i, p) {
    .Call("eigencore_csc_reversible", i, p, rep(1, length(i)), TRUE,
          PACKAGE = "eigencore")
  }
  expect_error(probe(0:1, c(0L, 3L, 2L)), "pointers")
  expect_error(probe(c(0L, 2L), 0:2), "row")
  expect_error(probe(c(0L, 0L, 1L), c(0L, 2L, 3L)), "row")
  expect_null(probe(0:1, 0:2))
})

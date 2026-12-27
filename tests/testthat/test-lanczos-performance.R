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

test_that("a scalar sparse solve reuses short rows without losing tails or empty rows", {
  old <- options(eigencore.threads = 1L)
  on.exit(options(old))
  # A single row with 18 entries, 17 rows with two, 495 diagonal rows and
  # 34 empty rows. The leading pair depends on the long row and its tail.
  n <- 547L
  A <- Matrix::sparseMatrix(
    i = c(seq_len(513L), rep(1L, 17L)),
    j = c(seq_len(513L), 2:18), x = c(900, 2:513, seq(2, 34, 2)),
    dims = c(n, n), symmetric = TRUE
  )
  A <- methods::as(A, "generalMatrix")
  before <- A@x + 0
  top <- eigen(as.matrix(A[1:18, 1:18]), symmetric = TRUE, only.values = TRUE)$values[1L]
  fit <- eig_partial(A, 8L, largest(), seed = 76, allow_dense_fallback = "never")
  expect_true(fit$plan$controls$adaptive_sparse)
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, c(top, 513:507), tolerance = 1e-10)
  R <- as.matrix(A %*% fit$vectors) - sweep(fit$vectors, 2L, fit$values, "*")
  expect_lt(max(sqrt(colSums(R^2)) / (top + abs(fit$values))), 1e-8)
  expect_identical(A@x, before)
  # One 16-row group of pairs and 30 groups of singletons.
  expect_equal(fit$operator_allocations, 3)
  expect_equal(fit$operator_bytes_allocated, 4 * n + 12 * (32 + 480))
  fixed <- eig_partial(A, 8L, largest(), method = lanczos(max_subspace = 48L), seed = 76)
  expect_null(fixed$plan$controls$adaptive_sparse)
  expect_equal(fixed$operator_bytes_allocated, 0)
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
    edge <- fit$restart$edge_trial
    if (isTRUE(edge$guarded_attempts > 0L)) {
      # The search and factor use different buffers. Both packed paths
      # store 4-by-4 search tiles. Only Apple pads the factor stride.
      expect_true(edge$update_width %in% c(32L, 96L, 128L))
      expect_false(is.null(edge$rounded_factor_bound))
      packed <- edge$update_width == 32L
      linux <- identical(Sys.info()[["sysname"]], "Linux")
      if (linux) expect_true(packed)
      stride <- if (linux) n else 1424L
      columns <- if (packed) 32L else 128L
      search <- if (edge$single_steps == 0L) 0 else if (packed) {
        4 * 4^2 * sum(1:353)
      } else 4 * floor(n * (n + 192) / 2)
      expect_equal(fit$operator_allocations, 2 + (search > 0))
      expect_equal(fit$operator_bytes_allocated, search + 4 * stride * columns + 8 * n)
    } else {
      expect_equal(fit$operator_allocations, as.numeric(fit$operator_bytes_allocated > 0))
    }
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

test_that("a reused orthonormal block still exposes a missing preferred direction", {
  n <- 160L
  k <- 6L
  d <- c(40, 12:7, rep(0, n - k - 1L))
  A <- Matrix::sparseMatrix(i = 1:7, j = 1:7, x = d[1:7], dims = c(n, n))
  problem <- eigen_problem(A, target = largest())
  probe <- function(j, loss, fixed = NULL, repeated = FALSE, rounds = 0L,
                    perturb = 0) {
    Y <- diag(n)[, j, drop = FALSE]
    Y[, 1L] <- Y[, 1L] * (1 + perturb)
    if (missing(loss)) loss <- max(abs(crossprod(Y) - diag(k)))
    std <- eigencore:::hermitian_completeness_standard_space(problem, Y, fixed)
    controls <- eigencore:::hermitian_completeness_controls()
    controls$max_rounds <- rounds
    eigencore:::hermitian_completeness_probe_check(
      std, d[j], largest(), 1e-8, controls = controls, initial_residuals = numeric(k),
      initial_loss = loss, repeated = repeated
    )
  }
  good <- probe(1:6)
  expect_true(good$record$initial_basis_reused)
  expect_identical(good$status, "probed")
  omitted <- probe(2:7, perturb = 4e-12)
  expect_true(omitted$record$initial_basis_reused)
  expect_true(omitted$record$intruder_found)
  expect_identical(omitted$status, "failed")
  fixed <- probe(2:7, rounds = 2L)
  expect_identical(fixed$status, "repaired")
  expect_equal(fixed$values, d[1:6], tolerance = 1e-10)
  expect_lt(max(abs(as.matrix(A %*% fixed$Y) - sweep(fixed$Y, 2, d[1:6], "*"))), 1e-8)
  for (x in list(probe(1:6, loss = NULL), probe(1:6, loss = NA_real_),
                 probe(1:6, perturb = 1e-11), probe(1:6, repeated = TRUE),
                 probe(1:6, fixed = diag(n)[, n, drop = FALSE]))) {
    expect_null(x$record$initial_basis_reused)
  }
})

test_that("adaptive Lanczos packs a thirteen-diagonal sparse band within its byte cap", {
  old <- options(eigencore.threads = 1L, eigencore.target_completeness = "probe")
  on.exit(options(old))
  n <- 547L
  d <- c(52:45, seq(1, 10, length.out = n - 8L))
  band <- function(width) {
    off <- lapply(seq_len(width), function(j) rep(.1, n - j))
    A <- Matrix::bandSparse(n, n, k = 0:width, symmetric = TRUE, diagonals = c(list(d), off))
    methods::as(A, "generalMatrix")
  }
  A <- band(6L)
  fit <- eig_partial(A, 8L, largest(), seed = 93, allow_dense_fallback = "never")
  expect_true(fit$plan$controls$adaptive_sparse)
  expect_true(fit$certificate$passed)
  expect_true(fit$certificate$completeness$initial_basis_reused)
  expect_equal(fit$operator_allocations, 3)
  expect_equal(fit$operator_bytes_allocated, 4 * n + 12 * 13 * 16 * ((n - 12) %/% 16))
  expect_lt(max(abs(as.matrix(A %*% fit$vectors) - sweep(fit$vectors, 2, fit$values, "*"))),
            2e-6)
  expect_equal(fit$values, eigen(as.matrix(A), symmetric = TRUE, only.values = TRUE)$values[1:8],
               tolerance = 1e-9)
  wide <- eig_partial(band(8L), 8L, largest(), seed = 93, allow_dense_fallback = "never")
  expect_true(wide$plan$controls$adaptive_sparse)
  expect_true(wide$certificate$passed)
  expect_equal(wide$operator_bytes_allocated, 0)
})

test_that("a scalar sparse sweep agrees with discrete Chebyshev quadrature", {
  n <- 2063L
  nodes <- function(m) cos((seq_len(m) - 0.5) * (pi / m))
  # The equal-weight n-point rule integrates through degree 2n-1.
  # A single m-step projection with constant start has the m-point nodes.
  d <- nodes(n)
  start <- matrix(1, n, 1L)
  for (kind in c(1L, 2L)) {
    out <- .Call("eigencore_block_thick_restart_lanczos_csc",
                 seq_len(n) - 1L, 0:n, d, c(n, n), 12L, 56L, 1L, kind,
                 1e-8, 0L, 1, start, 0L, TRUE, PACKAGE = "eigencore")
    wanted <- nodes(56L)[1:12] * if (kind == 1L) 1 else -1
    expect_equal(sort(out$values), sort(wanted), tolerance = 1e-11)
    expect_equal(out$iterations, 55L)
    expect_lt(max(abs(crossprod(out$vectors) - diag(12L))), 1e-10)
  }
})

test_that("a sparse breakdown or an outlying spectrum leaves a clean projection", {
  n <- 2063L
  start <- matrix(cos(seq_len(n) * 1.72), n)
  solve_one <- function(d, tol) {
    .Call("eigencore_block_thick_restart_lanczos_csc",
          seq_len(n) - 1L, 0:n, as.numeric(d), c(n, n), 12L, 56L, 1L, 1L,
          tol, 0L, as.numeric(max(abs(d))), start, 0L, TRUE, PACKAGE = "eigencore")
  }
  # Four distinct roots force a deterministic continuation. The thirteen
  # outliers amplify tiny projections onto earlier directions. On the
  # guarded path both cases can require retrying a partial sweep.
  for (d in list(rep_len(1:4, n), c(17:5, seq(-1, 1, length.out = n)[-(1:13)]))) {
    fit <- solve_one(d, 1e-8)
    full <- solve_one(d, 1e-10)
    expect_equal(full$iterations, 55L)
    expect_gte(fit$iterations, 55L)
    expect_lte(fit$iterations, 110L)
    expect_equal(fit$operator_columns - full$operator_columns, fit$iterations - 55L)
    expect_equal(fit$values, full$values, tolerance = 1e-9)
    expect_lt(max(abs(d * fit$vectors - sweep(fit$vectors, 2L, fit$values, "*"))), 1e-7)
    expect_lt(max(abs(crossprod(fit$vectors) - diag(12L))), 1e-9)
  }
})

test_that("strong decay checks every forced start and leaves the RNG alone", {
  old <- options(eigencore.threads = 1L, eigencore.target_completeness = "probe")
  on.exit(options(old))
  n <- 1151L
  k <- 10L
  top <- c(4, 4, seq(2.5, 1.5, length.out = k - 2L))
  d <- c(top, seq(-.8, .8, length.out = n - k))
  A <- methods::as(Matrix::Diagonal(x = d), "generalMatrix")
  set.seed(2174)
  state <- .Random.seed
  fit <- eig_partial(A, k, largest(), seed = 194, allow_dense_fallback = "never")
  expect_identical(.Random.seed, state)
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, top, tolerance = 1e-8)
  expect_lt(max(abs(d * fit$vectors - sweep(fit$vectors, 2L, top, "*"))), 1e-7)

  # Use the exact set as well. A scalar initial solve can reach the
  # correct set via different repair paths on different BLAS libraries.
  Q <- diag(1, n, k)
  op <- as_operator(A)
  std <- list(op = op, Y = Q, fixed = NULL, space = "standard")
  check <- function(rounds, loss = 0) {
    ctl <- eigencore:::hermitian_completeness_controls()
    ctl$max_rounds <- rounds
    eigencore:::hermitian_completeness_probe_check(
      std, top, largest(), 1e-8, controls = ctl, initial_residuals = rep(0, k),
      initial_loss = loss, repeated = TRUE
    )
  }
  got <- check(1L)
  guard <- got$record$repeated_probe
  expect_true(guard$passed)
  expect_identical(got$status, "probed")
  expect_false(got$repaired)
  expect_equal(guard$width, k + 4L)
  expect_lte(max(guard$previous_norm, guard$final_norm), sqrt(.Machine$double.eps))
  expect_equal(guard$columns, guard$width * guard$steps)
  expect_gt(got$record$operator_columns, guard$columns)
  expect_gt(got$record$operator_block_calls, guard$steps)
  expect_identical(.Random.seed, state)
  disabled <- check(0L)
  expect_identical(disabled$status, "failed")
  expect_null(disabled$record$repeated_probe)
  expect_null(check(1L, 1e-8)$record$repeated_probe)
})

test_that("the wide check rejects an unseen direction and close cutoffs", {
  n <- 1031L
  k <- 8L
  Q <- diag(1, n, k)
  rows <- k + seq_len(k + 1L)
  G <- eigencore:::completeness_probe_start(n, k, 977L)
  v <- qr.Q(qr(G[rows, ]), complete = TRUE)[, k + 1L]
  expect_lt(max(abs(crossprod(v, G[rows, ]))), 1e-12)
  u <- Matrix::sparseMatrix(i = rows, j = rep(1L, length(rows)),
                            x = v, dims = c(n, 1L))
  probe <- function(value, edge = 1) {
    A <- Matrix::Diagonal(x = c(rep(1, k), rep(.25, n - k))) +
      (value - .25) * Matrix::tcrossprod(u)
    op <- as_operator(methods::as(A, "generalMatrix"))
    eigencore:::repeated_sparse_probe(op, Q, "largest", edge, 1e-12)
  }
  expect_true(probe(.5)$passed)
  for (x in c(1 - 1e-8, 1, 1 + 1e-8, 2, -2)) {
    expect_false(probe(x)$passed)
  }
  expect_null(probe(2, edge = 0))
  expect_null(probe(2, edge = -1))
})

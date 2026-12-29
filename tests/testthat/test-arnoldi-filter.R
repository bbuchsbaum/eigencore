test_that("probe policy observes live prefix overrides including empty values", {
  old <- options(eigencore.completeness_max_rounds = NULL,
                 eigencore.nonsym_probe_future = NULL, eigencore.nonsym_probe = 1L)
  on.exit(options(old))
  overridden <- eigencore:::nonsym_probe_overridden
  expect_false(overridden())
  options(eigencore.nonsym_probe_future = integer())
  expect_true(overridden())
  options(eigencore.nonsym_probe_future = NULL)
  expect_false(overridden())
  options(eigencore.completeness_max_rounds = 0L)
  expect_true(overridden())
})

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
  expect_gt(width(12L), width(10L))
  steps <- function(problem = magnitude, ...) {
    plan_solver(problem, k = 4L, left_vectors = "none", ...)$controls$complement_power
  }
  expect_identical(steps(), 144L)
  large <- Matrix::rsparsematrix(1300L, 1300L, 6 / 1300)
  expect_identical(steps(eigen_problem(large, target = largest_magnitude())), 384L)
  full <- plan_solver(eigen_problem(large, target = largest_magnitude()),
                      k = 10L, left_vectors = "none")$controls
  expect_identical(full$complement_power, 652L)
  expect_identical(eigencore:::sparse_magnitude_start_steps(1300L, 10L, quick = TRUE),
                   384L)
  expect_null(steps(P))
  real_steps <- function(problem = P, ...) {
    plan_solver(problem, k = 4L, left_vectors = "none", ...)$controls$complement_taylor
  }
  expect_identical(real_steps(), 256L)
  expect_identical(real_steps(eigen_problem(A, target = smallest_real())), 256L)
  expect_null(real_steps(magnitude))
  expect_null(real_steps(maxit = 1L))
  expect_null(real_steps(certify = FALSE))
  expect_null(real_steps(method = auto(max_subspace = 28L)))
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
  expect_null(real_steps())
})

test_that("a real-part start uses the projected Taylor series and leaves Arnoldi unfiltered", {
  set.seed(3471)
  n <- 523L
  A <- Matrix::rsparsematrix(n, n, 6 / n) / sqrt(6)
  D <- qr.Q(qr(matrix(rnorm(n * 5L), n)))
  project <- function(x) x - D %*% crossprod(D, x)
  start <- rnorm(n)
  probe <- function(code, spec = NULL, scale = 1) {
    At <- Matrix::t(scale * A)
    kernel <- list("csc", At@i, At@p, At@x, At@Dim, TRUE, FALSE)
    if (!is.null(spec)) kernel[[8L]] <- spec
    .Call(eigencore:::eigencore_arnoldi_ks_deflated,
          kernel, start, 6L, 40L, code, 1e-8, 1L, D)
  }
  for (code in 0:1) {
    # Sum the series directly, with a projection after every product.
    z <- project(start)
    z <- z / sqrt(sum(z^2))
    term <- sum_terms <- z
    for (j in 1:16) {
      term <- (1 - 2 * code) * (12 / j) * project(as.matrix(A %*% term))
      sum_terms <- sum_terms + term
    }
    growth <- sqrt(sum(sum_terms^2)) / sum(12^(0:16) / factorial(0:16))
    for (s in 2^c(-170, 0, 170)) {
      cycle <- probe(code, c(s, 16), s)
      expect_true(cycle$start_used)
      expect_identical(cycle$start_columns, 16L)
      expect_equal(cycle$start_growth, growth, tolerance = 1e-10)
      X <- cycle$V[, seq_len(cycle$iterations), drop = FALSE]
      expect_lt(max(abs(crossprod(D, X))), 1e-11)
      expect_lt(max(abs(project(as.matrix(A %*% X)) - cycle$V %*% (cycle$H / s))), 1e-10)
    }
    plain <- probe(code)
    for (edge in c(1e-5, 1e5)) {
      retry <- probe(code, c(edge, 256))
      expect_false(retry$start_used)
      expect_equal(retry$matvecs, plain$matvecs + retry$start_columns)
      expect_identical(retry$start_columns, 16L)
      expect_identical(retry$native_workspace_bytes, plain$native_workspace_bytes)
      expect_equal(retry$V, plain$V, tolerance = 1e-12)
    }
    for (bad in list(c(1, 20), c(1, 272), c(1e-110, 16), c(1e110, 16))) {
      expect_error(probe(code, bad), "power start")
    }
  }
})

test_that("a rejected power start preserves the ordinary sparse packing schedule", {
  set.seed(3471)
  n <- 523L
  A <- Matrix::rsparsematrix(n, n, 6 / n) / sqrt(6)
  At <- Matrix::t(A)
  D <- qr.Q(qr(matrix(rnorm(n * 5L), n)))
  start <- rnorm(n)
  probe <- function(m, spec = NULL) {
    kernel <- list("csc", At@i, At@p, At@x, At@Dim, TRUE, FALSE)
    if (!is.null(spec)) kernel[[8L]] <- spec
    .Call(eigencore:::eigencore_arnoldi_ks_deflated, kernel, start, 6L, m,
          2L, 1e-8, 1L, D)
  }
  # Four rejected products must not push an ordinary twelve-step
  # expansion over the sixteen-product packing threshold.
  plain <- probe(12L)
  retry <- probe(12L, c(1e-5, 16))
  expect_false(retry$start_used)
  expect_identical(retry$start_columns, 4L)
  expect_identical(plain$matvecs, 12L)
  expect_identical(retry$matvecs, 16L)
  expect_identical(retry$native_workspace_bytes, plain$native_workspace_bytes)
  expect_equal(retry$V, plain$V, tolerance = 1e-12)
})

test_that("a discarded dense start preserves the original product order", {
  set.seed(73491L)
  n <- 521L
  A <- matrix(rnorm(n * n) / sqrt(n), n)
  D <- qr.Q(qr(matrix(rnorm(n * 4L), n)))
  start <- rnorm(n)
  probe <- function(m, edge = NULL, loose = FALSE) {
    kernel <- list("dense", A, FALSE)
    if (!is.null(edge)) kernel[[4L]] <- c(edge, 96)
    .Call(eigencore:::eigencore_arnoldi_ks_deflated, kernel, start, 6L, m,
          2L, if (loose) 1e-4 else 1e-8, if (loose) 2L else 1L, D)
  }
  compare_retry <- function(retry, plain) {
    expect_false(retry$start_used)
    expect_identical(retry$matvecs, plain$matvecs + retry$start_columns)
    expect_equal(retry$V, plain$V, tolerance = 1e-12)
    expect_equal(retry$H, plain$H, tolerance = 1e-12)
  }

  # A tight search keeps its first 40 products in the original layout.
  # Reject once before copying and once after the copy already exists.
  short <- probe(40L)
  early <- probe(40L, 1e8)
  late <- probe(40L, 1.22)
  expect_identical(short$native_workspace_bytes, 0L)
  expect_identical(early$start_columns, 4L)
  expect_identical(early$native_workspace_bytes, 0L)
  expect_gt(late$start_columns, 40L)
  expect_gt(late$native_workspace_bytes, 0L)
  compare_retry(early, short)
  compare_retry(late, short)

  # A longer retry reuses the allocation at the ordinary threshold.
  long <- probe(56L)
  reused <- probe(56L, 1.22)
  expect_identical(reused$native_workspace_bytes, long$native_workspace_bytes)
  compare_retry(reused, long)
  # A loose probe that packs immediately must still do so on a retry.
  compare_retry(probe(40L, 1e8, TRUE), probe(40L, loose = TRUE))
})

test_that("a powered confirmation cannot lose a suspect on an ordinary retry", {
  n <- 512L
  A <- Matrix::sparseMatrix(i = c(1:5, 6L), j = c(1:5, 7L),
                            x = c(4:1, 1.5, .03), dims = c(n, n))
  calls <- list()
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      power <- controls$start_steps
      calls[[length(calls) + 1L]] <<- list(stream = stream, steps = power)
      roots <- c(.999, -.98, .93, -.86, .81, -.78, .71, -.68, .61, -.56, .51, -.42)
      res <- numeric(length(roots))
      if (stream != 0 && !is.null(power)) {
        roots[1L] <- 1.001
        res[1L] <- 1e-5
      }
      list(theta = roots, residuals = res, converged = TRUE, exhausted = FALSE,
           power_start = if (!is.null(power)) list(steps = power, used = TRUE, columns = power),
           matvecs = 350L, restarts = 0L, subspace = controls$subspace)
    }, .package = "eigencore")
  check <- eigencore:::nonsym_completeness_check(
    as_operator(A), as.double(4:1), diag(n)[, 1:4], largest_magnitude(), 1e-8,
    certify_fn = function(...) stop("unexpected merge"), screen_width = 36L, start_steps = 144L)
  expect_identical(check$status, "inconclusive")
  expect_match(check$record$reason, "lost a suspected magnitude intruder")
  expect_length(calls, 3L)
  expect_false(identical(calls[[1L]]$stream, calls[[2L]]$stream))
  expect_identical(calls[[2L]]$steps, 172L)
  expect_null(calls[[3L]]$steps)
})

test_that("losing a real-part intruder on retry cannot clear the original set", {
  n <- 512L
  A <- Matrix::sparseMatrix(i = c(1:5, 6L), j = c(1:5, 7L),
                            x = c(4:1, 1.5, .03), dims = c(n, n))
  X <- diag(n)[, 1:5]
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      first <- !is.null(controls$start_steps)
      list(theta = if (first) 1.5 else 0, residuals = if (first) err else 0,
           basis = X[, 5L, drop = FALSE], converged = TRUE, exhausted = FALSE,
           power_start = if (first) list(steps = 256L, used = TRUE, columns = 256L),
           matvecs = if (first) 296L else 40L, restarts = 0L, subspace = 40L)
    },
    .package = "eigencore"
  )
  for (err in c(1e-5, 0)) {
    # A loose suspect prompts a tight search. A resolved one first
    # prompts a merge whose certification deliberately fails here.
    check <- eigencore:::nonsym_completeness_check(
      as_operator(A), 4:1, X[, 1:4], largest_real(), 1e-8,
      certify_fn = function(...) list(passed = FALSE),
      screen_width = 40L, start_steps = 256L
    )
    expect_identical(check$status, "inconclusive")
    expect_match(check$record$reason, "lost .*intruder")
    expect_equal(check$record$merge_certifications, as.integer(err == 0))
    expect_gte(check$record$operator_columns, 4L + 296L + 40L)
  }
})

test_that("polynomial row packing preserves the original Krylov space", {
  old <- options(eigencore.threads = 1L)
  on.exit(options(old))
  set.seed(7118)
  # The first layout needs more padding than it saves in the tail.
  # The second has empty rows, missing lengths, and long unpacked rows.
  for (counts in list(c(rep(0L, 7L), rep(5L, 513L)),
                      c(50L, 21L, rep(c(0L, 1L, 3L, 9L, 20L), 107L)))) {
    n <- length(counts)
    A <- Matrix::sparseMatrix(
      i = rep(seq_len(n), counts),
      j = unlist(lapply(counts, function(d) sample.int(n, d))),
      x = rnorm(sum(counts)) / sqrt(mean(counts)), dims = c(n, n)
    )
    At <- Matrix::t(A)
    v <- rnorm(n)
    v <- v / sqrt(sum(v^2))
    for (taylor in c(FALSE, TRUE)) {
      degree <- if (taylor) 16L else 13L
      trial <- .Call(eigencore:::eigencore_arnoldi_ks_filter,
                     At@i, At@p, At@x, At@Dim, 1, v, 2L, 6L, degree, taylor, 1e-10, 1L)
      expect_lte(trial$native_workspace_bytes, 16 * n + 12 * length(A@x))
      # Independently build the six directions before Schur truncation.
      Q <- matrix(v, n, 1L)
      for (j in 1:5) {
        x <- Q[, j]
        for (i in degree:1L) {
          x <- as.numeric(A %*% x)
          if (taylor) x <- Q[, j] + x / i
        }
        for (i in 1:2) x <- x - drop(Q %*% crossprod(Q, x))
        Q <- cbind(Q, x / sqrt(sum(x^2)))
      }
      X <- trial$V
      expect_lt(max(abs(X - Q %*% crossprod(Q, X))), 1e-11)
    }
  }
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

test_that("a final power projection keeps split and nearby conjugate pairs", {
  set.seed(6749)
  bulk <- runif(253, .7, 1.2) * exp(1i * runif(253, 0, pi))
  start <- rnorm(512)
  for (ratio in c(.92, .999)) {
    roots <- c(2.3, 2, 2 * ratio) * exp(1i * c(.17, .43, .62))
    op <- as_operator(filter_blocks(c(roots, bulk)))
    plan <- plan_solver(eigen_problem(op, target = largest_magnitude()),
                        k = 3L, left_vectors = "none")
    filter <- plan$controls$polynomial_trial
    z <- eigencore:::sparse_arnoldi_trial_space(op, start, 3L, filter, 1e-8)
    expect_true(z$converged)
    m <- ncol(z$V)
    expect_lt(m, 10L)
    expect_equal(z$matvecs, filter$width * filter$degree + m)
    # The third root splits a conjugate pair. At the tighter spacing
    # a third complete pair must also survive the original projection.
    need <- if (ratio == .92) roots[1:2] else roots
    theta <- eigen(z$H[seq_len(m), ], symmetric = FALSE, only.values = TRUE)$values
    expect_true(all(rowSums(Mod(outer(c(need, Conj(need)), theta, "-")) < 1e-8) == 1L))
    expect_equal(crossprod(z$V), diag(m), tolerance = 1e-11)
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
    initial <- fit$certificate$completeness$taylor_start
    expect_identical(initial$steps, 256L)
    expect_identical(initial$degree, 16L)
    expect_equal(initial$argument, 12)
    expect_gt(initial$columns, 0L)
    expect_gt(trial$probe_columns, initial$columns)
    expect_equal(work(fit)$operator_columns, fit$matvecs)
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

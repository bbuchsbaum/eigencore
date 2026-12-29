# Nonsymmetric target-completeness probe (R/completeness_nonsym.R).

top_by <- function(ev, target, k) ev[eigencore:::order_indices(ev, target)[seq_len(k)]]

test_that("a Krylov-Schur result that misses a largest-magnitude pair is repaired", {
  set.seed(1)
  A <- matrix(rnorm(300^2), 300) / sqrt(300)
  ev <- eigen(A, only.values = TRUE)$values
  fit <- eig_partial(A, k = 6, target = largest_magnitude())
  cert <- certificate(fit)
  expect_true(cert$passed)
  expect_true(cert$residual_passed)
  expect_true(cert$target_completeness %in% c("probed", "repaired"))
  expect_equal(sort(Mod(values(fit))), sort(Mod(top_by(ev, largest_magnitude(), 6))),
               tolerance = 1e-8)
  expect_identical(cert$completeness$method, "deflated_krylov_schur_probe")
})

test_that("the probe never consumes the caller's random stream", {
  set.seed(2)
  A <- matrix(rnorm(200^2), 200)
  states <- lapply(c("none", "auto"), function(mode) {
    old <- options(eigencore.target_completeness = mode)
    on.exit(options(old))
    set.seed(99)
    fit <- eig_partial(A, k = 4, target = largest_real())
    list(seed = .Random.seed, status = certificate(fit)$target_completeness)
  })
  expect_identical(states[[1]]$seed, states[[2]]$seed)
  expect_identical(states[[1]]$status, "not_checked")
  expect_true(states[[2]]$status %in% c("probed", "repaired"))
})

test_that("an intruder found by the probe and not repaired withholds passed", {
  set.seed(3)
  A <- matrix(rnorm(120^2), 120) / sqrt(120)
  op <- eigencore:::as_operator(A)
  e <- eigen(A)
  # A deliberately wrong set: the 2nd..5th largest-real eigenpairs.
  idx <- order(Re(e$values), decreasing = TRUE)[2:5]
  vals <- e$values[idx]
  vecs <- e$vectors[, idx]
  check <- eigencore:::nonsym_completeness_check(
    op, vals, vecs, largest_real(), tol = 1e-8,
    certify_fn = function(values, vectors) list(passed = FALSE),
    controls = modifyList(eigencore:::nonsym_completeness_controls(),
                          list(exhaust = 0L)))
  expect_identical(check$status, "failed")
  expect_true(check$record$intruder_found)
  expect_false(check$repaired)
  # With a real certificate the merge recovers the true set.
  cert_op <- eigencore:::arnoldi_certificate_operator(op)
  fixed <- eigencore:::nonsym_completeness_check(
    op, vals, vecs, largest_real(), tol = 1e-8,
    certify_fn = function(values, vectors)
      eigencore:::certify_general_eigen_operator(cert_op, values, vectors, tol = 1e-8))
  expect_identical(fixed$status, "repaired")
  expect_equal(sort(Re(fixed$values)), sort(Re(top_by(e$values, largest_real(), 4))),
               tolerance = 1e-8)
})

test_that("a conjugate partner more preferred than the edge is an intruder", {
  # Spectrum 3 +- 2i, 1, 0.5, ...: for largest_imaginary k = 2 the set
  # {3 - 2i, 1} is wrong although 3 - 2i's partner is in span(Re x, Im x).
  set.seed(4)
  D <- diag(c(1, 0.5, -1, -2, 0))
  D[1:2, 1:2] <- matrix(c(3, -2, 2, 3), 2)
  P <- qr.Q(qr(matrix(rnorm(25), 5)))
  A <- P %*% D %*% t(P)
  e <- eigen(A)
  pick <- c(which.min(Im(e$values)), which.min(Mod(e$values - 1)))
  check <- eigencore:::nonsym_completeness_check(
    eigencore:::as_operator(A), e$values[pick], e$vectors[, pick],
    largest_imaginary(), tol = 1e-8,
    certify_fn = function(values, vectors) list(passed = FALSE))
  expect_true(check$record$intruder_found)
  expect_identical(check$status, "failed")
})

test_that("linearly dependent returned vectors are inconclusive, never verified", {
  set.seed(5)
  A <- matrix(rnorm(60^2), 60)
  e <- eigen(A)
  i <- which.max(Re(e$values))
  check <- eigencore:::nonsym_completeness_check(
    eigencore:::as_operator(A), rep(e$values[i], 2), cbind(e$vectors[, i], e$vectors[, i]),
    largest_real(), tol = 1e-8,
    certify_fn = function(values, vectors) list(passed = FALSE))
  expect_identical(check$status, "inconclusive")
})

test_that("shift-invert and sparse general-pencil Arnoldi results are probed", {
  set.seed(6)
  A <- matrix(rnorm(150^2), 150)
  fit <- eig_partial(A, 4, target = nearest(0.3))
  expect_true(certificate(fit)$target_completeness %in% c("probed", "repaired"))
  expect_true(certificate(fit)$passed)
  ev <- eigen(A, only.values = TRUE)$values
  expect_equal(sort(Mod(values(fit) - 0.3)), sort(Mod(ev - 0.3))[1:4], tolerance = 1e-8)

  S <- Matrix::rsparsematrix(400, 400, 0.02) + Matrix::Diagonal(400, 1)
  B <- Matrix::Diagonal(x = stats::runif(400, 1, 2))
  pfit <- eig_partial(S, B = B, k = 3, target = largest_real())
  expect_true(certificate(pfit)$target_completeness %in% c("probed", "repaired"))
  pev <- eigen(solve(as.matrix(B), as.matrix(S)), only.values = TRUE)$values
  expect_equal(sort(Re(values(pfit))), sort(Re(top_by(pev, largest_real(), 3))),
               tolerance = 1e-7)
})

test_that("completeness = 'none' leaves nonsymmetric results not_checked", {
  set.seed(7)
  A <- matrix(rnorm(100^2), 100)
  old <- options(eigencore.target_completeness = "none")
  on.exit(options(old))
  fit <- eig_partial(A, 3, target = largest_real())
  expect_identical(certificate(fit)$target_completeness, "not_checked")
  expect_false(certificate(fit)$passed)
  expect_true(certificate(fit)$residual_passed)
})

# P27: a dense ring of eigenvalue moduli at the wanted edge. Krylov-Schur
# converges ring eigenvalues in an order set by their angular isolation, not
# by moduli that differ by ~1e-5, so before P27 the main solve returned a set
# missing several pairs and the single complement probe certified it.
nonsym_ring_matrix <- function(n, npairs, width, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  T <- matrix(0, n, n)
  vals <- complex(0)
  j <- 1L
  for (p in seq_len(npairs)) {
    r <- 1 - width * stats::runif(1)
    phi <- stats::runif(1, 0.05, pi - 0.05)
    T[j:(j + 1L), j:(j + 1L)] <- matrix(c(r * cos(phi), -r * sin(phi),
                                          r * sin(phi), r * cos(phi)), 2)
    vals <- c(vals, r * exp(1i * phi), r * exp(-1i * phi))
    j <- j + 2L
  }
  rest <- n - j + 1L
  d <- 0.95 * sqrt(stats::runif(rest)) * sample(c(-1, 1), rest, TRUE)
  T[cbind(j:n, j:n)] <- d
  Q <- qr.Q(qr(matrix(stats::rnorm(n * n), n)))
  list(A = Q %*% T %*% t(Q), values = c(vals, d))
}

test_that("a dense ring at the edge is repaired or declined, never certified wrong (P27)", {
  ring <- nonsym_ring_matrix(600, 60, 2e-3, seed = 2)
  truth <- sort(Mod(ring$values), decreasing = TRUE)[1:6]
  for (s in c(1L, 3L)) {
    fit <- eig_partial(ring$A, k = 6, target = largest_magnitude(), seed = s,
                       left_vectors = "none")
    cert <- certificate(fit)
    correct <- isTRUE(all.equal(sort(Mod(values(fit)), decreasing = TRUE), truth,
                                tolerance = 1e-7))
    expect_true(correct || !isTRUE(cert$passed))
    if (!correct) {
      expect_false(identical(cert$target_completeness, "probed"))
    }
    if (identical(cert$target_completeness, "inconclusive")) {
      expect_match(cert$completeness$reason, "boundary unresolved")
    }
    expect_false(is.null(cert$completeness$crowding_gap))
    expect_gte(cert$completeness$crowding_gap, 0)
  }
})

test_that("a well-separated edge runs a single probe pass (P27)", {
  set.seed(11)
  n <- 400
  d <- c(10, 9, 8, 7, 6, 5, stats::runif(n - 6, -1, 1))
  Q <- qr.Q(qr(matrix(stats::rnorm(n * n), n)))
  T <- diag(d)
  T[upper.tri(T)] <- 0.1 * stats::rnorm(n * (n - 1) / 2) / sqrt(n)
  A <- Q %*% T %*% t(Q)
  fit <- eig_partial(A, k = 3, target = largest_real(), left_vectors = "none")
  cert <- certificate(fit)
  expect_true(cert$passed)
  expect_identical(cert$target_completeness, "probed")
  expect_null(cert$completeness$boundary_passes)
  expect_equal(sort(values(fit)), c(8, 9, 10), tolerance = 1e-8)
})

test_that("boundary helpers: edge spacing and probe agreement (P27)", {
  ns <- asNamespace("eigencore")
  # Conjugate partners share a key and collapse; spacing is relative.
  expect_equal(ns$nonsym_edge_spacing(c(2, 2, 1.9, 1.9, 1.7), take = 10,
                                      collapse = 1e-12, scale = 2),
               stats::median(c(0.1, 0.2)) / 2)
  expect_true(is.na(ns$nonsym_edge_spacing(c(1, 1), 5, 1e-12, 1)))
  a <- list(key = c(1, 0.9), theta = c(1i, .9), res = c(1e-10, 1e-10),
            converged_values = c(TRUE, TRUE))
  b <- list(key = c(0.95, 0.9), theta = c(.95i, .9), res = c(1e-10, 1e-10),
            converged_values = c(TRUE, TRUE))
  expect_true(ns$nonsym_probe_agree(a, a, resolution = 1e-4, margin = 0))
  other <- a
  other$theta[1] <- -1i
  expect_true(ns$nonsym_probe_agree(a, other, resolution = 1e-4, margin = 0))
  other$theta[1] <- 1
  expect_false(ns$nonsym_probe_agree(a, other, resolution = 1e-4, margin = 0))
  other <- a
  other$theta[2] <- .9i
  expect_false(ns$nonsym_probe_agree(a, other, 1e-4, 0, wanted = 2L))
  other <- lapply(a, rev)
  expect_true(ns$nonsym_probe_agree(a, other, 1e-4, 0, wanted = 2L))
  expect_false(ns$nonsym_probe_agree(a, a, 1e-4, 0, wanted = 3L))
  expect_false(ns$nonsym_probe_agree(a, b, resolution = 1e-4, margin = 0))
  expect_false(ns$nonsym_probe_agree(a, list(key = 1, res = 1, converged_values = FALSE),
                                     resolution = 1e-4, margin = 0))
})

test_that("probe agreement can include a complete tie but never part of one", {
  group <- function(theta) {
    n <- length(theta)
    list(theta = theta, key = Mod(theta), res = rep(1e-12, n),
         converged_values = rep(TRUE, n))
  }
  a <- group(c(1i, -1i, 1, -1, .8))
  b <- group(c(1, -1, 1i, -1i, .75))
  match_group <- function(x) {
    eigencore:::nonsym_tied_probe_agree(a, x, 2L, 1e-4, 2e-8)
  }
  # The partial windows are disjoint. Comparing all four identifies
  # the same roots even though their order is arbitrary.
  expect_false(eigencore:::nonsym_probe_agree(a, b, 1e-4, 2e-8, 2L))
  expect_true(match_group(b))
  expect_false(match_group(group(c(1, -1, 1i, .75))))
  expect_false(match_group(group(c(1, -1, 1, -1, .75))))
  expect_false(match_group(group(c(1, -1, 1i, -1i))))
  expect_false(match_group(group(c(1, -1, 1i, -1i, 1 - 1e-5))))
  expect_false(match_group(group(c(1, -1, 1i, -1i * (1 - 1e-7), .75))))
  wrong <- exp(1i * (pi / 2 - 1e-6))
  expect_false(match_group(group(c(1, -1, wrong, Conj(wrong), .75))))
  partial <- b
  partial$converged_values[3L] <- FALSE
  expect_false(match_group(partial))
  loose <- b
  loose$res[1L] <- 1e-5
  expect_false(match_group(loose))
  loose$res[1L] <- NA_real_
  expect_false(match_group(loose))
})

test_that("a stalled tight complement search can recover a crowded dense ring", {
  skip_on_cran()
  ring <- nonsym_ring_matrix(727L, 103L, 4e-4, 99268L)
  fit <- eig_partial(ring$A, 12L, largest_magnitude(), seed = 9L,
                     left_vectors = "none", allow_dense_fallback = "never")
  expect_true(fit$certificate$passed)
  expected <- ring$values[order(-Mod(ring$values))[1:12]]
  distance <- Mod(outer(expected, fit$values, "-"))
  expect_true(all(rowSums(distance < 1e-7) == 1L))
  expect_true(all(colSums(distance < 1e-7) == 1L))
  check <- fit$certificate$completeness
  expect_equal(fit$matvecs, sum(fit$restart$attempt_history$matvecs) + check$operator_columns)
  # A merge rechecks the whole result. Legacy matvecs includes that
  # block, whereas typed work reports all residual blocks separately.
  attempts <- nrow(fit$restart$attempt_history)
  checks <- attempts + check$merge_certifications
  # A real dense operator applies the real and imaginary columns
  # together for each complex residual block.
  expect_equal(work(fit)$certification_operator_block_calls, checks)
  expect_equal(work(fit)$certification_operator_columns, 2L * 12L * checks)
  expect_equal(work(fit)$operator_columns, fit$matvecs - 12L * check$merge_certifications)
})

test_that("the dense complement limit respects explicit memory controls", {
  ctl <- eigencore:::nonsym_completeness_controls
  old <- options(eigencore.nonsym_probe_exhaust_limit = NULL)
  on.exit(options(old))
  expect_equal(ctl(1024L, 6L, dense = TRUE)$exhaust_limit, 1024L)
  expect_equal(ctl(1025L, 6L, dense = TRUE)$exhaust_limit, 400L)
  expect_equal(ctl(600L, 6L, dense = FALSE)$exhaust_limit, 400L)
  options(eigencore.nonsym_probe_exhaust_limit = 150L)
  expect_equal(ctl(600L, 6L, dense = TRUE)$exhaust_limit, 150L)
})

# Mix rotation blocks by a sparse similarity. Return the first h
# conjugate pairs and the alternative that substitutes the next pair.
sparse_rotation_pairs <- function(seed, angles, radii, scale, condition = 1, h = 4L) {
  blocks <- function(z) {
    j <- 2L * seq_along(z)
    Matrix::sparseMatrix(i = c(j - 1L, j, j - 1L, j), j = c(j - 1L, j - 1L, j, j),
                         x = c(Re(z), Im(z), -Im(z), Re(z)))
  }
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  f <- angles()
  z <- radii() * exp(1i * f)
  n <- 2L * length(z)
  perm <- sample.int(n)
  U <- blocks(exp(1i * runif(n / 2, .15, 1.4)))[, perm]
  d <- exp(runif(n, -log(condition) / 2, log(condition) / 2))
  L <- Matrix::Diagonal(x = d) %*% U
  A <- L %*% blocks(z) %*% Matrix::t(U) %*% Matrix::Diagonal(x = 1 / d)
  j <- 2L * seq_len(h)
  V <- as.matrix(L[, j - 1L]) - 1i * as.matrix(L[, j])
  V <- sweep(V, 2, sqrt(colSums(Mod(V)^2)), "/")
  pairs <- function(i) c(z[i], Conj(z[i])) * scale
  list(op = as_operator(A * scale), X = cbind(V, Conj(V)), values = pairs(seq_len(h)),
       wanted = pairs(c(seq_len(h - 1L), h + 1L)))
}

# Known top two pairs. A third pair sits just below the cutoff, and
# the next two make a group of six extra real directions.
window_pairs <- function(gap = 6e-5, outer = .986, scale = 1) {
  sparse_rotation_pairs(
    7238338L,
    function() {
      f <- runif(289L, .09, pi - .09)
      f[3:8] <- c(1.05, 2.44, .53, 2.11, .65, 2.7)
      f
    },
    function() c(1.04, 1, 1 - gap, .996, .992, outer, .978, .966,
                 sort(runif(281L, .15, .91), decreasing = TRUE)),
    scale, h = 2L)
}

probe_window <- function(a) {
  eigencore:::nonsym_completeness_check(
    a$op, a$values, a$X, largest_magnitude(), 1e-8,
    certify_fn = function(...) stop("unexpected repair"),
    screen_width = 36L, start_steps = 144L)
}

test_that("a sparse sub-resolution cutoff needs a separated and checked outer window", {
  for (s in 2^c(-70, 0, 70)) {
    a <- window_pairs(scale = s)
    state <- .Random.seed
    checked <- probe_window(a)
    expect_identical(.Random.seed, state)
    expect_identical(checked$status, "probed")
    expect_identical(checked$values, a$values)
    expect_identical(checked$vectors, a$X)
    r <- checked$record
    w <- r$boundary_window
    expect_true(w$resolved && w$outside_checked && r$boundary_resolved)
    expect_false(r$exhausted)
    expect_identical(r$boundary_passes, 3L)
    expect_identical(w$added, 6L)
    expect_equal(w$inner_gap, 6e-5 / 1.04, tolerance = 1e-8)
    expect_equal(w$outer_gap, .006 / 1.04, tolerance = 1e-8)
    expect_lt(w$invariance_defect / s, 1e-7)
    expect_lt(r$crowding_gap, 1e-4)
    expect_lt(r$operator_block_calls, r$operator_columns)
    expect_length(r$power_starts, 3L)
  }
  for (a in list(window_pairs(gap = 3e-8), window_pairs(outer = .992))) {
    x <- probe_window(a)
    expect_identical(x$status, "inconclusive")
    expect_false(isTRUE(x$record$boundary_window$resolved))
  }
  old <- options(eigencore.nonsym_probe_resolution = 1e-4)
  on.exit(options(old))
  manual <- probe_window(window_pairs())
  expect_identical(manual$status, "inconclusive")
  expect_null(manual$record$boundary_window)
  expect_null(manual$record$power_starts)
})

test_that("a dense magnitude window verifies the neighbours beyond an isolated gap", {
  # Extend the rotation blocks by zero roots, past the automatic limit
  # for spanning a crowded complement in full.
  dense_check <- function(a) {
    B <- as.matrix(a$op$metadata$matrix)
    A <- matrix(0, 1056L, 1056L)
    A[seq_len(nrow(B)), seq_len(ncol(B))] <- B
    X <- rbind(a$X, matrix(0, nrow(A) - nrow(B), ncol(a$X)))
    eigencore:::nonsym_completeness_check(
      as_operator(A), a$values, X, largest_magnitude(), 1e-8,
      certify_fn = function(...) stop("unexpected repair"), screen_width = 56L)
  }
  a <- window_pairs()
  seed <- .Random.seed
  checked <- dense_check(a)
  expect_identical(.Random.seed, seed)
  expect_identical(checked$status, "probed")
  expect_identical(checked$values, a$values)
  r <- checked$record
  w <- r$boundary_window
  expect_true(w$resolved && w$outside_checked && r$boundary_resolved)
  expect_false(r$exhausted)
  expect_identical(r$boundary_passes, 3L)
  expect_equal(w$inner_gap, 6e-5 / 1.04, tolerance = 1e-8)
  expect_equal(w$outer_gap, .006 / 1.04, tolerance = 1e-8)
  expect_lt(w$invariance_defect, 1e-7)
  expect_lt(r$operator_block_calls, r$operator_columns)
  for (bad in list(window_pairs(gap = 3e-8), window_pairs(outer = .992))) {
    x <- dense_check(bad)
    expect_identical(x$status, "inconclusive")
    expect_false(isTRUE(x$record$boundary_window$resolved))
  }
  old <- options(eigencore.nonsym_probe_resolution = 1e-4)
  on.exit(options(old))
  manual <- dense_check(a)
  expect_identical(manual$status, "inconclusive")
  expect_null(manual$record$boundary_window)
  expect_null(manual$record$power_starts)
})

test_that("agreement across the resolution threshold cannot waive the window check", {
  raw <- eigencore:::nonsym_deflated_probe
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      p <- raw(op, Q, kind, tol, controls, stream)
      # The second gap just clears the threshold. The change is small
      # enough for agreement but inconsistent with the projected roots.
      if (stream == 1009L) p$theta[1:2] <- p$theta[1:2] * (1 - 7e-5)
      p
    }, .package = "eigencore")
  x <- probe_window(window_pairs())
  expect_identical(x$status, "inconclusive")
  expect_lt(x$record$crowding_gap, 1e-4)
  expect_false(isTRUE(x$record$boundary_window$resolved))
  expect_false(x$record$boundary_resolved)
})

test_that("the enlarged complement must reproduce each outside root and charge every block", {
  raw <- eigencore:::nonsym_deflated_probe
  calls <- list()
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      p <- raw(op, Q, kind, tol, controls, stream)
      calls[[length(calls) + 1L]] <<- list(width = ncol(Q), stream = stream,
                                          products = p$matvecs, columns = ncol(p$basis))
      # Same moduli, different arguments. Preserve conjugate partners.
      if (ncol(Q) > 4L) p$theta[1:2] <- -p$theta[1:2]
      p
    }, .package = "eigencore")
  x <- probe_window(window_pairs())
  expect_identical(x$status, "inconclusive")
  r <- x$record
  expect_true(r$boundary_window$outside_checked)
  expect_false(r$boundary_window$resolved)
  expect_identical(vapply(calls, function(p) p$width, 1L), c(4L, 4L, 10L))
  expect_length(unique(vapply(calls, function(p) p$stream, 1L)), 3L)
  products <- sum(vapply(calls, function(p) p$products, 1L))
  expect_equal(r$operator_columns, products + 4L + calls[[2L]]$columns + 10L)
  expect_equal(r$operator_block_calls, products + 3L)
})

test_that("an enlarged block must rank the original set first and be well conditioned", {
  # Isolate the direct ranking guard on an exact invariant block.
  check <- function(preferred = 1, coupling = 0) {
    top <- c(1.2, preferred)
    extra <- c(-.99994, .99)
    rest <- c(-.96, .94)
    roots <- c(top, extra, rest)
    A <- diag(roots)
    A[2, 4] <- coupling
    I <- diag(length(roots))
    start <- list(used = TRUE, growth = .1, columns = 8L, steps = 8L)
    pass <- list(probe = list(power_start = start, basis = I[, 3:6]),
                 verdict = list(theta = roots[3:6], key = abs(roots[3:6]),
                                res = numeric(4L), converged_values = rep(TRUE, 4L),
                                margin = 1e-8))
    eigencore:::nonsym_boundary_window(
      I[, 1:2], top, pass, 2L, 1.2, 1e-4, 1e-8, function(X) A %*% X,
      function(W, cutoff) list(converged = TRUE, power_start = start,
                               theta = rest, residuals = numeric(2L)))
  }
  expect_true(check()$resolved)
  # All four roots are still in the block but the second has slipped
  # behind a neighbour. A match to the union would be insufficient.
  swapped <- check(preferred = .999)
  expect_false(swapped$resolved)
  expect_false(swapped$outside_checked)
  ill <- check(coupling = 1e3)
  expect_gt(ill$condition, 1e4)
  expect_false(ill$resolved)
  expect_false(ill$outside_checked)
})

omitted_sector <- function() {
  sparse_rotation_pairs(
    51432L, function() runif(404, .05, pi - .05),
    function() c(seq(1.005, 1.003, length.out = 4)[1:3], 1, 1.0003, .993,
                 sort(runif(398, .75, .9995), decreasing = TRUE)), 2^-70)
}

test_that("late convergence after a long start cannot hide a larger sparse pair", {
  # The first six converged complement roots can miss the pair at
  # 1.0003 even though their moduli look comfortably separated from 1.
  a <- sparse_rotation_pairs(
    3567024L, function() runif(276L, .05, pi - .05),
    function() c(seq(1.005, 1.003, length.out = 5L)[1:4], 1, 1.0003, .993,
                 sort(runif(269L, .75, .9995), decreasing = TRUE)), 2^70, h = 5L)
  verify <- function(values, vectors) eigencore:::certify_general_eigen_operator(
    eigencore:::arnoldi_certificate_operator(a$op), values, vectors, tol = 1e-8)
  expect_true(verify(a$values, a$X)$passed)
  state <- .Random.seed
  for (steps in c(224L, eigencore:::sparse_magnitude_start_steps(552L, 10L))) {
    check <- function(certify) eigencore:::nonsym_completeness_check(
      a$op, a$values, a$X, largest_magnitude(), tol = 1e-8, certify_fn = certify,
      screen_width = 36L, start_steps = steps)
    expect_true(check(function(...) list(passed = FALSE))$status %in% c("failed", "inconclusive"))
    fixed <- check(verify)
    expect_identical(fixed$status, "repaired")
    err <- Mod(outer(fixed$values, a$wanted, "-")) / max(Mod(a$wanted))
    expect_true(all(rowSums(err < 1e-8) == 1L) && all(colSums(err < 1e-8) == 1L))
    expect_identical(state, .Random.seed)
  }
})

test_that("a dense retry cannot forget the missing pair from a rounded search", {
  a <- omitted_sector()
  op <- as_operator(as.matrix(a$op$metadata$matrix))
  cert <- function(values, vectors) eigencore:::certify_general_eigen_operator(
    eigencore:::arnoldi_certificate_operator(op), values, vectors, tol = 1e-8)
  expect_true(cert(a$values, a$X)$passed)
  state <- .Random.seed
  check <- function(certify, width) eigencore:::nonsym_completeness_check(
    op, a$values, a$X, largest_magnitude(), tol = 1e-8, certify_fn = certify,
    screen_width = width)
  denied <- check(function(...) list(passed = FALSE), NULL)
  expect_true(denied$status %in% c("failed", "inconclusive"))
  fixed <- check(cert, 56L)
  expect_identical(fixed$status, "repaired")
  err <- Mod(outer(fixed$values, a$wanted, "-")) / max(Mod(a$wanted))
  expect_true(all(rowSums(err < 1e-8) == 1L) && all(colSums(err < 1e-8) == 1L))
  report <- fixed$record
  starts <- report$power_starts
  expect_identical(starts[[1L]]$steps, 192L)
  discarded <- report$mixed_screen$discarded_start
  if (!is.null(discarded)) {
    expect_true(report$mixed_screen$suspect)
    expect_identical(starts[[1L]], discarded)
    expect_identical(starts[[2L]]$steps, 192L)
  }
  expect_gt(report$operator_columns, sum(vapply(starts, function(s) s$columns, integer(1))))
  expect_identical(.Random.seed, state)
})

test_that("a stalled sparse complement cannot certify the wrong angular sector", {
  a <- omitted_sector()
  cert <- function(values, vectors) eigencore:::certify_general_eigen_operator(
    eigencore:::arnoldi_certificate_operator(a$op), values, vectors, tol = 1e-8)
  expect_true(cert(a$values, a$X)$passed)
  expect_lt(min(Mod(a$values)), min(Mod(a$wanted)))
  state <- .Random.seed
  for (width in list(NULL, 36L)) {
    check <- function(certify) eigencore:::nonsym_completeness_check(
      a$op, a$values, a$X, largest_magnitude(), tol = 1e-8, certify_fn = certify,
      screen_width = width, start_steps = if (!is.null(width)) 144L)
    denied <- check(function(...) list(passed = FALSE))
    expect_true(denied$status %in% c("failed", "inconclusive"))
    fixed <- check(cert)
    expect_identical(fixed$status, "repaired")
    err <- Mod(outer(fixed$values, a$wanted, "-")) / max(Mod(a$wanted))
    expect_true(all(rowSums(err < 1e-8) == 1L) && all(colSums(err < 1e-8) == 1L))
    starts <- fixed$record$power_starts
    expect_true(any(vapply(starts, function(s) s$steps == 4096L, logical(1))))
    charged <- sum(vapply(starts, function(s) s$columns, integer(1)))
    expect_gt(charged, 0L)
    expect_gt(fixed$record$operator_columns, charged)
    expect_identical(.Random.seed, state)
  }
  old <- options(eigencore.nonsym_probe_restarts = 2L)
  on.exit(options(old))
  limited <- check(function(...) list(passed = FALSE))
  expect_null(limited$record$power_starts)
  expect_true(limited$status %in% c("failed", "inconclusive"))
})

test_that("disagreement with a dense screen needs more than a clean partial retry", {
  n <- 1025L
  A <- diag(c(4:1, rep(.5, n - 4L)))
  X <- diag(n)[, 1:4]
  calls <- list()
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      calls[[length(calls) + 1L]] <<- list(stream = stream, steps = controls$start_steps,
                                            growth = controls$growth_limit)
      # The double search no longer sees the warning from the rounded copy.
      list(theta = c(.5, -.5), residuals = c(0, 0), converged = TRUE, exhausted = FALSE,
           screen = if (!is.null(controls$screen_edge)) list(suspect = TRUE),
           matvecs = 100L, restarts = 1L, subspace = controls$subspace)
    }, .package = "eigencore")
  check <- function() eigencore:::nonsym_completeness_check(
    as_operator(A), as.double(4:1), X, largest_magnitude(), tol = 1e-8,
    certify_fn = function(...) stop("unexpected merge"), screen_width = 56L)
  x <- check()
  expect_identical(x$status, "inconclusive")
  expect_match(x$record$reason, "lost an earlier suspected intruder")
  expect_length(calls, 2L)
  expect_false(identical(calls[[1L]]$stream, calls[[2L]]$stream))
  expect_identical(calls[[1L]]$growth, 96L)
  expect_null(calls[[2L]]$growth)
  expect_identical(calls[[2L]]$steps, 2048L)
  old <- options(eigencore.nonsym_probe_subspace = 72L)
  on.exit(options(old), add = TRUE)
  calls <- list()
  expect_identical(check()$record$subspace, 72L)
  expect_length(calls, 1L)
  expect_null(calls[[1L]]$steps)
  expect_null(calls[[1L]]$growth)
})

test_that("a crowded dense cutoff expands from the width reached on the first pass", {
  calls <- list()
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      calls[[length(calls) + 1L]] <<- list(stream = stream, controls = controls)
      m <- if (is.null(controls$growth_limit)) controls$subspace else controls$growth_limit
      theta <- c(.996, -.95, .9, -.8, .7, -.6, .5, -.4, .3, -.2, .1, -.05)
      list(theta = theta, residuals = rep(0, length(theta)), converged = TRUE,
           exhausted = FALSE, matvecs = m, restarts = 7L, subspace = m)
    }, .package = "eigencore")
  check <- function(n, tol = 1e-8, width = 56L) {
    calls <<- list()
    A <- diag(c(4:1, rep(.5, n - 4L)))
    X <- matrix(0, n, 4L)
    diag(X) <- 1
    eigencore:::nonsym_completeness_check(
      as_operator(A), as.double(4:1), X, largest_magnitude(), tol = tol,
      guard_gap = .001, screen_width = width,
      certify_fn = function(...) stop("unexpected merge"))
  }
  x <- check(1025L)
  expect_identical(x$status, "probed")
  expect_length(calls, 2L)
  expect_null(calls[[1L]]$controls$screen_edge)
  expect_identical(calls[[1L]]$controls$growth_limit, 96L)
  expect_identical(calls[[1L]]$controls$restarts, 8L)
  expect_null(calls[[2L]]$controls$growth_limit)
  expect_identical(calls[[2L]]$controls$subspace, 144L)
  expect_false(identical(calls[[1L]]$stream, calls[[2L]]$stream))
  expect_identical(check(1024L)$record$subspace, 84L)
  expect_identical(check(1025L, tol = 1e-10)$record$subspace, 84L)
  expect_identical(check(1025L, width = NULL)$record$subspace, 84L)
})

test_that("only a stalled automatic dense retry can expand to the whole large complement", {
  calls <- list()
  succeed <- FALSE
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      m <- controls$subspace
      full <- m == op$dim[1L] - ncol(Q)
      calls[[length(calls) + 1L]] <<- c(m, controls$restarts)
      list(theta = c(.5, -.5), residuals = c(0, 0),
           converged = full || (succeed && tol <= 1e-8), exhausted = full,
           matvecs = m, restarts = if (full) 0L else controls$restarts, subspace = m)
    }, .package = "eigencore")
  check <- function(n, explicit = NULL) {
    calls <<- list()
    A <- diag(c(4:1, rep(.5, n - 4L)))
    X <- matrix(0, n, 4L)
    diag(X) <- 1
    eigencore:::nonsym_completeness_check(
      as_operator(A), as.double(4:1), X, largest_real(), tol = 1e-8, screen_width = 48L,
      controls = explicit, certify_fn = function(...) stop("unexpected merge"))
  }
  x <- check(1025L)
  expect_identical(x$status, "probed")
  expect_equal(x$record$stalled_exhaustions, 1L)
  expect_equal(x$record$operator_columns, 4L + 48L + 48L + 1021L)
  expect_equal(calls, list(c(48L, 100L), c(48L, 100L), c(1021L, 1000L)))
  expect_identical(check(2048L)$status, "probed")
  expect_identical(check(2049L)$status, "inconclusive")
  expect_length(calls, 2L)
  succeed <- TRUE
  expect_identical(check(1025L)$status, "probed")
  expect_length(calls, 2L)
  succeed <- FALSE
  controls <- eigencore:::nonsym_completeness_controls(1025L, 4L, "largest_real", TRUE)
  expect_identical(check(1025L, controls)$status, "inconclusive")
  expect_length(calls, 2L)
  old <- options(eigencore.nonsym_probe_exhaust_limit = 150L)
  on.exit(options(old), add = TRUE)
  expect_identical(check(1025L)$status, "inconclusive")
  expect_length(calls, 2L)
})

test_that("a low-rank real-part retry leaves the first probe and explicit budgets alone", {
  calls <- list()
  stall <- TRUE
  testthat::local_mocked_bindings(
    nonsym_deflated_probe = function(op, Q, kind, tol, controls, stream) {
      m <- controls$subspace
      full <- m == op$dim[1L] - ncol(Q)
      calls[[length(calls) + 1L]] <<- list(m, controls$restarts, controls$panel_probe,
                                           controls$screen_edge)
      list(theta = c(.5, -.5), residuals = c(0, 0), converged = !stall || full,
           exhausted = full, matvecs = m, restarts = if (full) 0L else controls$restarts,
           subspace = m)
    }, .package = "eigencore")
  build <- function(n = 1025L, k = 3L, target = largest_real(), left = "none", ...) {
    A <- diag(c(4:1, rep(.5, n - 4L)))
    A[5L, 6L] <- .01
    plan_solver(eigen_problem(A, target = target), k = k, left_vectors = left, ...)
  }
  probe <- function(plan) {
    calls <<- list()
    op <- plan$problem$A
    X <- matrix(0, op$dim[1L], 3L)
    diag(X) <- 1
    eigencore:::nonsym_completeness_apply(
      op, as.double(4:2), X, list(passed = TRUE, scale = 4), 3L, largest_real(),
      tol = 1e-8, certify = TRUE, plan = plan,
      certify_fn = function(...) stop("unexpected merge"))
  }
  plan <- build()
  expect_true(plan$controls$complement_full_retry)
  expect_null(plan$controls$complement_screen)
  expect_true(build(k = 1L, target = smallest_real())$controls$complement_full_retry)
  expect_true(build(n = 2048L, k = 2L)$controls$complement_full_retry)
  expect_null(build(n = 1024L)$controls$complement_full_retry)
  expect_null(build(n = 2049L)$controls$complement_full_retry)
  expect_null(build(target = largest_magnitude())$controls$complement_full_retry)
  expect_null(build(method = auto(max_subspace = 28L))$controls$complement_full_retry)
  expect_null(build(left = "compute")$controls$complement_full_retry)
  expect_null(build(certify = FALSE)$controls$complement_full_retry)
  x <- probe(plan)
  expect_true(x$certificate$passed)
  expect_equal(x$certificate$completeness$stalled_exhaustions, 1L)
  expect_equal(x$columns, 3L + 56L + 56L + 1022L)
  ordinary <- list(56L, 100L, FALSE, NULL)
  expect_equal(calls, list(ordinary, ordinary, list(1022L, 1000L, FALSE, NULL)))
  stall <- FALSE
  expect_true(probe(plan)$certificate$passed)
  expect_equal(calls, list(ordinary))
  stall <- TRUE
  limited <- build(maxit = 3L)
  expect_null(limited$controls$complement_full_retry)
  expect_false(probe(limited)$certificate$passed)
  expect_equal(calls, list(ordinary, list(56L, 1000L, FALSE, NULL)))
  # A probe option supplied after planning must still prevent expansion.
  old <- options(eigencore.nonsym_probe_restarts = 13L)
  on.exit(options(old), add = TRUE)
  expect_false(probe(plan)$certificate$passed)
  expect_equal(calls, rep(list(list(56L, 13L, FALSE, NULL)), 2L))
})

test_that("a loose modulus estimate inside the margin does not prove a tie", {
  a <- sparse_rotation_pairs(
    61489L, function() runif(702, .05, pi - .05),
    function() c(seq(1.002, 1.001, length.out = 4)[1:3], 1, 1.0000001, .993,
                 seq(.99, .97, length.out = 7), sort(runif(689, .2, .84), decreasing = TRUE)),
    2^70, condition = 2)
  result <- eigencore:::nonsym_completeness_check(
    a$op, a$values, a$X, largest_magnitude(), tol = 1e-8,
    certify_fn = function(...) list(passed = FALSE), screen_width = 36L)
  expect_true(result$status %in% c("failed", "inconclusive"))
})

test_that("power growth can veto a negative finding, including an unsafe start", {
  v <- list(key = c(.99, 1.1), converged_values = c(TRUE, FALSE), margin = 1e-8)
  ok <- function(g, used = TRUE) {
    start <- list(steps = 128L, columns = 128L, used = used, growth = g)
    eigencore:::nonsym_power_consistent(start, v, 1)
  }
  expect_true(ok(.99^128))
  expect_false(ok(.999^128))
  expect_false(ok(1e-3, FALSE))
  expect_true(ok(1e-6, FALSE))
  expect_false(ok(NA_real_))
})

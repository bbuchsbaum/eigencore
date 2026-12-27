scan_dense_identity <- function(payload, src) {
  .Call("eigencore_dense_identity", payload, src, PACKAGE = "eigencore")
}

test_that("dense statistics preserve the full identity stream and column reductions", {
  set.seed(6811L)
  for (n in c(8:17, 124:132, 255:257, 513L)) {
    A <- matrix(rnorm(n * n), n)
    A[1:8, 1L] <- c(0, -0, pi, 1, -1, 0, -0, 0)
    A[, 2L] <- 0
    A[, 3L] <- 2^-1030
    A[, 4L] <- 2^-520
    dimnames(A) <- list(NULL, as.character(seq_len(n)))
    attr(A, "offset") <- -0
    norms <- eigencore:::col_norms(A)
    one <- .Call("eigencore_dense_one_norm", A, PACKAGE = "eigencore")
    # Start the matrix at each position in a four-word digest round.
    for (prefix in 0:3) {
      payload <- list(numeric(prefix), A, "after", -1)
      scan <- scan_dense_identity(payload, A)
      expect_identical(scan[[1L]], eigencore:::stable_raw_hash(payload))
      expect_identical(scan[[2L]], norms)
      expect_identical(scan[[3L]], one)
    }
  }
})

test_that("digest alignment cannot move a full group into the scalar norm tail", {
  # Rounding 0.4^2 before adding 0.1^2 can change the final norm by
  # one bit. Compare to the standalone reduction in the same process
  # without assuming either rounding choice.
  for (n in c(16:18, 128:130)) {
    A <- matrix(0, n, n)
    last <- n - n %% 8L
    A[last - 15L, ] <- 0.1
    A[last - 7L, ] <- 0.4
    norms <- eigencore:::col_norms(A)
    for (prefix in 0:3) {
      payload <- list(numeric(prefix), A)
      scan <- scan_dense_identity(payload, A)
      expect_identical(scan[[2L]], norms)
      expect_identical(scan[[1L]], eigencore:::stable_raw_hash(payload))
    }
  }
})

test_that("overflow and nonfinite columns fall back without losing NA and NaN distinctions", {
  A <- diag(33L)
  hashes <- character()
  for (v in c(NA_real_, NaN, -Inf, Inf, .Machine$double.xmax)) {
    A[31L, 33L] <- v
    payload <- list(A, 1:5)
    scan <- scan_dense_identity(payload, A)
    expect_identical(scan, list(eigencore:::stable_raw_hash(payload), NULL, NULL))
    hashes <- c(hashes, scan[[1L]])
  }
  expect_length(unique(hashes), 5L)
  expect_error(scan_dense_identity(A, matrix(1, 8L, 9L)), "square double")
  expect_error(scan_dense_identity(A, diag(7L)), "at least eight")
  expect_identical(scan_dense_identity(1, A),
                   list(eigencore:::stable_raw_hash(1), NULL, NULL))
})

test_that("a general dense plan reuses column statistics without assuming symmetry", {
  set.seed(7231)
  A <- matrix(rnorm(515^2), 515L)
  A[, 4L] <- 0
  A[1L, ] <- 100 * A[1L, ]
  op <- as_operator(A)
  id <- operator_identity(op)
  expect_false(eigencore:::dense_exact_symmetric_flag(op))
  expect_identical(id$revision, eigencore:::stable_raw_hash(
    eigencore:::builtin_operator_identity_payload(op)
  ))
  # Resolve through the same operator memo as the certificate. A fresh
  # column scan here would hide a failure to reuse the measurements.
  bound <- eigencore:::operator_memoised_value(
    op, "two_norm_structural_bound", stop("missing column bound")
  )
  expect_identical(bound$value, max(eigencore:::col_norms(A)))
  expect_equal(bound$value, max(sqrt(colSums(A^2))), tolerance = 1e-13)
  expect_equal(eigencore:::two_norm_upper_bound(op), norm(A, "F"), tolerance = 1e-13)
  other <- op
  other$metadata$source <- t(A)
  expect_false(identical(operator_identity(other), id))
  expect_identical(eigencore:::two_norm_structural_bound(other)$value,
                   max(eigencore:::col_norms(t(A))))
})

test_that("cached column statistics do not follow a changed operator", {
  set.seed(6812L)
  n <- 513L
  B <- matrix(rnorm(n * n), n)
  A <- B + t(B)
  op <- as_operator(A)
  identity <- operator_identity(op)
  check <- function(x, M, replaced = FALSE) {
    payload <- eigencore:::builtin_operator_identity_payload(x)
    expect_identical(operator_identity(x)$revision, eigencore:::stable_raw_hash(payload))
    norms <- eigencore:::col_norms(M)
    expect_identical(eigencore:::two_norm_structural_bound(x)$value, max(norms))
    # A replaced matrix must bypass the operator memo, so the upper
    # bound uses the original uncached Frobenius norm implementation.
    frob <- if (replaced) norm(M, "F") else eigencore:::residual_norm(norms)
    expect_identical(eigencore:::two_norm_upper_bound(x), frob)
    expect_identical(eigencore:::inertia_context(x)$normA,
                     .Call("eigencore_dense_one_norm", M, PACKAGE = "eigencore"))
  }
  check(op, A)
  other <- op
  other$metadata$source[n, n] <- 100 * n
  expect_false(identical(operator_identity(other), identity))
  check(other, other$metadata$source, replaced = TRUE)
  check(op, A)
  plan <- plan_solver(eigen_problem(op), k = 1L)
  saved <- serialize(plan, NULL)
  dummy <- as_operator(diag(2L))
  for (j in seq_len(513L)) {
    eigencore:::operator_memoised_value(dummy, paste0("discard.", j), TRUE)
  }
  restored <- unserialize(saved)
  # Deserializing a closure can itself change its representation. Querying
  # a restored plan must leave that representation untouched.
  before <- serialize(restored, NULL)
  check(restored$problem$A, A)
  expect_identical(serialize(restored, NULL), before)
  expect_identical(operator_identity(restored$problem$A), identity)
  expect_identical(operator_identity(restored), operator_identity(plan))
})

test_that("immediate dense inputs keep the ordinary plan identity and source checks", {
  set.seed(90613)
  prepare <- eigencore:::eigen_plan_source
  for (n in c(512L, 519L, 641L)) {
    M <- matrix(rnorm(n * n), n)
    A <- M + t(M)
    A[n, 1L] <- -0
    A[1L, n] <- 0
    dimnames(A) <- list(as.character(seq_len(n)), NULL)
    attr(A, "description") <- list(n, "sample")
    ref <- as_operator(A)
    expect_null(ref$cache$resolved_identity)
    op <- prepare(A)
    expect_true(eigencore:::dense_exact_symmetric_flag(op))
    expect_identical(op$cache$resolved_identity, operator_identity(ref))
    expect_identical(operator_identity(op)$revision, eigencore:::stable_raw_hash(
      eigencore:::builtin_operator_identity_payload(op)))
    expect_identical(eigencore:::dense_lanczos_spread(op, A),
                     eigencore:::dense_lanczos_spread(ref, A))
    expect_identical(eigencore:::inertia_context(op)$normA,
                     .Call("eigencore_dense_one_norm", A, PACKAGE = "eigencore"))
    changed <- op
    changed$metadata$source[n, n] <- 0
    expect_false(identical(operator_identity(changed), operator_identity(op)))
    expect_true(is.na(eigencore:::dense_exact_symmetric_flag(changed)))
  }
  for (x in list(diag(511L), matrix(1, 512, 513), matrix(1L, 512, 512),
                 structure(diag(512L), class = "custom"), as_operator(diag(3L)))) {
    expect_identical(prepare(x), x)
  }
})

test_that("a late mismatch retains the global scale and never promotes approximate symmetry", {
  prepare <- eigencore:::eigen_plan_source
  exact <- eigencore:::dense_exact_symmetric_flag
  n <- 521L
  for (scale in c(2^-500, 1, 2^500)) {
    A <- diag(scale, n)
    A[1L, 1L] <- 32 * scale
    eps <- sqrt(.Machine$double.eps) * A[1L, 1L]
    for (j in c(3L, 128:129, 256:257, 511:513, 520:521)) {
      B <- A
      B[2L, j] <- eps
      op <- prepare(B)
      expect_identical(op$structure$kind, "hermitian")
      expect_false(exact(op))
      expect_identical(operator_identity(op), operator_identity(as_operator(B)))
      B[j, 2L] <- -eps
      op <- prepare(B)
      expect_identical(op$structure$kind, "general")
      expect_false(exact(op))
      expect_identical(operator_identity(op), operator_identity(as_operator(B)))
    }
  }
  A <- diag(n)
  A[129L, 129L] <- .Machine$double.xmax
  expect_true(exact(prepare(A)))
  for (bad in c(NA_real_, Inf, NaN, -Inf)) {
    A[n, 1L] <- A[1L, n] <- bad
    expect_error(eig_partial(A, 1L), "NA, NaN, or Inf")
    A[1L, n] <- 0
    expect_error(prepare(A), "NA, NaN, or Inf")
  }
})

test_that("an early asymmetric pair uses the same identity, norms and global scale", {
  prepare <- eigencore:::eigen_plan_source
  n <- 527L
  eps <- sqrt(.Machine$double.eps)
  for (s in 2^c(-650, -400, 0, 440, 670)) {
    A <- diag(rep(s, n))
    dimnames(A) <- list(NULL, as.character(seq_len(n)))
    attr(A, "name") <- "early discrepancy"
    A[n, n] <- 128 * s
    for (delta in c(.5, 1, 1 + 2^-48, 2, 32, 1e5)) {
      A[2L, 1L] <- delta * eps * A[n, n]
      op <- prepare(A)
      ref <- as_operator(A)
      expect_identical(op$structure$kind, if (delta <= 1) "hermitian" else "general")
      expect_false(eigencore:::dense_exact_symmetric_flag(op))
      expect_identical(operator_identity(op), operator_identity(ref))
      expect_equal(eigencore:::two_norm_structural_bound(op)$value / s,
                   eigencore:::two_norm_structural_bound(ref)$value / s, tolerance = 0)
    }
  }
  A <- diag(n)
  A[1L, 2L] <- 2
  op <- prepare(A)
  expect_identical(op$cache$resolved_identity, operator_identity(as_operator(A)))
  expect_false(eigencore:::dense_exact_symmetric_flag(op))
  A[n, n] <- .Machine$double.xmax
  expect_identical(operator_identity(prepare(A)), operator_identity(as_operator(A)))
  for (bad in c(NA_real_, Inf, NaN, -Inf)) {
    A[n, n] <- bad
    expect_error(prepare(A), "NA, NaN, or Inf")
    A[n, n] <- 1
    A[2L, 1L] <- bad
    expect_error(eig_partial(A, 1L), "NA, NaN, or Inf")
    A[2L, 1L] <- 0
  }
})

test_that("each transpose pair detects mismatches and matching infinities", {
  triangle <- function(A, lower) .Call(eigencore:::eigencore_dense_from_triangle, A, lower)
  scan <- function(A) .Call(eigencore:::eigencore_dense_exact_identity, list(A), A)
  # The identity and triangle paths use 128 and 256 columns per panel.
  # Place a single discrepancy in every lane of an off-diagonal block.
  A <- diag(267L)
  A[3L, 257L] <- -0
  expect_true(is.list(scan(A)))
  for (i in 5:6) for (j in 257:264) {
    B <- A
    B[i, j] <- 1
    expect_identical(scan(B), c(TRUE, FALSE, FALSE))
    expect_identical(triangle(B, TRUE), A)
    B[j, i] <- 1
    expect_true(is.list(scan(B)))
    B[i, j] <- B[j, i] <- Inf
    expect_error(triangle(B, FALSE), "NA, NaN, or Inf")
  }
})

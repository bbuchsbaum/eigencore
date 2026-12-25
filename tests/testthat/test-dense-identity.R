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

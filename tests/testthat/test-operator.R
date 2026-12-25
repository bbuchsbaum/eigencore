test_that("operator memo keys keep every digit across the integer limit", {
  token <- eigencore:::next_operator_memo_token
  environment(token) <- list2env(list(counter = .Machine$integer.max - 2),
                                 parent = environment(token))
  old <- options(digits = 2, scipen = -9)
  on.exit(options(old))
  expect_identical(replicate(4, token()),
                   paste0(eigencore:::eigencore_session_id(), ":",
                          c("2147483646", "2147483647", "2147483648", "2147483649")))
})

test_that("dense operator block apply matches matrix multiplication", {
  A <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 3)
  X <- matrix(c(1, 0, 2, 1), nrow = 2)
  op <- as_operator(A)

  expect_equal(op$apply(X), A %*% X)
  expect_equal(op$apply_adjoint(matrix(1, 3, 2)), t(A) %*% matrix(1, 3, 2))
})

test_that("dense operator block apply honors alpha beta Y contract", {
  A <- matrix(rnorm(12), nrow = 3)
  X <- matrix(rnorm(8), nrow = 4)
  Y <- matrix(rnorm(6), nrow = 3)
  op <- as_operator(A)

  expect_equal(op$apply(X, alpha = 2, beta = -0.5, Y = Y), 2 * A %*% X - 0.5 * Y)
})

test_that("complex dense operator uses native zgemm block apply", {
  A <- matrix(
    c(1 + 2i, -2 + 0.5i, 3 - 1i, 4 + 0i, 5 + 2i, -1i),
    nrow = 3
  )
  X <- matrix(c(1 - 1i, 2 + 0.5i, -3i, 4 + 2i), nrow = 2)
  X_real <- Re(X)
  Y <- matrix(c(1 + 1i, -2i, 3, 0.5 - 0.5i, -1 + 2i, 4i), nrow = 3)
  op <- as_operator(A)

  expect_identical(op$name, "complex_dense_matrix")
  expect_identical(op$dtype, "complex")
  expect_true(op$metadata$native)
  expect_identical(op$metadata$storage, "complex_dense_matrix")
  expect_identical(op$metadata$native_operator_kernel, "dense_complex_zgemm")
  expect_identical(op$metadata$native_scalar_type, "complex128")
  expect_equal(op$apply(X), A %*% X)
  expect_equal(op$apply(X_real), A %*% (X_real + 0i))
  expect_equal(op$apply_adjoint(Y), Conj(t(A)) %*% Y)
  expect_equal(
    op$apply(X, alpha = 1.5 - 0.25i, beta = -0.5 + 0.1i, Y = Y),
    (1.5 - 0.25i) * (A %*% X) + (-0.5 + 0.1i) * Y
  )
})

test_that("native dense apply rejects dimensions beyond LP64 BLAS integer range", {
  status <- .Call("eigencore_dense_apply_int_guard_check", PACKAGE = "eigencore")

  expect_equal(status[["oversized_rows"]], -2L)
  expect_equal(status[["oversized_block_cols"]], -2L)
})

test_that("adjoint operator swaps apply directions", {
  A <- matrix(rnorm(12), nrow = 3)
  op <- adjoint(as_operator(A))
  X <- matrix(rnorm(6), nrow = 3)

  expect_equal(op$apply(X), t(A) %*% X)
})

test_that("adjoint operator preserves native metadata for built-in kernels", {
  dense <- matrix(rnorm(12), nrow = 3)
  complex_dense <- matrix(c(1 + 1i, 2 - 1i, -0.5i, 3), nrow = 2)
  sparse <- Matrix::rsparsematrix(5, 3, density = 0.4)
  diagonal <- Matrix::Diagonal(x = c(3, 2, 1))

  dense_adj <- adjoint(as_operator(dense))
  complex_adj <- adjoint(as_operator(complex_dense))
  sparse_adj <- adjoint(as_operator(sparse))
  diagonal_adj <- adjoint(as_operator(diagonal))

  expect_true(dense_adj$metadata$native)
  expect_true(complex_adj$metadata$native)
  expect_true(sparse_adj$metadata$native)
  expect_true(diagonal_adj$metadata$native)
  expect_equal(dense_adj$metadata$fused, "adjoint")
  expect_equal(complex_adj$metadata$fused, "adjoint")
  expect_equal(sparse_adj$metadata$fused, "adjoint")
  expect_equal(diagonal_adj$metadata$fused, "adjoint")
  expect_equal(dense_adj$metadata$source, t(dense))
  expect_equal(complex_adj$metadata$source, Conj(t(complex_dense)))
  expect_equal(complex_adj$metadata$storage, "adjoint:complex_dense_matrix")
  expect_s4_class(sparse_adj$metadata$matrix, "dgCMatrix")
  expect_equal(as.matrix(sparse_adj$metadata$matrix), as.matrix(Matrix::t(sparse)))
  expect_equal(diagonal_adj$metadata$storage, "adjoint:ddiMatrix")

  X_dense <- matrix(rnorm(9), nrow = 3)
  X_complex <- matrix(c(1 - 1i, 2i, -3, 4 + 0.25i), nrow = 2)
  X_sparse <- matrix(rnorm(10), nrow = 5)
  X_diag <- matrix(rnorm(6), nrow = 3)
  expect_equal(dense_adj$apply(X_dense), t(dense) %*% X_dense)
  expect_equal(complex_adj$apply(X_complex), Conj(t(complex_dense)) %*% X_complex)
  expect_equal(sparse_adj$apply(X_sparse), as.matrix(Matrix::t(sparse) %*% X_sparse))
  expect_equal(diagonal_adj$apply(X_diag), as.matrix(Matrix::t(diagonal) %*% X_diag))
})

test_that("dgCMatrix operator uses native CSC block apply", {
  A <- Matrix::sparseMatrix(
    i = c(1, 3, 2, 4),
    j = c(1, 1, 3, 4),
    x = c(2, -1, 3, 4),
    dims = c(4, 4)
  )
  X <- matrix(rnorm(12), nrow = 4)
  Y <- matrix(rnorm(12), nrow = 4)
  op <- as_operator(A)

  expect_equal(op$name, "sparse_csc_matrix")
  expect_true(op$metadata$native)
  expect_equal(op$metadata$storage, "dgCMatrix")
  expect_null(eigencore:::source_or_null(op))
  expect_equal(op$apply(X), as.matrix(A %*% X))
  expect_equal(op$apply_adjoint(X), as.matrix(Matrix::t(A) %*% X))
  expect_equal(op$apply(X, alpha = 2, beta = -0.25, Y = Y), 2 * as.matrix(A %*% X) - 0.25 * Y)
})

test_that("dgCMatrix norm metadata supports deterministic operator certificates", {
  A <- Matrix::sparseMatrix(i = 1:3, j = 1:3, x = c(5, 3, 1), dims = c(3, 3))
  op <- as_operator(A)
  v <- diag(3)[, 1:2]
  vals <- c(5, 3)
  cert <- eigencore:::certify_eigen_operator(op, vals, v)

  # Two-norm scale (C12): the largest column norm, 5, equals ||A||_2 here.
  expect_equal(cert$scale, eigencore:::eigen_backward_scale(5, 1, vals, v))
  expect_identical(cert$norm_bound_type, "two_norm_lower_bound+identity_exact")
  expect_equal(unname(cert$norm_values[["A"]]), 5)
  expect_equal(cert$frobenius_norm, sqrt(35))
  expect_true(cert$passed)
})

test_that("csc_matrix_as_operator Frobenius norm matches dgCMatrix and dsCMatrix half-storage", {
  # Build a symmetric sparse matrix with non-trivial off-diagonal entries.
  dense <- matrix(c(
    4, 1, 0, 2,
    1, 5, 3, 0,
    0, 3, 6, 1,
    2, 0, 1, 7
  ), nrow = 4, byrow = TRUE)
  expected <- sqrt(sum(dense^2))

  general <- methods::as(Matrix::Matrix(dense, sparse = TRUE), "generalMatrix")
  symmetric <- methods::as(Matrix::Matrix(dense, sparse = TRUE), "symmetricMatrix")
  expect_s4_class(general, "dgCMatrix")
  expect_s4_class(symmetric, "dsCMatrix")
  expect_lt(length(methods::slot(symmetric, "x")), length(methods::slot(general, "x")))

  op_general <- eigencore:::csc_matrix_as_operator(general)
  op_symmetric <- eigencore:::csc_matrix_as_operator(symmetric)

  expect_equal(op_general$metadata$frobenius_norm, expected)
  expect_equal(op_symmetric$metadata$frobenius_norm, expected)
  expect_equal(op_general$metadata$frobenius_norm, op_symmetric$metadata$frobenius_norm)
})

test_that("ddiMatrix operator uses native diagonal block apply", {
  D <- Matrix::Diagonal(x = c(4, -2, 1))
  X <- matrix(rnorm(6), nrow = 3)
  Y <- matrix(rnorm(6), nrow = 3)
  op <- as_operator(D)

  expect_equal(op$name, "diagonal_matrix")
  expect_true(op$metadata$native)
  expect_equal(op$metadata$storage, "ddiMatrix")
  expect_null(eigencore:::source_or_null(op))
  expect_equal(op$apply(X), as.matrix(D %*% X))
  expect_equal(op$apply_adjoint(X), as.matrix(Matrix::t(D) %*% X))
  expect_equal(op$apply(X, alpha = -1.5, beta = 0.25, Y = Y), -1.5 * as.matrix(D %*% X) + 0.25 * Y)
})

test_that("unit ddiMatrix operator uses native diagonal block apply", {
  D <- Matrix::Diagonal(3)
  X <- matrix(rnorm(6), nrow = 3)
  op <- as_operator(D)

  expect_equal(op$apply(X), X)
  expect_equal(op$metadata$frobenius_norm, sqrt(3))
  expect_equal(op$metadata$two_norm_upper, 1)
})

test_that("native dense CSC and diagonal operators pass adjoint checks", {
  dense <- as_operator(matrix(rnorm(20), nrow = 5))
  sparse <- as_operator(Matrix::rsparsematrix(6, 4, density = 0.4))
  diagonal <- as_operator(Matrix::Diagonal(x = c(3, 2, 1, 0.5)))

  expect_true(check_adjoint(dense, seed = 10)$passed)
  expect_true(check_adjoint(sparse, seed = 11)$passed)
  expect_true(check_adjoint(diagonal, seed = 12)$passed)
})

test_that("native built-in apply functions report zero workspace allocations", {
  dense <- matrix(rnorm(20), nrow = 5)
  sparse <- Matrix::rsparsematrix(5, 4, density = 0.4)
  diagonal <- Matrix::Diagonal(x = c(3, 2, 1, 0.5))

  dense_counters <- eigencore:::native_apply_noalloc_check("dense", dense, matrix(rnorm(8), nrow = 4))
  sparse_counters <- eigencore:::native_apply_noalloc_check("csc", sparse, matrix(rnorm(8), nrow = 4))
  diagonal_counters <- eigencore:::native_apply_noalloc_check("diagonal", diagonal, matrix(rnorm(8), nrow = 4))

  expect_equal(unname(dense_counters), c(0L, 0L))
  expect_equal(unname(sparse_counters), c(0L, 0L))
  expect_equal(unname(diagonal_counters), c(0L, 0L))
})

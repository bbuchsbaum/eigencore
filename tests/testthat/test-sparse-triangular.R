# Mix real, conjugate and singleton blocks, with links on both sides of
# the selected blocks. Permutation hides the block triangular structure.
triangular_fixture <- function(n = 159L) {
  A <- diag(seq(-0.25, 0.25, length.out = n))
  A[cbind(2:n, 1:(n - 1L))] <- 0.02
  A[11:12, 11:12] <- rbind(c(5, -2), c(2.5, 3))  # 4 +/- 2i
  A[27:28, 27:28] <- rbind(c(4, 2), c(3, 3))    # 6, 1
  A[51:52, 51:52] <- rbind(c(-3, 6), c(-1.5, -3))
  A[92, 92] <- -7
  A[51, 11] <- 0.2
  A[80, 28] <- 0.12
  A[105, 11] <- 0.4
  set.seed(2341)
  p <- sample.int(n)
  methods::as(Matrix::Matrix(A[p, p], sparse = TRUE), "dgCMatrix")
}

test_that("permuted real blocks give both eigenvector bases on the original matrix", {
  A <- triangular_fixture()
  dense <- as.matrix(A)
  saved <- A + 0
  cases <- list(
    list(largest(), c(6, 4 + 2i, 4 - 2i)),
    list(smallest(), c(-7, -3 + 3i, -3 - 3i)),
    list(largest_magnitude(), c(-7, 6, 4 + 2i, 4 - 2i, -3 + 3i, -3 - 3i)),
    list(largest_imaginary(), c(-3 + 3i, 4 + 2i)),
    list(smallest_imaginary(), c(-3 - 3i, 4 - 2i))
  )
  for (z in cases) {
    k <- length(z[[2]])
    p <- plan_solver(eigen_problem(A, target = z[[1]]), k)
    expect_identical(p$controls$two_by_two_blocks, 3L)
    fit <- eig_partial(A, k, target = z[[1]], allow_dense_fallback = "never")
    expect_identical(fit$method, p$method)
    expect_match(fit$method, "block triangular")
    expect_true(fit$certificate$passed && fit$left_certificate$passed)
    expect_identical(fit$certificate$target_completeness, "exact")
    expect_identical(fit$certificate$completeness$spectrum_size, nrow(A))
    expect_true(fit$certificate$target_passed)
    expect_equal(fit$work$certification_operator_columns, k)
    expect_equal(fit$work$certification_adjoint_columns, k)
    expect_equal(fit$work$operator_columns, 0L)
    expect_equal(rowSums(Mod(outer(z[[2]], fit$values, "-")) < 1e-11), rep(1, k))
    V <- fit$vectors
    W <- fit$left_vectors
    expect_lt(max(Mod(dense %*% V - sweep(V, 2L, fit$values, "*"))), 1e-11)
    expect_lt(max(Mod(t(dense) %*% W - sweep(W, 2L, fit$values, "*"))), 1e-11)
    expect_lt(max(Mod(t(W) %*% V - diag(k))), 1e-11)
  }
  expect_equal(as.matrix(A), as.matrix(saved))
  values_only <- eig_partial(A, 1L, vectors = FALSE)
  expect_equal(values_only$values, 6)
  expect_null(values_only$vectors)
  expect_null(values_only$left_vectors)
  expect_true(values_only$certificate$passed)
  expect_equal(values_only$work$certification_operator_columns, 1L)
})

test_that("block substitution respects budgets and declines larger cycles or tied roots", {
  A <- triangular_fixture()
  fit <- eig_partial(A, 2L, maxit = 16L, seed = 23L)
  expect_match(fit$method, "Arnoldi")
  expect_identical(fit$plan$controls$krylov_schur_max_iterations, 16L)
  expect_match(plan_solver(eigen_problem(A), 2L, method = auto(max_subspace = 23L))$method,
               "Arnoldi")
  expect_error(eig_partial(A, 2L, initial_subspace = matrix(1, nrow(A), 1L)),
               "initial_subspace")
  n <- 160L
  chain <- Matrix::sparseMatrix(
    i = c(1:n, 2:n), j = c(1:n, 1:(n - 1L)), x = c(1:n, rep(0.2, n - 1L))
  )
  simple <- eig_partial(chain, 3L)
  expect_equal(simple$values, c(160, 159, 158))
  expect_true(simple$certificate$passed && simple$left_certificate$passed)
  expect_match(simple$method, "block triangular")
  cyc <- chain
  cyc[1, 3] <- 0.3
  expect_match(plan_solver(eigen_problem(cyc), 3L)$method, "Arnoldi")
  chain[n, n] <- n - 1
  expect_match(plan_solver(eigen_problem(chain), 3L)$method, "Arnoldi")
  chain[n, n] <- n - 1 + 1e-12
  expect_match(plan_solver(eigen_problem(chain), 3L)$method, "Arnoldi")
  good <- eigencore:::sparse_triangular(eigen_problem(A), 3L, 2L)
  good[[3L]][, 1] <- 1
  p <- plan_solver(eigen_problem(A), 3L)
  expect_null(eigencore:::solve_block_triangular(p, good))
})

test_that("source and sink conjugate blocks have the correct sparse supports", {
  n <- 161L
  A <- diag(seq(-0.125, 0.125, length.out = n))
  A[cbind(2:n, 1:(n - 1L))] <- 0.25
  A[1:2, 1:2] <- rbind(c(4, 2), c(-2, 4))
  A[(n - 1L):n, (n - 1L):n] <- rbind(c(-5, -3), c(3, -5))
  # Reverse the members of one pair and move the blocks away from both
  # ends of the storage order. The short side is different for each pair.
  perm <- c(3:80, n, n - 1L, 1:2, 81:(n - 2L))
  B <- A[perm, perm]
  op <- methods::as(Matrix::Matrix(B, sparse = TRUE), "dgCMatrix")
  for (scale in 2^c(-600, 0, 600)) {
    fit <- eig_partial(scale * op, 4L, largest_magnitude(), left_vectors = "compute")
    values <- fit$values / scale
    expect_match(fit$method, "block triangular")
    expect_true(fit$certificate$passed && fit$left_certificate$passed)
    expect_equal(sort(values), sort(c(4 + 2i, 4 - 2i, -5 + 3i, -5 - 3i)))
    expect_true(all(fit$vectors[perm <= n - 2L, Re(values) < 0] == 0))
    expect_true(all(fit$left_vectors[perm > 2L, Re(values) > 0] == 0))
    V <- fit$vectors
    W <- fit$left_vectors
    expect_equal(colSums(Mod(V)^2), rep(1, 4))
    expect_lt(max(Mod(B %*% V - sweep(V, 2L, values, "*"))), 1e-11)
    expect_lt(max(Mod(t(B) %*% W - sweep(W, 2L, values, "*"))), 1e-11)
    expect_lt(max(Mod(t(W) %*% V - diag(4))), 1e-11)
  }
})

test_that("invalid CSC pointers cannot reach triangular substitution", {
  probe <- function(i, p) .Call("eigencore_csc_triangular", i, p, c(1, 2),
                               1L, 0L, 2L, PACKAGE = "eigencore")
  expect_error(probe(0:1, c(0L, 3L, 2L)), "pointers")
  expect_error(probe(0:1, c(0L, -1L, 2L)), "pointers")
  expect_error(probe(c(1L, 0L), c(0L, 2L, 2L)), "index")
  expect_error(probe(c(2L, 1L), 0:2), "index")
})

test_that("direct plans retain their route and respect the requested sides", {
  A <- triangular_fixture()
  old <- options(eigencore.arnoldi_max_restarts = NULL)
  on.exit(options(old), add = TRUE)
  for (scale in 2^c(-600, 0, 600)) {
    p <- plan_solver(eigen_problem(scale * A, target = largest_magnitude()),
                     4L, left_vectors = "none", allow_dense_fallback = "never")
    p <- unserialize(serialize(p, NULL))
    options(eigencore.arnoldi_max_restarts = 1L)
    ans <- solve(p)
    expect_identical(ans$plan, p)
    expect_identical(ans$method, "sparse block triangular substitution")
    expect_true(ans$certificate$passed)
    expect_null(ans$left_vectors)
    expect_equal(ans$work$certification_adjoint_columns, 0L)
    expect_equal(sort(Mod(ans$values / scale)), c(sqrt(20), sqrt(20), 6, 7))
    expect_match(plan_solver(p$problem, 4L)$method, "Arnoldi")
    options(eigencore.arnoldi_max_restarts = NULL)
    both <- eig_partial(scale * A, 4L, largest_magnitude(), left_vectors = "compute")
    expect_true(both$certificate$passed && both$left_certificate$passed)
    expect_lt(max(Mod(both$biorthogonality - diag(4))), 1e-11)
  }
})

test_that("complex sparse certificates measure the submitted vector on either side", {
  A <- triangular_fixture()
  D <- as.matrix(A)
  op <- as_operator(A)
  # The second value is the conjugate of the first. Its vector is not.
  vals <- c(4 + 2i, 4 - 2i)
  set.seed(1)
  v <- complex(real = rnorm(nrow(A)), imaginary = rnorm(nrow(A)))
  V <- unname(cbind(v, Conj(v)))
  for (malformed in c(FALSE, TRUE)) {
    if (malformed) V[3, 2] <- 8i
    for (left in c(FALSE, TRUE)) {
      m <- eigencore:::general_ritz_norms(op, vals, V, left)
      applied <- (if (left) t(D) else D) %*% V
      r <- applied - sweep(V, 2L, vals, "*")
      expect_equal(m$residuals, sqrt(colSums(Mod(r)^2)), tolerance = 1e-13)
      expect_equal(m$vectors, sqrt(colSums(Mod(V)^2)), tolerance = 1e-13)
      expect_equal(m$applied, sqrt(colSums(Mod(applied)^2)), tolerance = 1e-13)
    }
  }
  # Sparse support exercises the overlap path without assuming conjugation.
  U <- matrix(0i, 1024, 3)
  U[8:17, ] <- V[1:10, c(1L, 2L, 2L)]
  expect_equal(eigencore:::ritz_overlap(U, U, TRUE), Conj(t(U)) %*% U)
  expect_equal(eigencore:::ritz_overlap(U, U), t(U) %*% U)
  expect_error(.Call("eigencore_csc_ritz_norms", 1:2, 0:2, c(1, 2),
                     c(2L, 2L), vals, V[1:2, ], FALSE, PACKAGE = "eigencore"),
               "row indices")
})

test_that("sparse certificates retain isolated entries and last-row conjugacy differences", {
  n <- 521L
  j <- seq_len(n)
  down <- c(j[-1L], 1L)
  up <- c(n, j[-n])
  A <- Matrix::sparseMatrix(i = c(j, down), j = rep(j, 2L),
                            x = rep(c(2, -1), each = n))
  op <- as_operator(A)
  lambda <- c(2 + 1i, 2 - 1i)
  v <- complex(length.out = n, real = -0, imaginary = 0)
  v[c(8L, 9L, 16L, 17L)] <- c(1i, 1, -2i, 3)
  V <- unname(cbind(v, Conj(v)))
  for (delta in c(0i, 3i, -2 + 0i)) {
    V[n, 2L] <- delta
    expect_equal(eigencore:::ritz_overlap(V, V, TRUE), Conj(t(V)) %*% V)
    expect_equal(eigencore:::ritz_overlap(V, V), t(V) %*% V)
    for (left in c(FALSE, TRUE)) {
      AV <- 2 * V - V[if (left) down else up, ]
      R <- AV - sweep(V, 2L, lambda, "*")
      for (scale in c(2^-600, 1, 2^600)) {
        a <- eigencore:::general_ritz_norms(op, lambda, V * scale, left)
        expect_equal(a$vectors / scale, sqrt(colSums(Mod(V)^2)))
        expect_equal(a$applied / scale, sqrt(colSums(Mod(AV)^2)))
        expect_equal(a$residuals / scale, sqrt(colSums(Mod(R)^2)))
      }
    }
  }

  # A nonzero component can be smaller than the least normal double.
  # Multiplying by another column makes a dropped term visible.
  x <- y <- matrix(0i, n, 1L)
  x[512L] <- 2^1022
  y[512L] <- (2^-1023) * 1i
  if (Im(y[512L]) > 0) {
    expect_equal(eigencore:::ritz_overlap(x, y)[1L], .5i)
  }
})

test_that("sparse symmetry checks every column before rejecting a missing transpose", {
  symmetric <- function(i, x = rep(1, length(i))) {
    .Call("eigencore_csc_is_symmetric", i, c(0L, 1L, 1L, 3L), x, c(3L, 3L),
          0, PACKAGE = "eigencore")
  }
  # A[2,1] has no transpose partner. An empty column separates the two runs.
  expect_false(symmetric(c(1L, 0L, 1L)))
  expect_error(symmetric(c(1L, 0L, 0L)), "strictly increasing")
  expect_error(symmetric(c(1L, 2L, 1L)), "strictly increasing")
  expect_error(symmetric(c(1L, -1L, 1L)), "row indices")
  expect_false(symmetric(c(1L, 0L, 1L), c(0, 0, Inf)))
  expect_true(symmetric(c(1L, 0L, 1L), c(0, -0, 0)))
})

test_that("sparse symmetry compares implicit and stored zeros at the relative tolerance", {
  for (s in 2^c(-600, 0, 600)) {
    M <- Matrix::sparseMatrix(i = c(1, 2, 1), j = c(1, 1, 2),
                              x = s * c(1, 2^-26, 0))
    expect_true(eigencore:::is_square_symmetric(M))
    expect_true(eigencore:::is_square_symmetric(Matrix::drop0(M)))
    M[2, 1] <- s * 2^-25
    expect_false(eigencore:::is_square_symmetric(M))
    expect_false(eigencore:::is_square_symmetric(Matrix::t(Matrix::drop0(M))))
  }
})

test_that("closed right blocks can exclude a cyclic complement by its squared norm", {
  # The cycle has one large edge. Its one-norm exceeds every wanted
  # modulus, but each path of length two contains a small edge.
  n <- 541L
  A <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2, 3, 5:n, 4, 1), j = c(1, 1, 2, 2, 3, 4:n, n),
    x = c(4, 2, -2, 4, -5, 12, rep(0.05, n - 4L), 0.1)
  )
  set.seed(814)
  perm <- sample.int(n)
  M <- A[perm, perm]
  for (case in list(list(largest_magnitude(), c(-5, 4 + 2i, 4 - 2i)),
                    list(largest_real(), c(4 + 2i, 4 - 2i)),
                    list(smallest_real(), -5), list(smallest_imaginary(), 4 - 2i))) {
    k <- length(case[[2L]])
    fit <- eig_partial(M, k, case[[1L]], left_vectors = "none")
    proof <- fit$certificate$completeness
    expect_identical(proof$method, "closed_block_bound")
    expect_identical(proof$closed_block_size, 3L)
    expect_identical(fit$certificate$target_completeness, "exact")
    expect_true(fit$certificate$passed)
    expect_lt(proof$complement_bound, 1)
    expect_gte(proof$complement_bound, sqrt(12 * 0.05))
    expect_equal(sort(fit$values), sort(case[[2L]]))
    expect_true(all(fit$vectors[perm > 3L, ] == 0))
    expect_equal(fit$work$certification_operator_columns, k)
    expect_identical(fit$work$operator_columns, 0L)
    replay <- solve(unserialize(serialize(fit$plan, NULL)))
    expect_identical(replay$values, fit$values)
    expect_identical(replay$vectors, fit$vectors)
  }
  P <- eigen_problem(A, target = largest_magnitude())
  expect_match(plan_solver(P, 3L, left_vectors = "compute")$method, "Arnoldi")
  expect_match(plan_solver(P, 3L, left_vectors = "none", maxit = 7L)$method, "Arnoldi")
  # A cycle near the selection boundary defeats either bound. Changing
  # the support of a candidate block must also force reconsideration.
  A[cbind(c(5:n, 4L), 4:n)] <- sqrt(20) * (1 - 1e-12)
  expect_match(plan_solver(eigen_problem(A, target = largest_magnitude()), 3L,
                           left_vectors = "none")$method, "Arnoldi")
  B <- M
  B[which(perm == 5L), which(perm == 1L)] <- 0.125
  expect_null(eigencore:::sparse_closed_blocks(
    eigen_problem(B, target = largest_magnitude()), 3L, 1L
  ))
})

test_that("sparse residuals include every reached row and every submitted column", {
  n <- 1051L
  A <- Matrix::sparseMatrix(i = c(4L, 8L, 20L, 21L, 4L, 8L, 20L, 21L, 99L),
                             j = c(rep(4L, 4), rep(8L, 4), 99L),
                             x = c(1, 2, 3, -4, 2, 1, -3, 4, 7), dims = c(n, n))
  V <- matrix(0i, n, 4)
  V[c(4, 8), 1] <- c(1+1i, 1+1i)
  V[, 2] <- Conj(V[, 1])
  V[99, 2] <- 1e-4i
  V[1, 3] <- 2i
  lambda <- c(3+1i, 3-1i, 0, 1)
  op <- as_operator(A)
  norms <- eigencore:::general_ritz_norms(op, lambda, V)
  AV <- as.matrix(A) %*% V
  expect_equal(norms$residuals, sqrt(colSums(Mod(AV - sweep(V, 2, lambda, "*"))^2)))
  expect_equal(norms$vectors, sqrt(colSums(Mod(V)^2)))
  expect_equal(norms$applied, sqrt(colSums(Mod(AV)^2)))
  expect_equal(eigencore:::ritz_overlap(V, V, TRUE), Conj(t(V)) %*% V)
  expect_equal(eigencore:::ritz_overlap(V, V[, 2:3], FALSE), t(V) %*% V[, 2:3])
})

test_that("CSC moment screening distinguishes non-finite entries from overflow", {
  M <- Matrix::sparseMatrix(i = 1:3, j = c(1, 1, 2), x = c(1, 2, 3), dims = c(3, 3))
  for (x in c(NA_real_, NaN, -Inf, Inf)) {
    M@x[2] <- x
    expect_error(as_operator(M), "NA, NaN, or Inf")
  }
  M@x[2] <- 2^700
  expect_equal(as_operator(M)$metadata$frobenius_norm, 2^700)
})

test_that("one-shot substitution does one pass and leaves a replayable plan", {
  problem <- eigen_problem(triangular_fixture(), target = largest_magnitude())
  kernel <- eigencore:::sparse_triangular
  calls <- integer()
  testthat::local_mocked_bindings(
    sparse_triangular = function(problem, k, sides) {
      calls <<- c(calls, sides)
      kernel(problem, k, sides)
    }, .package = "eigencore"
  )
  for (left in c("none", "compute")) {
    sides <- if (left == "none") 1L else 2L
    calls <- integer()
    fit <- solve(problem, k = 4L, left_vectors = left)
    expect_identical(calls, sides)
    expect_true(fit$certificate$passed)
    expected <- plan_solver(problem, 4L, left_vectors = left)
    expect_identical(calls, c(sides, 0L))
    expect_identical(fit$plan, expected)
    saved <- unserialize(serialize(fit$plan, NULL))
    replay <- solve(saved)
    expect_identical(calls, c(sides, 0L, sides))
    expect_identical(replay$plan, saved)
    expect_identical(replay$values, fit$values)
    expect_identical(replay$vectors, fit$vectors)
    expect_identical(replay$left_vectors, fit$left_vectors)
    expect_identical(replay$work$operator_columns, fit$work$operator_columns)
    expect_identical(replay$state_transition, fit$state_transition)
  }
})

test_that("a recognised matrix still uses Arnoldi if one-shot substitution fails", {
  problem <- eigen_problem(triangular_fixture(), target = largest_magnitude())
  p <- plan_solver(problem, 4L, left_vectors = "none", allow_dense_fallback = "never")
  calls <- integer()
  testthat::local_mocked_bindings(
    sparse_triangular = function(problem, k, sides) {
      calls <<- c(calls, sides)
      list(p$controls$two_by_two_blocks, p$controls$block_values, NULL, NULL)
    }, .package = "eigencore"
  )
  set.seed(142)
  fit <- solve(problem, k = 4L, left_vectors = "none", allow_dense_fallback = "never")
  expect_identical(calls, 1L)
  expect_identical(fit$plan, p)
  expect_identical(fit$actual_method, p$fallback)
  expect_true(fit$fallback_used && fit$certificate$passed)
  expect_lt(max(abs(sort(Mod(fit$values)) - c(sqrt(20), sqrt(20), 6, 7))), 1e-8)
})

test_that("an unsuccessful substitution uses the frozen Arnoldi fallback", {
  A <- triangular_fixture()
  p <- plan_solver(eigen_problem(A, target = largest_magnitude()), 4L,
                   left_vectors = "none", allow_dense_fallback = "never")
  expect_identical(p$method, "sparse block triangular substitution")
  testthat::local_mocked_bindings(sparse_triangular = function(...) NULL,
                                   .package = "eigencore")
  set.seed(142)
  fit <- solve(p)
  expect_identical(fit$plan, p)
  expect_true(fit$fallback_used)
  expect_identical(fit$actual_method, p$fallback)
  expect_match(fit$method, "Arnoldi")
  expect_true(fit$certificate$passed)
  expect_true(fit$certificate$target_completeness %in% c("probed", "repaired"))
  expect_lt(max(abs(sort(Mod(fit$values)) - c(sqrt(20), sqrt(20), 6, 7))), 1e-8)
})

test_that("only opposite-signed return paths tighten the complement bound", {
  # The first pair is closed. The second feeds the first and has
  # column sums of at least 4.5, above the requested modulus sqrt(20).
  # Its eigenvalues are 3 +/- 1.5i, or 4.5 and 1.5 after one sign change.
  n <- 543L
  A <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2, 3, 4, 3, 4, 1), j = c(1, 1, 2, 2, 3, 3, 4, 4, 3),
    x = c(4, 2, -2, 4, 3, 1.5, -1.5, 3, 0.25), dims = c(n, n)
  )
  set.seed(52412)
  p <- sample.int(n)
  for (s in 2^c(-180, 0, 180)) {
    M <- s * A[p, p]
    ans <- eig_partial(M, 2L, largest_magnitude(), left_vectors = "none")
    proof <- ans$certificate$completeness
    expect_true(ans$certificate$passed)
    expect_identical(proof$method, "closed_block_bound")
    expect_equal(sort(ans$values / s), c(4 - 2i, 4 + 2i))
    expect_gte(proof$complement_bound / s, Mod(3 + 1.5i))
    expect_lt(proof$complement_bound / s, sqrt(20))
    expect_equal(solve(ans$plan)$values, ans$values)
  }
  A[3, 4] <- 1.5
  M <- A[p, p]
  P <- eigen_problem(M, target = largest_magnitude())
  expect_null(eigencore:::sparse_closed_blocks(P, 2L, 1L))
  ans <- eig_partial(M, 2L, largest_magnitude(), left_vectors = "none")
  expect_true(ans$certificate$passed)
  expect_equal(Mod(ans$values), c(4.5, sqrt(20)))
})

test_that("sparse symmetry distinguishes row inversions from column boundaries", {
  # Adjacent columns can repeat an index or decrease it. Gaps of empty
  # columns must count as one transition even if the pointers repeat.
  sym <- function(i, p, x, tol = 0) {
    n <- length(p) - 1L
    .Call("eigencore_csc_is_symmetric", i, p, x, c(n, n), tol, PACKAGE = "eigencore")
  }
  for (nz in c(255L, 256L, 257L, 263L, 264L)) {
    i <- c(seq_len(nz - 2L), 0L, 1L)
    p <- c(rep(0L, 4L), rep(nz - 2L, nz), nz)
    x <- rep(1, nz)
    expect_false(sym(i, p, x))
    expect_true(sym(i, p, x * 0))
    # The last column is invalid even though the first nonzero
    # column has an asymmetric entry.
    for (end in list(c(0L, 0L), c(1L, 0L))) {
      bad <- c(i[seq_len(nz - 2L)], end)
      expect_error(sym(bad, p, x), "strictly increasing")
    }
    expect_false(sym(i, p, replace(x, nz, Inf), 1))
    expect_false(sym(i, p, replace(x, 1L, NaN), 1))
  }
})

test_that("sparse symmetry uses the largest magnitude even in the short tail", {
  for (n in 256:264) {
    j <- seq_len(n)
    x <- rep(1, n)
    x[n] <- -2^27
    A <- Matrix::sparseMatrix(i = c(j, 2L), j = c(j, 1L), x = c(x, 2))
    expect_true(eigencore:::is_square_symmetric(A))
    A[2, 1] <- 2 + 2^-50
    expect_false(eigencore:::is_square_symmetric(A))
  }
})

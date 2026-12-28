test_that("polynomial rows are reused only for the exact source in one solve", {
  transpose <- eigencore:::native_arnoldi_kernel_transpose
  scope <- eigencore:::with_work_context
  current <- eigencore:::.eigencore_work_context
  previous <- current$current
  A <- Matrix::sparseMatrix(i = c(2L, 1L, 3L), j = c(1L, 3L, 3L),
                            x = c(2, 3, 4))
  B <- A
  B@x[2L] <- -1
  a <- eigencore:::native_arnoldi_kernel(as_operator(A))
  b <- eigencore:::native_arnoldi_kernel(as_operator(B))
  outer <- eigencore:::new_work_context(NULL)
  inner <- eigencore:::new_work_context(NULL)
  scope(outer, {
    expect_identical(transpose(a), Matrix::t(A))
    expect_null(outer$arnoldi_source)
    rows <- transpose(a, remember = TRUE)
    expect_identical(outer$arnoldi_source, A)
    expect_identical(outer$arnoldi_transpose, rows)
    expect_identical(transpose(b), Matrix::t(B))
    expect_identical(outer$arnoldi_source, A)
    expect_error(scope(inner, {
      expect_null(inner$arnoldi_source)
      expect_identical(transpose(b, remember = TRUE), Matrix::t(B))
      expect_identical(inner$arnoldi_source, B)
      stop("interrupted")
    }), "interrupted")
    expect_identical(current$current, outer)
    expect_identical(transpose(a), rows)
    expect_identical(transpose(list(matrix = rows, transpose = A)), A)
  })
  expect_identical(current$current, previous)
})

test_that("a late dense entry can set the scale or invalidate the whole input", {
  inspect <- eigencore:::dense_finite_symmetric
  for (n in c(7L, 257L, 512L)) {
    A <- matrix(0, n, n)
    A[2, 1] <- 2^-400
    expect_identical(inspect(A), c(TRUE, FALSE, FALSE))
    A[n, n] <- 2^-374
    expect_identical(inspect(A), c(TRUE, TRUE, FALSE))
    expect_identical(inspect(A, tol = 2^-27), c(TRUE, FALSE, FALSE))
    for (x in c(NA_real_, NaN, Inf, -Inf)) {
      A[n, n] <- x
      expect_identical(inspect(A), rep(FALSE, 3L))
    }
  }
})

test_that("the wider dense search is confined to unbounded automatic plans", {
  A <- diag(513L)
  A[1, 2] <- .1
  P <- eigen_problem(A, target = largest_real())
  planned <- plan_solver(P, k = 6L)$controls
  expect_identical(planned$max_subspace, 32L)
  expect_identical(planned$max_subspace_limit, 80L)
  expect_identical(plan_solver(P, k = 6L, maxit = 1L)$controls$max_subspace, 20L)
  fixed <- plan_solver(P, k = 6L, method = auto(max_subspace = 22L))$controls
  expect_identical(fixed$max_subspace, 22L)
  expect_null(fixed$max_subspace_limit)

  mag <- eigen_problem(A, target = largest_magnitude())
  width <- function(...) {
    plan_solver(mag, k = 6L, left_vectors = "none", ...)$controls$max_subspace
  }
  expect_identical(width(), 36L)
  expect_identical(width(certify = FALSE), 32L)
  expect_identical(width(maxit = 1L), 20L)
  expect_identical(width(method = auto(max_subspace = 22L)), 22L)
})

test_that("the real complement basis keeps the missing half of a conjugate pair", {
  I <- diag(9)
  B <- I[, 1:2]
  z <- I[, 3] + 1i * I[, 4]
  # Include a split pair, its redundant mate, two unrelated scales and
  # a direction whose projection is too small relative to its input.
  X <- cbind(z, Conj(z), I[, 5] * 2^600, I[, 6] * 2^-600,
             I[, 1] + I[, 7] * 1e-12, I[, 2], 0)
  basis <- eigencore:::nonsym_orthonormalize
  Q <- basis(X, B)
  expect_equal(ncol(Q), 4L)
  expect_equal(crossprod(Q), diag(4), tolerance = 1e-13)
  expect_equal(tcrossprod(Q), tcrossprod(I[, 3:6]), tolerance = 1e-13)
  expect_equal(tcrossprod(basis(z)), tcrossprod(I[, 3:4]), tolerance = 1e-13)
  expect_equal(dim(basis(B, B)), c(9L, 0L))
  expect_error(basis(X, B[-1, ]), "basis inputs")
})

test_that("deflation survives a full search with a separate excluded basis", {
  set.seed(10408L)
  for (d in c(2L, 33L, 97L)) {
    n <- d + 58L
    D <- qr.Q(qr(matrix(rnorm(n * d), n)))
    A <- diag(.9 + 1e-3 * seq(1, 0, length.out = n))
    A[cbind(seq_len(n - 1L), 2:n)] <- 2e-3 / n
    fit <- .Call(eigencore:::eigencore_arnoldi_ks_deflated, list("dense", A),
                 rnorm(n), 6L, 58L, 0L, 1e-10, 1L, D)
    expect_equal(fit$matvecs, n - d)
    X <- fit$V[, seq_len(fit$iterations), drop = FALSE]
    AX <- A %*% X
    C <- AX - D %*% crossprod(D, AX)
    expect_lt(max(abs(crossprod(D, X))), 1e-11)
    expect_lt(max(abs(crossprod(X) - diag(ncol(X)))), 1e-11)
    expect_lt(max(abs(C - fit$V %*% fit$H)), 1e-11)
  }
})

test_that("merging nearly dependent columns preserves the excluded directions", {
  set.seed(1689L)
  n <- 32L
  D <- qr.Q(qr(matrix(rnorm(n * 2L), n)))
  X <- qr.Q(qr(matrix(rnorm(n * 3L), n)))
  input <- cbind(X[, 1] + D[, 1], X[, 1] + 1e-9 * X[, 2] + .3 * D[, 2],
                 X[, 1] + 1e-9 * X[, 3] + .5 * D[, 1])
  Y <- eigencore:::nonsym_orthonormalize(input, D)
  expect_equal(ncol(Y), 3L)
  expect_lt(max(abs(crossprod(D, Y))), 1e-11)
  expect_lt(max(abs(crossprod(Y) - diag(3))), 1e-11)
  expect_lt(max(abs(input - tcrossprod(cbind(D, Y)) %*% input)), 1e-12)
})

test_that("refined conjugate Ritz vectors realize both residual estimates", {
  H <- rbind(c(1, -3, 1), c(3, 1, 2), c(0, 0, -2), c(.1, .2, .3))
  cycle <- list(V = diag(4), H = H, iterations = 3L)
  roots <- c(1 + 3i, 1 - 3i, -2, 1 - 3i)
  fit <- eigencore:::native_arnoldi_refined_ritz_vectors(cycle, roots)
  X <- fit$vectors
  expect_equal(X[, 1], Conj(X[, 2]), tolerance = 1e-13)
  expect_equal(colSums(Mod(X)^2), rep(1, 4), tolerance = 1e-13)
  R <- H %*% X[1:3, ] - sweep(X, 2L, roots, "*")
  expect_equal(sqrt(colSums(Mod(R)^2)), fit$refined_residual_estimates,
               tolerance = 1e-12)
  expect_equal(fit$refined_residual_estimates[2],
               fit$refined_residual_estimates[4], tolerance = 1e-13)
})

test_that("native Arnoldi counts each unsuccessful short attempt once", {
  set.seed(111)
  A <- matrix(rnorm(80^2), 80)
  for (retries in 0:2) {
    fit <- eigencore:::native_arnoldi_general(
      A, k = 3L, maxit = 6L, krylov_schur_maxit = 1L, max_restarts = retries
    )
    hist <- fit$restart$attempt_history
    expect_s3_class(hist, "data.frame")
    expect_equal(hist$attempt, seq_len(retries + 1L))
    expect_equal(hist$matvecs, 6L * 2^(0:retries))
    expect_equal(sum(hist$matvecs), fit$matvecs)
    expect_false(any(hist$certificate_passed))
  }
})

test_that("restarted complement solves preserve the projected matrix equation", {
  set.seed(8324)
  n <- 387L
  D <- qr.Q(qr(matrix(rnorm(7L * n), n)))
  # A component outside the complement must disappear from the projection.
  A <- matrix(rnorm(n^2), n) / sqrt(n) + D %*% matrix(rnorm(7L * n), 7L)
  start <- rnorm(n)
  for (m in c(17L, 56L, 96L, 97L)) {
    scale <- switch(as.character(m), "17" = 2^-550, "56" = 2^550, 1)
    cycle <- .Call(
      eigencore:::eigencore_arnoldi_ks_deflated, list("dense", A * scale), start,
      4L, m, 2L, 1e-12, 4L, D
    )
    V <- cycle$V
    AX <- A %*% V[, seq_len(cycle$iterations), drop = FALSE]
    PX <- AX - D %*% crossprod(D, AX)
    expect_gt(cycle$krylov_schur_restarts, 0L)
    expect_lt(max(abs(crossprod(D, V))), 1e-11)
    expect_equal(crossprod(V), diag(ncol(V)), tolerance = 1e-11)
    expect_lt(max(abs(PX - V %*% (cycle$H / scale))), 1e-11)
  }
})

test_that("restarted Arnoldi preserves an orthonormal basis on arcs of the unit disk", {
  # The first four conjugate pairs are deflated exactly. The remaining
  # normal blocks have norm at most one, so every Ritz value lies inside
  # the unit disk even if the search has not converged. Checking the
  # Arnoldi equation alone missed spurious roots of modulus over 10.
  n <- 688L
  D <- diag(n)[, 1:8]
  j <- 2L * seq_len(n / 2L)
  for (i in c(15L, 17L, 112L)) {
    set.seed(2386L + 73L * i + n)
    arc <- seq(.44, 2.65, length.out = 23L)[1L + (i - 1L) %% 23L]
    angle <- runif(n / 2L, .04, arc)
    r <- runif(n / 2L, .98, 1)
    r[1:4] <- 1.03
    if (i == 112L) r[-(1:4)] <- runif(n / 2L - 4L, .85, 1)
    z <- r * exp(1i * angle)
    A <- Matrix::sparseMatrix(i = c(j - 1L, j, j - 1L, j), j = c(j - 1L, j - 1L, j, j),
                              x = c(Re(z), Im(z), -Im(z), Re(z)))
    start <- rnorm(n)
    scale <- c(2^-70, 2^70, 1)[match(i, c(15L, 17L, 112L))]
    At <- Matrix::t(A * scale)
    op <- list("csc", At@i, At@p, At@x, At@Dim, TRUE, i == 17L)
    if (i == 15L) op[[8L]] <- c(scale, 4096)
    cycle <- .Call(eigencore:::eigencore_arnoldi_ks_deflated, op, start, 6L,
                   if (i == 112L) 72L else 36L, 2L,
                   if (i == 17L) 1e-4 else 1e-10, 16L, D)
    V <- cycle$V
    AX <- as.matrix(A %*% V[, seq_len(cycle$iterations), drop = FALSE])
    AX[1:8, ] <- 0
    expect_gt(cycle$krylov_schur_restarts, 0L)
    expect_lt(max(abs(crossprod(D, V))), 1e-11)
    expect_lt(max(abs(crossprod(V) - diag(ncol(V)))), 1e-11)
    expect_lt(max(abs(AX - V %*% (cycle$H / scale))), 1e-11)
    expect_lte(max(Mod(cycle$schur_values / scale)), 1 + 1e-11)
    # The single-cycle entry point uses the same scalar projection.
    U <- .Call(eigencore:::eigencore_arnoldi_csc_cycle,
               A@i, A@p, A@x, A@Dim, start, 160L)$V[, 1:160]
    expect_lt(max(abs(crossprod(U) - diag(ncol(U)))), 1e-11)
  }
})

test_that("a defective retained basis cannot confirm or reject an eigenvalue set", {
  D <- diag(12)[, 1:2]
  x <- list(V = cbind(diag(12)[, 3:6], 0), iterations = 4L)
  expect_equal(eigencore:::nonsym_probe_basis(x, D), diag(12)[, 3:6])
  x$V[, 3L] <- x$V[, 1L]
  expect_null(eigencore:::nonsym_probe_basis(x, D))
  x$V[, 3L] <- D[, 1L]
  expect_null(eigencore:::nonsym_probe_basis(x, D))
  # Simulate failure on an otherwise complete search. Neither the zero
  # residuals nor exhaustion can override it. All products still count.
  testthat::local_mocked_bindings(nonsym_probe_basis = function(...) NULL,
                                  .package = "eigencore")
  A <- diag(as.double(12:1))
  for (idx in list(1:2, 2:3)) {
    result <- eigencore:::nonsym_completeness_check(
      eigencore:::as_operator(A), diag(A)[idx], diag(12)[, idx], largest_magnitude(),
      tol = 1e-8, certify_fn = function(...) stop("unexpected repair")
    )
    expect_identical(result$status, "inconclusive")
    expect_match(result$record$reason, "lost orthogonality")
    expect_false(result$record$exhausted)
    expect_false(result$record$probe_converged)
    expect_equal(result$record$operator_columns, 12L)
  }
})

test_that("adaptive dense exterior searches retain the Arnoldi relation through growth", {
  set.seed(52019)
  n <- 517L
  A <- diag(n)[c(2:n, 1L), ]
  start <- rnorm(n)
  run <- function(A, limit, code = 2L) {
    .Call(eigencore:::eigencore_arnoldi_ks_dense, A, start, 6L, 36L, code,
          NULL, 1e-10, c(14L, limit))
  }
  for (code in 0:2) for (scale in c(2^-550, 2^550)) {
    z <- run(A * scale, 80L, code)
    # A cyclic permutation has no preferred modulus and stalls the first width.
    if (code == 2L) expect_gt(z$subspace_growths, 0L)
    expect_lte(z$panel_columns + z$discarded_columns, z$matvecs)
    expect_lt(max(abs(crossprod(z$V) - diag(ncol(z$V)))), 1e-11)
    AX <- A %*% z$V[, seq_len(z$iterations), drop = FALSE]
    expect_lt(max(abs(AX - z$V %*% (z$H / scale))), 1e-11)
  }
  for (code in 0:2) {
    fixed <- run(A, 36L, code)
    expect_null(fixed$panel_columns)
    expect_null(fixed$discarded_columns)
  }
  shifted <- run(A + 10 * diag(n), 80L)
  expect_identical(shifted$panel_columns, 0L)
  if (z$panel_columns > 0L) expect_gt(shifted$discarded_columns, 0L)
})

test_that("a power start leaves the Arnoldi relation on the original compression", {
  set.seed(22031L)
  n <- 521L
  A <- Matrix::rsparsematrix(n, n, 6 / n) / sqrt(6)
  At <- Matrix::t(A)
  D <- qr.Q(qr(matrix(rnorm(n * 4L), n)))
  start <- rnorm(n)
  project <- function(x) x - D %*% crossprod(D, x)
  probe <- function(spec = NULL, code = 2L, m = 36L, kind = "csc") {
    kernel <- if (kind == "csc") {
      list("csc", At@i, At@p, At@x, At@Dim, TRUE, FALSE)
    } else list(kind, as.matrix(A), FALSE)
    if (!is.null(spec)) kernel[[length(kernel) + 1L]] <- spec
    .Call(eigencore:::eigencore_arnoldi_ks_deflated,
          kernel, start, 6L, m, code, 1e-8, 1L, D)
  }
  cycle <- probe(c(1, 8))
  expect_true(cycle$start_used)
  expect_identical(cycle$start_columns, 8L)
  z <- project(start)
  z <- z / sqrt(sum(z^2))
  for (i in 1:8) z <- project(as.matrix(A %*% z))
  expect_equal(cycle$start_growth, sqrt(sum(z^2)), tolerance = 1e-11)
  V <- cycle$V
  X <- V[, seq_len(cycle$iterations), drop = FALSE]
  expect_lt(max(abs(crossprod(D, V))), 1e-11)
  expect_lt(max(abs(project(as.matrix(A %*% X)) - V %*% cycle$H)), 1e-10)

  # Reject an unsafe scale without changing the original basis. Both
  # accepted and rejected powers must be included in the product count.
  plain <- probe()
  expect_equal(cycle$matvecs, plain$matvecs + cycle$start_columns)
  for (edge in c(1e-8, 1e8)) {
    retry <- probe(c(edge, 144))
    expect_false(retry$start_used)
    expect_identical(retry$start_columns, 4L)
    expect_equal(retry$matvecs, plain$matvecs + retry$start_columns)
    expect_equal(retry$V, plain$V, tolerance = 1e-12)
  }
  for (bad in list(1, c(0, 8), c(NA, 8), c(1, 7), c(1, 4100), c(1, Inf))) {
    expect_error(probe(bad), "power start")
  }
  expect_error(probe(c(1, 8), code = 0L), "power start")
  expect_error(probe(c(1, 8), m = 4L), "power start")

  dense <- probe(c(1, 8), kind = "dense")
  expect_equal(dense$start_growth, sqrt(sum(z^2)), tolerance = 1e-11)
  expect_equal(dense$matvecs, plain$matvecs + 8L)
  X <- dense$V[, seq_len(dense$iterations), drop = FALSE]
  expect_lt(max(abs(project(as.matrix(A %*% X)) - dense$V %*% dense$H)), 1e-10)
  for (kind in c("dense", "dense_screen")) {
    expect_error(probe(c(0, 8), kind = kind), "power start")
    expect_error(probe(c(1, 8), code = 1L, kind = kind), "power start")
    expect_error(probe(c(1, 8), m = 4L, kind = kind), "power start")
    expect_error(probe(c(1, 8), m = n - ncol(D), kind = kind), "power start")
    expect_error(probe(c(1, 8, 16), kind = kind), "power start")
  }
})

test_that("grouped complement columns and rejected work preserve ordinary Arnoldi", {
  set.seed(13124L)
  n <- 599L
  A <- Matrix::rsparsematrix(n, n, 6 / n) / sqrt(6)
  D <- qr.Q(qr(matrix(rnorm(n * 4L), n)))
  start <- rnorm(n)
  probe <- function(B, grouped, tol = 1e-4, code = 2L) {
    At <- Matrix::t(B)
    kernel <- list("csc", At@i, At@p, At@x, At@Dim, TRUE, grouped)
    .Call(eigencore:::eigencore_arnoldi_ks_deflated,
          kernel, start, 6L, 36L, code, tol, 4L, D)
  }
  for (code in 0:2) for (scale in c(2^-550, 1, 2^550)) {
    cycle <- probe(A * scale, TRUE, code = code)
    V <- cycle$V
    X <- V[, seq_len(cycle$iterations), drop = FALSE]
    AX <- as.matrix(A %*% X)
    PX <- AX - D %*% crossprod(D, AX)
    expect_gt(cycle$krylov_schur_restarts, 0L)
    expect_lt(max(abs(crossprod(D, V))), 1e-11)
    expect_lt(max(abs(crossprod(X) - diag(ncol(X)))), 1e-11)
    expect_lt(max(abs(PX - V %*% (cycle$H / scale))), 1e-11)
    expect_lte(cycle$panel_columns + cycle$discarded_columns, cycle$matvecs)
  }
  # The first two powers of the shifted matrix are almost parallel.
  # A rejected group must be charged and retried from the same vector.
  B <- A + 10 * Matrix::Diagonal(n)
  ordinary <- probe(B, FALSE)
  retry <- probe(B, TRUE)
  expect_identical(retry$panel_columns, 0L)
  expect_equal(retry$matvecs, ordinary$matvecs + retry$discarded_columns)
  expect_equal(retry$schur_values, ordinary$schur_values, tolerance = 1e-10)
  if (cycle$panel_columns > 0L) expect_gt(retry$discarded_columns, 0L)
  for (code in 0:2) {
    tight <- probe(A, TRUE, 1e-10, code)
    expect_identical(tight$panel_columns, 0L)
    expect_identical(tight$discarded_columns, 0L)
  }
})

test_that("Arnoldi products cover short strips, zero tails and unpadded fallbacks", {
  skip_on_cran()
  set.seed(10311)
  # Cross the 64-float and 256-row boundaries, then exceed the
  # aligned-copy limit in each precision. Orders 1448 and 1449
  # straddle the 16 MiB cap for an unpadded double copy.
  for (n in c(512:527, 575:577, 767:769, 1249L, 1448:1449, 1729L)) {
    # A nonsymmetric rank-one update with extra weight on the final row.
    # Evaluate its action independently of the packed matrix.
    d <- seq(-1, 1, length.out = n)
    u <- rnorm(n) / sqrt(n)
    u[n] <- 1
    w <- sin(seq_len(n)) / sqrt(n)
    A <- tcrossprod(u, w)
    diag(A) <- diag(A) + d
    D <- qr.Q(qr(matrix(rnorm(2L * n), n)))
    start <- rnorm(n)
    scale <- 2^c(-170, 0, 175)[1L + n %% 3L]
    for (kernel in c("dense", "dense_screen")) {
      # A full-precision cycle changes layout after column 40. The
      # optional rounded screen starts in its packed layout.
      cycle <- .Call(eigencore:::eigencore_arnoldi_ks_deflated,
                     list(kernel, scale * A), start, 4L, 47L, 2L, 1e-8, 1L, D)
      if (kernel == "dense_screen" && is.null(cycle)) next
      if (kernel == "dense") {
        if (n == 767L) {
          # The dot product covers 768 doubles, the stride skips 32 more.
          expect_true(cycle$native_workspace_bytes %in% (8 * c(n * n, 800 * n + 768 + 31)))
        }
        if (n %in% c(1249L, 1448L)) expect_equal(cycle$native_workspace_bytes, 8 * n * n)
        if (n >= 1449L) expect_equal(cycle$native_workspace_bytes, 0)
      }
      V <- cycle$V
      X <- V[, seq_len(cycle$iterations), drop = FALSE]
      AX <- d * X + u %*% crossprod(w, X)
      projected <- AX - D %*% crossprod(D, AX)
      error <- projected - V %*% (cycle$H / scale)
      expect_lt(max(abs(crossprod(D, V))), 1e-11)
      expect_lt(sqrt(sum(error^2) / sum(projected^2)),
                if (kernel == "dense") 1e-11 else 1e-5)
    }
  }
})

test_that("long Arnoldi cycles preserve the factorization in both orientations", {
  old <- options(eigencore.threads = 1L)
  on.exit(options(old))
  # Cover empty rows, all short row lengths, odd tails and a few long rows.
  # The dense version runs long enough to switch storage during the cycle.
  set.seed(1123)
  n <- 539L
  counts <- c(39L, 25L, 21L, (seq_len(n - 3L) - 1L) %% 21L)
  A <- Matrix::sparseMatrix(
    i = rep(seq_len(n), counts),
    j = unlist(lapply(counts, function(d) sample.int(n, d))),
    x = rnorm(sum(counts)), dims = c(n, n)
  )
  v <- rnorm(n)
  for (M in list(A, as.matrix(A))) {
    op <- eigencore:::as_operator(M)
    for (transpose in c(FALSE, TRUE)) {
      cycle <- eigencore:::native_krylov_schur(
        if (transpose) adjoint(op) else op, v, k = 5L, m = 49L,
        target = largest_magnitude(), tol = 1e-10, maxit = 2L
      )
      V <- cycle$V
      X <- V[, seq_len(cycle$iterations), drop = FALSE]
      AX <- if (transpose) Matrix::t(M) %*% X else M %*% X
      expect_gte(cycle$matvecs, 49L)
      expect_identical(cycle$max_subspace, 49L)
      if (!is.matrix(M) && !transpose) {
        expect_gt(cycle$native_workspace_bytes, 4 * n)
        expect_lte(cycle$native_workspace_bytes, 4 * n + 12 * length(M@x))
      }
      if (is.matrix(M) && !transpose) {
        # The aligned copy includes a padded input and up to 31 doubles of slack.
        expect_true(cycle$native_workspace_bytes %in% (8 * c(n * n, 544 * (n + 1) + 31)))
      }
      expect_equal(crossprod(V), diag(ncol(V)), tolerance = 1e-11)
      expect_lt(max(abs(as.matrix(AX) - V %*% cycle$H)), 1e-11)
    }
  }
})

test_that("sparse projections preserve the relation when the panel widens", {
  set.seed(8542)
  # Cross both the column and byte limits part way through a cycle.
  for (n in c(384L, 2051L, 4096L)) {
    A <- Matrix::rsparsematrix(n, n, 5 / n) / sqrt(5)
    z <- eigencore:::native_krylov_schur(
      as_operator(A), rnorm(n), k = 6L, m = 47L, target = largest_magnitude(),
      tol = 1e-10, maxit = 2L
    )
    X <- z$V[, seq_len(ncol(z$H)), drop = FALSE]
    expect_lt(max(abs(crossprod(z$V) - diag(ncol(z$V)))), 1e-11)
    expect_lt(max(abs(as.matrix(A %*% X) - z$V %*% z$H)), 1e-11)
  }
})

test_that("Arnoldi rejects nonfinite products in the middle or at the tail", {
  n <- 513L
  for (pos in c(258L, n)) {
    for (bad in c(NA_real_, NaN, Inf, -Inf)) {
      d <- rep(1, n)
      d[pos] <- bad
      expect_error(.Call(
        eigencore:::eigencore_arnoldi_ks_csc, seq_len(n) - 1L, 0:n, d, c(n, n),
        TRUE, rep(.5, n), 4L, 36L, 2L, NULL, 1e-8, 1L
      ), "non-finite")
    }
  }
})

test_that("a stalled sparse complement expands only with another cycle left", {
  # The cyclic shift has no gap in modulus, even after removing its
  # constant eigenvector. Its compression exercises the entire budget.
  set.seed(50423)
  n <- 521L
  A <- Matrix::sparseMatrix(i = c(2:n, 1L), j = 1:n, x = 1)
  At <- Matrix::t(A)
  D <- matrix(1 / sqrt(n), n)
  start <- rnorm(n)
  kernel <- list("csc", At@i, At@p, At@x, At@Dim, TRUE, FALSE, c(1, 144))
  probe <- function(budget) {
    .Call(eigencore:::eigencore_arnoldi_ks_deflated,
          kernel, start, 6L, 72L, 2L, 1e-10, budget, D)
  }
  last <- probe(c(12L, 96L))
  fixed <- probe(13L)
  grown <- probe(c(13L, 96L))
  expect_identical(last$max_subspace, 72L)
  expect_identical(fixed$max_subspace, 72L)
  expect_identical(grown$max_subspace, 96L)
  expect_identical(grown$subspace_growths, 1L)
  expect_identical(grown$start_columns, 144L)
  expect_equal(grown$matvecs - fixed$matvecs, 96L - 72L)
  V <- grown$V
  AV <- as.matrix(A %*% V[, seq_len(grown$iterations), drop = FALSE])
  AV <- AV - D %*% crossprod(D, AV)
  expect_lt(max(abs(crossprod(V) - diag(ncol(V)))), 1e-11)
  expect_lt(max(abs(crossprod(D, V))), 1e-11)
  expect_lt(max(abs(AV - V %*% grown$H)), 1e-10)
})

test_that("the final dense probe cycle can widen a stalled compression", {
  set.seed(81156)
  # All roots of the shift have unit modulus. Deflate its constant mode
  # and check the retained decomposition against the exact permutation.
  n <- 1027L
  perm <- c(n, seq_len(n - 1L))
  A <- diag(n)[perm, ]
  D <- matrix(1 / sqrt(n), n)
  start <- rnorm(n)
  for (kind in c("dense", "dense_screen")) {
    probe <- function(budget) {
      .Call(eigencore:::eigencore_arnoldi_ks_deflated,
            list(kind, A, TRUE, c(1, 256)), start, 6L, 56L, 2L, 1e-4, budget, D)
    }
    fixed <- probe(8L)
    if (kind == "dense_screen" && is.null(fixed)) next
    last <- probe(c(7L, 96L))
    wide <- probe(c(8L, 96L))
    expect_identical(last$max_subspace, 56L)
    expect_identical(fixed$max_subspace, 56L)
    expect_identical(wide$max_subspace, 96L)
    expect_identical(wide$subspace_growths, 1L)
    expect_identical(wide$start_columns, 256L)
    expect_equal(wide$matvecs - fixed$matvecs, 40L)
    V <- wide$V
    AX <- V[perm, seq_len(wide$iterations), drop = FALSE]
    expect_lt(max(abs(crossprod(V) - diag(ncol(V)))), 1e-10)
    expect_lt(max(abs(crossprod(D, V))), 1e-11)
    expect_lt(max(abs(AX - V %*% wide$H)), if (kind == "dense") 1e-10 else 1e-5)
  }
})

test_that("the last Arnoldi restart returns estimates from the retained factorization", {
  set.seed(622)
  n <- 211L
  A <- matrix(rnorm(n * n), n) / sqrt(n)
  start <- rnorm(n)
  for (budget in 11:13) {
    cycle <- eigencore:::native_krylov_schur(
      A, start, k = 4L, m = 10L, target = largest_magnitude(), tol = 1e-13,
      maxit = budget, subspace_limit = 40L
    )
    expect_false(cycle$converged)
    expect_equal(cycle$krylov_schur_restarts, budget)
    expect_identical(cycle$subspace_growths, as.integer(budget > 12L))
    expect_identical(cycle$max_subspace, if (budget > 12L) 20L else 10L)
    p <- cycle$iterations
    eig <- eigen(cycle$H[seq_len(p), , drop = FALSE], symmetric = FALSE)
    X <- cycle$V[, seq_len(p), drop = FALSE] %*% eig$vectors
    err <- A %*% X - sweep(X, 2L, eig$values, "*")
    expected <- sqrt(colSums(Mod(err)^2) / colSums(Mod(X)^2))
    expect_equal(sort(cycle$residual_estimates), sort(expected), tolerance = 1e-10)
  }
})

test_that("a long Arnoldi solve respects the dense copy budget at its boundary", {
  skip_on_cran()
  set.seed(834L)
  for (n in c(1448L, 1449L)) {
    A <- matrix(rnorm(n * n), n) / sqrt(n)
    cycle <- eigencore:::native_krylov_schur(
      A, rnorm(n), k = 4L, m = 43L, target = largest_magnitude(),
      tol = 1e-12, maxit = 1L
    )
    expect_equal(cycle$native_workspace_bytes, if (n == 1448L) 8 * n * n else 0)
    X <- cycle$V[, seq_len(cycle$iterations), drop = FALSE]
    expect_lt(max(abs(A %*% X - cycle$V %*% cycle$H)), 1e-11)
  }
})

test_that("retained Schur roots and residuals match independent Ritz extraction at scale", {
  set.seed(5492)
  n <- 64L
  A <- matrix(rnorm(n * n), n) / sqrt(n)
  start <- rnorm(n)
  for (scale in 2^c(-550, 0, 550)) {
    cycle <- eigencore:::native_krylov_schur(
      A * scale, start, k = 4L, m = 19L, target = largest_magnitude(),
      tol = 1e-10, maxit = 3L
    )
    p <- cycle$iterations
    H <- cycle$H / scale
    eig <- eigen(H[seq_len(p), , drop = FALSE], symmetric = FALSE)
    dist <- Mod(outer(cycle$schur_values / scale, eig$values, "-"))
    expect_equal(dim(dist), c(p, p))
    expect_true(any(Im(eig$values) > 0))
    expect_true(all(colSums(dist < 1e-10) == 1L))
    expect_true(all(rowSums(dist < 1e-10) == 1L))
    residuals <- Mod(drop(H[p + 1L, , drop = FALSE] %*% eig$vectors))
    idx <- apply(dist, 1L, which.min)
    expect_equal(cycle$residual_estimates / scale, residuals[idx], tolerance = 1e-10)
  }
})

test_that("the complement search respects imaginary ties and explicit widths", {
  controls <- eigencore:::nonsym_completeness_controls
  old <- options(eigencore.nonsym_probe_subspace = NULL)
  on.exit(options(old))
  expect_equal(controls(600, 4, "largest_real")$subspace, 56L)
  for (kind in c("largest_imaginary", "smallest_imaginary")) {
    expect_equal(controls(600, 4, kind)$subspace, 80L)
  }
  expect_equal(controls(120, 4, "largest_magnitude")$subspace, 80L)
  expect_equal(controls(20000, 6, "largest_magnitude")$subspace, 80L)
  options(eigencore.nonsym_probe_subspace = 71L)
  expect_equal(controls(600, 4, "largest_real")$subspace, 71L)
})

test_that("a dual basis must also pass the original adjoint residual check", {
  X <- diag(4)[, 1:2]
  X[1, 2] <- 1e-6
  for (gap in c(1e-3, 1)) {
    values <- c(2 + gap, 2)
    A <- diag(c(values, -1, -3))
    set.seed(9)
    fit <- eigencore:::arnoldi_left_eigen_contract(
      eigencore:::as_operator(A), values, X, largest_real(), tol = 1e-8
    )
    W <- fit$vectors
    residual <- t(A) %*% W - sweep(W, 2L, values, "*")
    expect_equal(fit$certificate$max_residual,
                 max(sqrt(colSums(Mod(residual)^2))), tolerance = 1e-12)
    expect_equal(fit$certification_adjoint_columns, 6L)
    if (gap < 1) {
      expect_true(fit$certificate$passed)
      expect_equal(crossprod(W, X), diag(2), tolerance = 1e-12)
    } else {
      # Here enforcing duality would introduce a residual of 1e-6.
      expect_false(fit$certificate$passed)
      expect_lt(max(Mod(residual)), 1e-12)
      expect_gt(fit$certificate$max_orthogonality_loss, 1e-7)
    }
  }
})

test_that("the loose dense screen checks all wanted roots on the original matrix", {
  # The rounded search computed an invariant basis with zero residuals.
  # Coupling just the sixth column to another row invalidates that verdict,
  # even though all six eigenvalues of the compression stay unchanged.
  Q <- diag(10)[, 1:2]
  V <- diag(10)[, 3:10]
  cycle <- list(V = V, iterations = 8L, schur_values = 8:1,
                residual_estimates = rep(0, 8))
  A <- diag(as.double(10:1))
  check <- function(A, edge = 9) {
    eigencore:::nonsym_check_screen(A, Q, cycle, "largest_real", 6L, 1e-4, edge, .002)
  }
  expect_equal(check(A)$values, 8:1)
  expect_null(check(A, 8.01))
  # Leave one direction outside the retained space.
  cycle$iterations <- 7L
  cycle$schur_values <- 8:2
  cycle$residual_estimates <- rep(0, 7)
  A[10L, 8L] <- .01
  expect_null(check(A))
  A[10L, 8L] <- 0
  A[8L, 8L] <- 3.1
  expect_null(check(A))
})

# Orthogonally mix the last three roots without changing the spectrum.
# The resulting irreducible block keeps the Arnoldi probe under test.
mix_arnoldi_tail <- function(A) {
  idx <- nrow(A) - 2:0
  Q <- diag(3L) - 2 / 3
  A[, idx] <- A[, idx] %*% Q
  A[idx, ] <- Q %*% A[idx, ]
  A
}

test_that("a rounded complement search cannot decide a close cutoff", {
  set.seed(137)
  n <- 529L
  A <- matrix(rnorm(n * n) / 100, n)
  A[lower.tri(A)] <- 0
  diag(A) <- c(4, 3.5, 3, 2.7, 2.2, 2.1, 2, 1.9, 1.8, 1.7, runif(n - 10L, -1, 1))
  p <- eigen_problem(A, target = largest_real())
  width <- function(...) {
    plan_solver(p, k = 4L, left_vectors = "none", ...)$controls$complement_screen
  }
  expect_identical(width(), 48L)
  expect_null(width(method = auto(max_subspace = 28L)))
  expect_null(width(maxit = 3L))
  expect_null(width(certify = FALSE))
  expect_null(plan_solver(p, k = 4L, left_vectors = "compute")$controls$complement_screen)
  for (close in c(FALSE, TRUE)) {
    if (close) A[5, 5] <- 2.699
    for (s in 2^c(-150, 150)) {
      state <- .Random.seed
      direct <- eig_partial(A * s, 4L, largest_real(), seed = 433L, left_vectors = "none",
                            allow_dense_fallback = "never")
      expect_identical(direct$certificate$target_completeness, "exact")
      expect_equal(direct$values / s, c(4, 3.5, 3, 2.7), tolerance = 1e-12)
      fit <- eig_partial(mix_arnoldi_tail(A) * s, 4L, largest_real(), seed = 433L,
                         left_vectors = "none", allow_dense_fallback = "never")
      expect_match(fit$method, "Arnoldi")
      expect_identical(.Random.seed, state)
      expect_true(fit$certificate$passed)
      expect_equal(fit$values / s, c(4, 3.5, 3, 2.7), tolerance = 1e-7)
      cc <- fit$certificate$completeness
      if (close) expect_gt(cc$boundary_passes, 1L)
      # SGEMV may be unavailable. The ordinary double probe still runs.
      if (!is.null(cc$mixed_screen)) {
        expect_identical(cc$mixed_screen$accepted, !close)
        expect_gte(cc$operator_columns, cc$mixed_screen$search_columns +
                     cc$mixed_screen$projection_columns + 4L)
        expect_equal(work(fit)$operator_columns, fit$matvecs)
        expect_equal(work(fit)$operator_block_calls, fit$matvecs -
                       cc$operator_columns + cc$operator_block_calls)
      }
    }
  }
  old <- options(eigencore.nonsym_probe_subspace = 64L)
  on.exit(options(old))
  A[5, 5] <- 2.2
  cc <- eig_partial(A, 4L, largest_real(), seed = 433L,
                    left_vectors = "none")$certificate$completeness
  expect_identical(cc$subspace, 64L)
  expect_null(cc$mixed_screen)
})

test_that("a nearby extra Ritz root starts the independent probe in double precision", {
  gap <- eigencore:::arnoldi_guard_gap
  expect_equal(gap(c(6, 4 + 3i, 4 - 3i, 2), 2L), .5)
  expect_equal(gap(c(6, 4 + 3i, 4 - 3i, 2), 3L), .5)
  expect_null(gap(c(6, 4 + 3i, 4 - 3i), 2L))
  expect_null(gap(c(1, 2), 2L))
  expect_equal(gap(c(2, -2, 4), 2L), 0)
  expect_null(gap(c(0, 0), 1L))

  n <- 517L
  set.seed(5272)
  roots <- c(6, -4, 3.5, -3, 2.999, -2.8, 2.6, -2.45, 2.35, 2, -1.95,
             runif(n - 11L, -.7, .7))
  A <- diag(roots)
  A[1L, 2:n] <- .025
  direct <- eig_partial(A, 4L, largest_magnitude(), seed = 225, left_vectors = "none")
  expect_identical(direct$certificate$target_completeness, "exact")
  expect_equal(direct$values, roots[1:4], tolerance = 1e-12)
  fit <- eig_partial(mix_arnoldi_tail(A), 4L, largest_magnitude(), seed = 225, left_vectors = "none")
  expect_match(fit$method, "Arnoldi")
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, roots[1:4], tolerance = 1e-8)
  report <- fit$certificate$completeness
  expect_null(report$mixed_screen)
  expect_gt(report$boundary_passes, 1L)
  expect_gte(report$operator_columns, 2L * 56L)
  expect_equal(solve(fit$plan)$values, roots[1:4], tolerance = 1e-8)
})

# A Householder similarity supplies known eigenpairs without a dense solver.
edge_fixture <- function(d) {
  u <- rnorm(length(d))
  u <- u / sqrt(sum(u^2))
  A <- 4 * sum(d * u^2) * tcrossprod(u) -
    2 * (tcrossprod(u * d, u) + tcrossprod(u, u * d))
  diag(A) <- diag(A) + d
  list(A = (A + t(A)) / 2, first = c(1, numeric(length(d) - 1)) - 2 * u[1] * u)
}

test_that("edge refinement proves both tails and certifies the final vector on A", {
  set.seed(144L)
  f <- edge_fixture(c(1, -.998, .99, -.97, runif(527, -.96, .96)))
  for (s in c(-1, 1)) {
    for (target in list(if (s > 0) largest() else smallest(), largest_magnitude())) {
      fit <- eig_partial(s * f$A, 1L, target, seed = 851L, allow_dense_fallback = "never")
      a <- fit$restart$edge_trial
      cert <- fit$certificate
      proof <- cert$completeness
      expect_true(a$accepted)
      expect_gt(a$inverse_steps, 0)
      expect_true(cert$passed)
      expect_identical(cert$target_completeness, "inertia_verified")
      expect_true(proof$reused_cholesky)
      expect_identical(proof$proof, "deflated_cholesky")
      expect_equal(proof$factorizations, if (target$kind == "largest_magnitude") 2 else 1)
      expect_lt(proof$cholesky_delta, proof$margin)
      expect_gt(proof$threshold_upper, proof$edge + proof$rho)
      expect_lt(proof$threshold_upper, -.998)
      expect_equal(fit$values, s, tolerance = 2e-12)
      expect_gt(abs(sum(f$first * fit$vectors)), 1 - 1e-9)
      r <- s * f$A %*% fit$vectors - fit$values[[1L]] * fit$vectors
      expect_lt(sqrt(sum(r^2)), 2e-8)
      expect_lt(abs(sqrt(sum(r^2)) - cert$residuals), 1e-13)
      expect_equal(fit$operator_columns, a$steps + a$residual_checks + a$probe_columns)
      expect_equal(fit$operator_columns, fit$operator_block_calls)
      expect_equal(work(fit)$operator_columns, fit$matvecs)
      expect_equal(work(fit)$certification_operator_columns, 1L)
      expect_lte(a$steps, fit$plan$controls$max_subspace)
    }
  }
})

test_that("an isolated edge finishes its short correction with a fresh residual", {
  set.seed(7031L)
  n <- 1037L
  f <- edge_fixture(seq_len(n)^-1.13)
  for (s in c(-1, 1)) {
    target <- if (s < 0) largest_magnitude() else largest()
    fit <- eig_partial(s * f$A, 1L, target, seed = 174L, allow_dense_fallback = "never")
    a <- fit$restart$edge_trial
    expect_true(a$accepted)
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$completeness$proof, "frobenius_separation")
    expect_equal(a$factorizations, 0)
    expect_equal(fit$values, s, tolerance = 1e-12)
    expect_gt(abs(sum(fit$vectors * f$first)), 1 - 1e-10)
    r <- s * f$A %*% fit$vectors - fit$values[[1L]] * fit$vectors
    expect_lt(sqrt(sum(r^2)), 2e-8)
    expect_lt(abs(sqrt(sum(r^2)) - fit$certificate$residuals), 1e-13)
    expect_equal(fit$operator_columns, a$steps + a$residual_checks + a$probe_columns)
    # With packed products the old six-step correction spent 17 columns.
    if (a$single_steps > 0) expect_lt(fit$operator_columns, 17L)
  }
})

test_that("two close roots in separate blocks are distinguished on the original matrix", {
  # The largest diagonal entries belong to the less desirable root.
  # An exact starting vector supported there would miss the answer.
  u <- c(rep(1 / 32, 1024L), numeric(16L))
  v <- c(numeric(1024L), rep(1 / 4, 16L))
  for (kind in c("LA", "SA", "LM")) {
    target <- switch(kind, LA = largest(), SA = smallest(), LM = largest_magnitude())
    scale <- switch(kind, LA = 1, SA = -2^-180, LM = 2^180)
    second <- (if (kind == "LM") -1 else 1) * (1 - 2.8e-6)
    A <- tcrossprod(u) + second * tcrossprod(v)
    fit <- eig_partial(scale * A, 1L, target, seed = 338453L,
                       allow_dense_fallback = "never")
    trial <- fit$restart$edge_trial
    proof <- fit$certificate$completeness
    expect_true(fit$certificate$passed)
    expect_equal(fit$values / scale, 1, tolerance = 1e-10)
    expect_gt(abs(sum(u * fit$vectors)), 1 - 1e-8)
    r <- A %*% fit$vectors - fit$values / scale * fit$vectors
    expect_lt(sqrt(sum(r^2)), 2e-8)
    expect_lt(abs(sqrt(sum(r^2)) - fit$certificate$residuals / abs(scale)), 1e-13)
    expect_lte(trial$steps, fit$plan$controls$max_subspace)
    expect_lte(trial$single_steps + trial$pair_steps, trial$steps)
    if (trial$accepted) {
      expect_equal(fit$operator_columns,
                   trial$steps + trial$residual_checks + trial$probe_columns)
      if (trial$pair_steps) {
        expect_true(trial$pair_steps %in% seq(3, 11, 2))
        expect_identical(proof$proof, "frobenius_separation")
        expect_length(proof$interior$values, 1L)
        expect_lte(abs(proof$interior$values - scale * second), proof$interior$rho)
        expect_gt(abs(proof$interior$values - fit$values), proof$interior$rho + proof$rho)
      }
    }
  }

  # A tied root must not be passed off as a disjoint interior witness.
  A <- tcrossprod(u) + tcrossprod(v)
  tie <- eig_partial(A, 1L, largest(), seed = 338453L, allow_dense_fallback = "never")
  expect_true(tie$certificate$passed)
  expect_false(identical(tie$certificate$completeness$proof, "frobenius_separation"))
  expect_equal(tie$values, 1, tolerance = 1e-10)
  expect_lte(tie$restart$edge_trial$steps + tie$restart$edge_trial$residual_checks,
             tie$operator_columns)
})

test_that("separate interior roots prove an extreme on mixed-sign spectra", {
  n <- 577L
  d <- (-1)^(seq_len(n) - 1L) * seq_len(n)^(-.77)
  set.seed(65972L)
  f <- edge_fixture(d)
  for (s in c(1, -1)) {
    A <- s * f$A
    for (target in list(if (s > 0) largest() else smallest(), largest_magnitude())) {
      fit <- eig_partial(A, 1L, target, seed = 66972L, allow_dense_fallback = "never")
      edge <- fit$restart$edge_trial
      cert <- fit$certificate
      proof <- cert$completeness
      inner <- proof$interior
      expect_true(edge$accepted)
      expect_true(cert$passed)
      expect_identical(cert$target_completeness, "inertia_verified")
      expect_identical(proof$proof, "frobenius_separation")
      expect_null(eigencore:::inertia_dense_separation(
        as_operator(A), target, fit$values, cert
      ))
      expect_gte(length(inner$values), 2L)
      expect_lte(length(inner$values), 4L)
      expect_equal(inner$values, edge$interior_values)
      # The spectrum is known independently. Each interval must contain
      # a different eigenvalue and miss the counted tail.
      intervals <- outer(s * d, inner$values, "-")
      hits <- sweep(abs(intervals), 2L, inner$rho, "<=")
      expect_true(all(colSums(hits) >= 1L))
      expect_true(all(rowSums(hits) <= 1L))
      expect_false(any(hits[1L, ]))
      expect_equal(edge$factorizations, 0)
      expect_equal(edge$probe_columns, 0)
      expect_gte(edge$residual_checks, 1L + length(inner$values))
      expect_equal(fit$operator_columns, edge$steps + edge$residual_checks)
      expect_equal(fit$operator_columns, fit$operator_block_calls)
      expect_equal(work(fit)$certification_operator_columns, 1L)
      expect_equal(fit$values, s, tolerance = 1e-11)
      expect_gt(abs(sum(fit$vectors * f$first)), 1 - 1e-10)
      r <- A %*% fit$vectors - fit$values[[1L]] * fit$vectors
      expect_lt(sqrt(sum(r^2)), 3e-8)
      expect_lt(abs(sqrt(sum(r^2)) - cert$residuals), 1e-13)
    }
  }
})

test_that("a broad tail can require more than four distinct interior roots", {
  n <- 1039L
  targets <- list(largest(), smallest(), largest_magnitude(), largest_magnitude())
  for (j in seq_along(targets)) {
    seed <- 349724L + 3L * j
    set.seed(seed)
    d <- (-1)^(j - 1L) * seq_len(n)^(-.62)
    f <- edge_fixture(d)
    fit <- eig_partial(f$A, 1L, targets[[j]], seed = seed + 111L, allow_dense_fallback = "never")
    trial <- fit$restart$edge_trial
    proof <- fit$certificate$completeness
    inner <- proof$interior
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "inertia_verified")
    expect_identical(proof$proof, "frobenius_separation")
    expect_equal(trial$factorizations, 0L)
    expect_equal(trial$probe_columns, 0L)
    expect_gt(length(inner$values), 4L)
    expect_lte(length(inner$values), 8L)
    expect_equal(inner$values, trial$interior_values)
    hits <- sweep(abs(outer(d, inner$values, "-")), 2L, inner$rho, "<=")
    expect_true(all(colSums(hits) > 0L))
    expect_true(all(rowSums(hits) <= 1L))
    expect_false(any(hits[1L, ]))
    expect_lt(abs(fit$values - d[1L]), 1e-10)
    expect_gt(abs(sum(fit$vectors * f$first)), 1 - 1e-9)
    residual <- f$A %*% fit$vectors - fit$vectors * fit$values[[1L]]
    expect_lt(sqrt(sum(residual^2)), 2e-8)
    expect_gte(trial$residual_checks, length(inner$values) + 1L)
    expect_equal(fit$operator_columns, trial$steps + trial$residual_checks)
    expect_equal(work(fit)$certification_operator_columns, 1L)
  }
})

test_that("interior bounds cannot count ties, overlapping intervals or the wrong tail", {
  n <- 513L
  check <- function(d, values, res = numeric(length(values)), target = largest_magnitude(),
                    accepted = TRUE) {
    op <- as_operator(diag(c(d, numeric(n - length(d)))))
    cert <- eigencore:::certify_eigen_operator(op, d[1L], diag(n)[, 1L, drop = FALSE])
    trial <- list(accepted = accepted, factored = FALSE, interior_values = values,
                  interior_residuals = res)
    eigencore:::inertia_dense_separation(op, target, d[1L], cert, trial)
  }
  for (s in 2^c(-250, 0, 250)) {
    # An opposite root helps with largest algebraic, but it disqualifies
    # this same candidate for largest magnitude.
    d <- s * c(1, -1.01, .81)
    one <- check(d, d[2L], target = largest())
    expect_identical(one$count_upper, 1L)
    expect_null(check(d, d[2L]))
    expect_null(check(d, d[2L], target = largest(), accepted = FALSE))
    expect_null(check(d, d[2L], res = NA_real_, target = largest()))
    expect_null(check(d, d[2L], res = -s, target = largest()))
    expect_null(check(s * c(1, -1), -s))
    expect_null(check(s * c(1, 1), s))
    # Duplicating the .8 root would give enough squared norm to exclude
    # the true leading eigenvalue at 1.02.
    d <- s * c(1, 1.02, .8)
    expect_null(check(d, d[3L]))
    expect_null(check(d, rep(d[3L], 2L)))
    expect_null(check(d, s * c(.81, .79), s * c(.01, .01)))
    expect_null(check(d, s * c(.79, .81), s * c(.01, .01)))
  }
})

test_that("a failed factor is not a count and a rejected trial still counts work", {
  set.seed(144L)
  f <- edge_fixture(c(rep(1, 5), runif(526, -.999, .95)))
  fit <- eig_partial(f$A, 1L, largest(), seed = 851L, allow_dense_fallback = "never")
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, 1, tolerance = 1e-10)
  expect_false(fit$restart$edge_trial$factored)
  expect_false(isTRUE(fit$certificate$completeness$reused_cholesky))

  # Tight, nearly tied negative roots compete with a positive one.
  set.seed(144L)
  d <- c(seq(-.9999, -.999, length.out = 7), runif(524, -.995, 1))
  A <- edge_fixture(d)$A
  fit <- eig_partial(A, 1L, largest_magnitude(), seed = 851L, allow_dense_fallback = "never")
  a <- fit$restart$edge_trial
  expect_true(fit$certificate$passed)
  expect_equal(fit$values, d[which.max(abs(d))], tolerance = 1e-10)
  expect_gte(fit$operator_columns, a$steps + a$residual_checks + a$probe_columns)
  if (!a$accepted) {
    expect_gt(fit$matvecs, a$steps + a$residual_checks + a$probe_columns)
    expect_false(isTRUE(fit$certificate$completeness$reused_cholesky))
  }
})

test_that("only the automatic symmetric route may start a dense edge trial", {
  set.seed(144L)
  A <- edge_fixture(c(1, -.998, .99, -.97, runif(527, -.96, .96)))$A
  run <- function(...) eig_partial(A, 1L, largest(), seed = 851L, ...)
  expect_null(run(maxit = 3L)$restart$edge_trial)
  expect_null(run(method = auto(max_subspace = 39L))$restart$edge_trial)
  expect_null(run(initial_subspace = matrix(rnorm(nrow(A)), ncol = 1L))$restart$edge_trial)
  expect_null(run(certify = FALSE)$restart$edge_trial)
  A[5, 100] <- A[5, 100] + 1e-11
  expect_null(run()$restart$edge_trial)
  A[5, 100] <- A[100, 5]
  old <- options(eigencore.completeness_cholesky_min_n = Inf,
                 eigencore.completeness_inertia_seconds = .5,
                 eigencore.completeness_inertia_ratio = 1)
  on.exit(options(old))
  fit <- run(vectors = FALSE)
  expect_true(fit$certificate$passed)
  expect_null(fit$vectors)
  expect_equal(fit$restart$edge_trial$factorizations, 0)
  expect_identical(fit$certificate$completeness$inertia_method, "dense_bunch_kaufman")
  options(eigencore.completeness_cholesky_min_n = 400L,
          eigencore.completeness_inertia_seconds = 0,
          eigencore.completeness_inertia_ratio = 0)
  limited <- run()
  expect_true(limited$certificate$passed)
  expect_equal(limited$restart$edge_trial$factorizations, 0)
  expect_identical(limited$certificate$target_completeness, "probed")
})

test_that("a probe alone cannot excuse stopping at the second of two close roots", {
  old <- options(eigencore.completeness_inertia_seconds = 0,
                 eigencore.completeness_inertia_ratio = 0)
  on.exit(options(old))
  # The previous automatic solve passed the residual test on the wrong
  # root for both cases. A Householder similarity preserves the spectrum.
  for (n in c(1031L, 1529L)) {
    both <- n == 1031L
    seed <- if (both) 241264L else 357792L
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    d <- runif(n, if (both) -.95 else -1.1, .965)
    if (both) d[1:3] <- c(1, -1 + 1.1e-7, 1 - 5.5e-8) else d[1:2] <- c(1, 1 - 5e-8)
    u <- qr.Q(qr(matrix(rnorm(n), n), tol = 0))
    z <- d * u
    M <- tcrossprod(u, 2 * z - 2 * u %*% crossprod(u, z))
    A <- diag(d) - (M + t(M))
    fit <- eig_partial(A, 1L, if (both) largest_magnitude() else largest(),
                       seed = seed + 667L, allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "probed")
    expect_equal(fit$values, 1, tolerance = 1e-10)
    expect_lt(sqrt(sum((A %*% fit$vectors - fit$vectors)^2)), 1e-9)
    expect_equal(fit$certificate$tolerance, 1e-8)
  }
})

test_that("a weak start does not hide a nearby leading root from a scalar search", {
  old <- options(eigencore.completeness_inertia_seconds = 0,
                 eigencore.completeness_inertia_ratio = 0)
  on.exit(options(old))
  n <- 544L
  u <- rep(c(-1, 1), n / 2) / sqrt(n)
  reflect <- function(x) x - 2 * u * sum(u * x)
  for (s in c(1, -1)) {
    seed <- if (s > 0) 34196L else 47997L
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
             sample.kind = "Rejection")
    # In the known eigenbasis the second root has over 20,000 times
    # the starting weight of the requested root. Its residual alone
    # and the short independent probe both used to pass.
    weights <- abs(reflect(rnorm(n)))
    i <- which.min(weights)
    j <- which.max(weights)
    expect_gt(weights[j], 20000 * weights[i])
    set.seed(if (s > 0) 15212L else 15249L)
    d <- round(runif(n, -.9, .9) * 2^28) / 2^28
    gap <- if (s > 0) 2^-25 else 2^-21
    d[c(i, j)] <- s * c(1, 1 - gap)
    du <- d * u
    H <- tcrossprod(u, 2 * du - 2 * sum(u * du) * u)
    A <- diag(d) - (H + t(H))
    for (target in list(largest_magnitude(), if (s > 0) largest() else smallest())) {
      fit <- eig_partial(A, 1L, target, seed = seed, allow_dense_fallback = "never")
      expect_true(fit$certificate$passed)
      expect_identical(fit$certificate$target_completeness, "probed")
      expect_equal(fit$values, s, tolerance = 1e-11)
      expect_gt(abs(reflect(drop(fit$vectors))[i]), 1 - 1e-7)
      expect_equal(fit$restart$edge_trial$probe_tolerance, 1e-8 / 2^20, tolerance = 0)
      expect_equal(fit$certificate$tolerance, 1e-8)
    }
  }
})

test_that("a visible third root cannot hide the opposite end during correction", {
  skip_on_cran()
  old <- options(eigencore.completeness_inertia_seconds = 0,
                 eigencore.completeness_inertia_ratio = 0)
  on.exit(options(old))
  n <- 2048L
  u <- rep(c(-1, 1), n / 2) / sqrt(n)
  reflect <- function(x) x - 2 * u * sum(u * x)
  seed <- 43527L
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  ord <- order(abs(reflect(rnorm(n))))
  set.seed(15237L)
  d <- round(runif(n, -.98, .98) * 2^28) / 2^28
  # An accurate eigenvector at 1 - 2^-21 can win the projected search.
  # The additional direction at -.98 is much easier to see than -1.
  d[ord[c(1, n, n - 1L, n - 2L)]] <- c(-1, 1 - 2^-21, -.98, .945)
  for (weak in c(TRUE, FALSE)) {
    if (!weak) d[ord[c(1, n)]] <- c(-.9, -1.05)
    du <- d * u
    H <- tcrossprod(u, 2 * du - 2 * sum(u * du) * u)
    A <- diag(d) - (H + t(H))
    fit <- eig_partial(A, 1L, largest_magnitude(), seed = seed,
                       allow_dense_fallback = "never")
    e <- fit$restart$edge_trial
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "probed")
    expect_equal(fit$values, min(d), tolerance = 1e-11)
    expect_gt(abs(reflect(drop(fit$vectors))[which.min(d)]), 1 - 1e-7)
    expect_lt(sqrt(sum((A %*% fit$vectors - min(d) * fit$vectors)^2)), 1e-9)
    expect_equal(e$factorizations, 0L)
    expect_lte(e$screen_steps, 192L)
    expect_gte(e$probe_columns, e$screen_steps)
    expect_gte(e$single_steps, e$cg_steps)
    expect_gte(fit$operator_columns, e$steps + e$probe_columns + e$residual_checks)
    if (weak && e$single_steps > 0L) {
      # The additional search must reject before the ordinary eight
      # products. An accurate retry alone would not test this veto.
      expect_gt(e$screen_steps, 0L)
      expect_false(e$accepted)
      expect_equal(e$probe_columns, e$screen_steps)
    }
    if (!weak && e$single_steps > 0L) {
      expect_true(e$accepted)
      expect_gt(e$cg_steps, 0L)
      expect_gt(e$screen_steps, 0L)
      expect_equal(e$probe_columns, e$screen_steps + 8L)
      check <- fit$certificate$completeness$operator_columns
      expect_gt(check, 0L)
      expect_equal(fit$operator_columns, e$steps + e$probe_columns + e$residual_checks + check)
    }
  }
})

test_that("magnitude searches without a factor check concentration in double", {
  old <- options(eigencore.completeness_inertia_seconds = 0,
                 eigencore.completeness_inertia_ratio = 0)
  on.exit(options(old), add = TRUE)
  n <- 1031L
  # The first two examples have a separated root at -1. The last has
  # four equal roots. Give all three a column of norm 0.125 times ||A||_F.
  spectra <- list(c(1, -.9999998), (1:31)^(-.75), c(rep(1, 4), seq(.997, .93, length.out = 7)))
  seeds <- c(1010760L, 1010892L, 1011123L)
  for (i in seq_along(spectra)) {
    set.seed(seeds[i])
    d <- -spectra[[i]]
    Q <- rbind(numeric(length(d)), qr.Q(qr(matrix(rnorm((n - 1L) * length(d)), n - 1L))))
    Q[1, 1] <- .125 * sqrt(sum(d^2))
    Q[-1, 1] <- sqrt(1 - Q[1, 1]^2) * Q[-1, 1]
    A <- tcrossprod(sweep(Q, 2L, d, "*"), Q)
    A <- (A + t(A)) / 2
    fit <- eig_partial(A, 1L, largest_magnitude(), seed = seeds[i] + 38229L,
                       allow_dense_fallback = "never")
    ed <- fit$restart$edge_trial
    expect_true(fit$certificate$passed)
    expect_equal(fit$values, -1, tolerance = 1e-10)
    expect_lt(sqrt(sum((A %*% fit$vectors + fit$vectors)^2)), 1e-8)
    expect_equal(ed$factorizations, 0)
    expect_lte(ed$single_steps + ed$pair_steps, ed$steps - 2L)
    expect_gte(fit$operator_columns, ed$steps + ed$residual_checks + ed$probe_columns)
    if (i == 3L) {
      expect_equal(ed$single_steps, 0)
      expect_false(identical(fit$certificate$completeness$proof, "frobenius_separation"))
    } else {
      expect_gt(abs(sum(Q[, 1] * fit$vectors)), 1 - 1e-8)
      expect_identical(fit$certificate$completeness$proof, "frobenius_separation")
    }
  }
})

test_that("packed edge products respect scale, panel tails and the memory budget", {
  set.seed(841)
  n <- 1061L
  f <- edge_fixture(c(1, .995, runif(n - 2, -.9, .93)))
  for (s in 2^c(-210, 0, 190)) {
    fit <- eig_partial(s * f$A, 1L, largest(), seed = 158L, allow_dense_fallback = "never")
    a <- fit$restart$edge_trial
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "inertia_verified")
    expect_equal(fit$values / s, 1, tolerance = 1e-11)
    expect_gt(abs(sum(fit$vectors * f$first)), 1 - 1e-9)
    residual <- sqrt(sum((f$A %*% fit$vectors - (fit$values / s) * fit$vectors)^2))
    expect_lt(abs(residual - fit$certificate$residuals / s), 1e-13)
    expect_lte(a$single_steps, a$steps - 2L)
    expect_lte(fit$operator_bytes_allocated, 24 * 2^20)
    expect_equal(work(fit)$operator_columns, fit$matvecs)
  }
})

test_that("four Lanczos steps include partial columns and padded dot products", {
  # Give the last coordinate substantial weight. Stop before refinement
  # so a later solve cannot hide a missing row or a stale partial product.
  for (n in c(512:515, 767:771, 1021:1031, 1087:1089, 1151:1153)) {
    j <- seq_len(n)
    u <- c(.8, sin(j[2:(n - 1L)]) / sqrt(n), -.9)
    d <- seq(-1, 1, length.out = n)
    A <- tcrossprod(u)
    diag(A) <- diag(A) + d
    v <- cos(j) / sqrt(n)
    v[n] <- .5
    # Independent Rayleigh-Ritz calculation on span(v, Av, A^2v, A^3v).
    apply_A <- function(x) d * x + u * drop(crossprod(u, x))
    w <- apply_A(v)
    z <- apply_A(w)
    Q <- qr.Q(qr(cbind(v, w, z, apply_A(z))))
    H <- crossprod(Q, d * Q) + crossprod(crossprod(u, Q))
    ref <- eigen(H, symmetric = TRUE)
    expected <- Q %*% ref$vectors[, 1L]
    center <- mean(diag(A))
    spread <- sqrt(sum(A^2) - n * center^2)
    trial <- .Call(eigencore:::eigencore_lanczos_dense_edge,
                   A, v, 4L, 1L, 1e-10, 2, c(center, spread), FALSE)
    edge <- attr(trial, "edge_trial")
    expect_equal(edge$steps, 4L)
    if (n < 768L) expect_equal(trial$operator_allocations, 0)
    if (edge$single_steps > 0L) {
      # The aligned panels reserve space for padding. The fused
      # product stores one square per block of the padded triangle.
      aligned <- 4 * floor(n * (n + 192) / 2)
      squares <- 4 * 4^2 * sum(seq_len(ceiling(n / 4)))
      expect_true(trial$operator_bytes_allocated %in% c(aligned, squares))
    }
    expect_equal(edge$single_steps, if (trial$operator_allocations > 0) 2L else 0L)
    expect_lte(trial$operator_bytes_allocated, 24 * 2^20)
    expect_equal(trial$values, ref$values[1L], tolerance = 2e-6)
    sign <- if (sum(trial$vectors * expected) < 0) -1 else 1
    expect_lt(sqrt(sum((trial$vectors - sign * expected)^2)), 2e-6)
  }
})

test_that("medium dense magnitude solves bound both tails at either sign and scale", {
  skip_on_cran()
  set.seed(715L)
  f <- edge_fixture(c(1, -.998, .99, -.97, runif(1069, -.94, .94)))
  for (s in c(-2^150, 2^-150)) {
    fit <- eig_partial(s * f$A, 1L, largest_magnitude(), seed = 851L,
                       allow_dense_fallback = "never")
    proof <- fit$certificate$completeness
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "inertia_verified")
    expect_true(proof$reused_cholesky)
    expect_equal(proof$factorizations, 2L)
    expect_lt(proof$cholesky_delta, proof$margin)
    expect_equal(fit$values / s, 1, tolerance = 2e-12)
    expect_gt(abs(sum(f$first * fit$vectors)), 1 - 1e-9)
    r <- f$A %*% fit$vectors - (fit$values / s) * fit$vectors
    expect_lt(sqrt(sum(r^2)), 2e-8)
  }
})

test_that("the dense two-column probe matches an independent operator including the tail", {
  skip_on_cran()
  n <- 2051L
  d <- c(3, seq(-1, 1, length.out = n - 1L))
  u <- c(0, sin(seq_len(n - 2L)) / sqrt(n), .25)
  A <- tcrossprod(u)
  diag(A) <- diag(A) + d
  op <- linear_operator(c(n, n), structure = hermitian(),
                        apply = function(X, alpha = 1, beta = 0, Y = NULL) {
                          out <- alpha * (d * X + u %*% crossprod(u, X))
                          if (is.null(Y)) out else out + beta * Y
                        })
  probe <- function(x) {
    eigencore:::completeness_probe(x, 3, matrix(c(1, numeric(n - 1L)), n),
                                   "largest", 1e-8, 2L, 6L)
  }
  dense <- probe(as_operator(A))
  implicit <- probe(op)
  expect_equal(dense$theta, implicit$theta, tolerance = 1e-10)
  expect_equal(dense$columns, 12L)
  expect_equal(dense$block_calls, 6L)
  expect_false(dense$intruder)
  expect_equal(abs(diag(crossprod(dense$Y, implicit$Y))), rep(1, 12L), tolerance = 1e-9)
})

test_that("the last coordinate survives every partial Cholesky tile", {
  skip_on_cran()
  set.seed(9166L)
  for (n in c(768:779, 798:801, 831:833, 512:515, 767L)) {
    f <- edge_fixture(c(1, .978, runif(n - 2L, -.92, .92)))
    # Put most of the leading vector's mass on the final diagonal entry.
    perm <- c(2:n, 1L)
    A <- f$A[perm, perm]
    fit <- eig_partial(A, 1L, largest(), seed = 503L, allow_dense_fallback = "never")
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "inertia_verified")
    expect_equal(fit$values, 1, tolerance = 1e-11)
    expect_gt(abs(sum(fit$vectors * f$first[perm])), 1 - 1e-9)
    expect_lt(sqrt(sum((A %*% fit$vectors - fit$vectors)^2)), 2e-8)
    a <- fit$restart$edge_trial
    if (a$guarded_attempts > 0L) {
      if (n < 768L && identical(Sys.info()[["sysname"]], "Linux")) {
        expect_gt(a$single_steps, 0L)
      }
      expect_equal(a$guarded_factors, 1L)
      expect_gt(a$rounded_factor_bound, 0)
      expect_lte(a$rounded_factor_bound, a$diagonal_guard)
      expect_true(fit$certificate$completeness$reused_cholesky)
    }
  }
})

test_that("a guarded update counts both tails and includes any double retry", {
  skip_on_cran()
  # A cosine basis gives known, delocalized eigenvectors. The short last
  # panel and a close opposite tail exercise the lower-triangle boundary.
  n <- 801L
  j <- seq_len(n)
  Q <- sqrt(2 / n) * cos((pi / n) * (j - .5) %o% (j - 1L))
  Q[, 1L] <- 1 / sqrt(n)
  set.seed(10927L)
  bulk <- runif(n - 3L, -.76, .76)
  for (gap in c(.05, 1e-5)) {
    d <- c(1, -1 + gap, .8, bulk)
    A <- tcrossprod(Q, t(d * t(Q)))
    A <- (A + t(A)) / 2
    fit <- eig_partial(A, 1L, largest_magnitude(), seed = 5432L,
                       allow_dense_fallback = "never")
    a <- fit$restart$edge_trial
    proof <- fit$certificate$completeness
    expect_true(fit$certificate$passed)
    expect_equal(fit$values, 1, tolerance = 1e-11)
    expect_gt(abs(sum(fit$vectors * Q[, 1L])), 1 - 1e-9)
    expect_lt(sqrt(sum((A %*% fit$vectors - fit$vectors)^2)), 2e-8)
    expect_identical(fit$certificate$target_completeness, "inertia_verified")
    expect_true(proof$reused_cholesky)
    expect_lt(proof$cholesky_delta, proof$margin)
    expect_gt(proof$threshold_upper, -1)
    expect_lt(proof$threshold_upper, -1 + gap)
    expect_equal(proof$factorizations, a$factorizations)
    expect_equal(a$factorizations, 2L + a$guarded_attempts - a$guarded_factors)
    expect_equal(fit$operator_columns, a$steps + a$residual_checks + a$probe_columns)
    if (a$guarded_attempts > 0L) {
      # A very close opposite end goes straight to double.
      expect_equal(a$guarded_attempts, if (gap < .01) 1L else 2L)
      expect_equal(a$guarded_factors, if (gap > .01) 2L else 1L)
      expect_equal(proof$guarded_factors, a$guarded_factors)
      expect_gt(proof$diagonal_guard, 0)
      expect_equal(proof$rounded_factor_bound, a$rounded_factor_bound)
      expect_gt(proof$rounded_factor_bound, 0)
      expect_lte(proof$rounded_factor_bound, proof$diagonal_guard)
      expect_gt(proof$update_delta, 0)
      expect_gt(proof$cholesky_delta, proof$update_delta)
    }
  }
})

test_that("a concentrated row can force a full-precision Cholesky retry", {
  skip_on_cran()
  n <- 769L
  d <- .03 * sin(seq_len(n))
  d[1:6] <- c(1, .94, .91, .89, .87, .85)
  d[n] <- 0
  j <- 7:(n - 1L)
  # The sine transform is orthogonal. Moving part of the arrow into
  # this dense block keeps the trailing norm at most .955 + .03 but
  # increases the absolute row error of the last coordinate.
  k <- length(j)
  grid <- seq_len(k)
  S <- sqrt(2 / (k + 1)) * sin((pi / (k + 1)) * outer(grid, grid))
  for (weight in c(0, .1)) {
    A <- diag(d)
    A[j, n] <- A[n, j] <- (.955 - weight) / sqrt(k)
    A[j, j] <- A[j, j] + weight * S
    fit <- eig_partial(A, 1L, largest(), seed = 554L, allow_dense_fallback = "never")
    a <- fit$restart$edge_trial
    proof <- fit$certificate$completeness
    expect_true(fit$certificate$passed)
    expect_identical(fit$certificate$target_completeness, "inertia_verified")
    expect_true(proof$reused_cholesky)
    expect_equal(fit$values, 1, tolerance = 1e-11)
    expect_gt(abs(fit$vectors[1L, 1L]), 1 - 1e-9)
    expect_lt(sqrt(sum((A %*% fit$vectors - fit$vectors)^2)), 2e-8)
    expect_equal(proof$factorizations, a$factorizations)
    expect_equal(a$factorizations, 1L + a$guarded_attempts - a$guarded_factors)
    if (a$guarded_attempts > 0L) {
      expect_equal(a$guarded_attempts, 1L)
      if (weight == 0 && a$update_width == 32L) {
        expect_equal(a$guarded_factors, 1L)
        expect_equal(a$factorizations, 1L)
        expect_gt(proof$rounded_factor_bound, 0)
        expect_lte(proof$rounded_factor_bound, proof$diagonal_guard)
      } else {
        expect_equal(a$guarded_factors, 0L)
        expect_equal(a$factorizations, 2L)
        expect_null(proof$rounded_factor_bound)
      }
    }
  }
})

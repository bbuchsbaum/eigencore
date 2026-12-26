test_that("sparse columns retain their moments across occupancy and scale limits", {
  # All entries and centered sums below are exactly representable.
  columns <- list(numeric(), -4, c(7, -7), c(0, 0.25, -0.5, -0),
                  seq_len(64) / 16, seq_len(65) / 16, rep(3, 128),
                  2^-128, 2^128, 2^-129, 2^129)
  A <- Matrix::sparseMatrix(
    i = unlist(lapply(columns, seq_along)), j = rep(seq_along(columns), lengths(columns)),
    x = unlist(columns), dims = c(128L, length(columns))
  )
  out <- eigencore:::csc_column_moments(A)
  X <- as.matrix(A)
  expect_identical(out$sum, colSums(X))
  expect_identical(out$mean, colMeans(X))
  expect_identical(out$sum_squares, colSums(X^2))
  expect_identical(out$centered_sum_squares, colSums(sweep(X, 2L, colMeans(X))^2))
})

test_that("near ties and cancellation preserve sparse statistics with implicit zeros", {
  m <- 7003L
  columns <- list(c(1, 2^-53), c(1, 3 * 2^-53), c(1, -1, 2^-52),
                  c(-1, 1, -2^-52), c(1, .25, -.125, -.75), c(0, -0))
  A <- Matrix::sparseMatrix(
    i = unlist(lapply(columns, seq_along)), j = rep(seq_along(columns), lengths(columns)),
    x = unlist(columns), dims = c(m, length(columns))
  )
  out <- eigencore:::csc_column_moments(A)
  expect_identical(out$sum, c(1, 1 + 2^-51, 2^-52, -2^-52, .375, 0))
  X <- as.matrix(A)
  expect_equal(out$mean, colMeans(X), tolerance = 1e-14)
  expect_equal(out$sum_squares, colSums(X^2), tolerance = 1e-14)
  # Include every implicit zero in the independent, centered calculation.
  centered <- sweep(X, 2L, colMeans(X))
  expect_equal(out$centered_sum_squares, colSums(centered^2), tolerance = 5e-12)
})

test_that("the column square total matches R across chunk and scale limits", {
  total <- function(x) .Call("eigencore_column_square_total", x, PACKAGE = "eigencore")
  for (n in c(1L, 63L, 64L, 65L, 8191L, 65536L)) {
    for (x in list(rep(0, n), rep_len(c(1, 2^-38, 2^-38 + 2^-53, 0), n),
                   rep_len(c(2^400, 2^363, 0, 2^367), n))) {
      fast <- total(x)
      if (!is.null(fast)) expect_identical(fast, sum(x))
    }
  }
  for (x in list(numeric(), 1:2, c(1, -1), NaN, NA_real_, Inf, 2^-401,
                 2^401, c(1, 2^-39), rep(1, 65537L))) {
    expect_null(total(x))
  }
  # Also check callers on platforms without the extended summation.
  for (n in c(63L, 64L, 65L, 65536L, 65537L)) {
    X <- Matrix::sparseMatrix(i = rep(1L, n), j = seq_len(n),
                              x = rep_len(c(1, 2^-19, 2^-18, 0, -1.75), n),
                              dims = c(2L, n))
    metadata <- as_operator(X)$metadata
    expect_identical(metadata$frobenius_norm, sqrt(sum(metadata$column_sum_squares)))
  }
})

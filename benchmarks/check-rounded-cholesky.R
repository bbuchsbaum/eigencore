# R_LIBS=<installed library> Rscript --vanilla benchmarks/check-rounded-cholesky.R result.csv [packed|double]
# Use the optional argument to test dispatch when the provider is known.
# The eigenvalues are assigned before the similarity, so neither a residual
# nor another eigensolver is the reference for the selected end.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
expected <- if (length(args) == 2L) match.arg(args[2L], c("packed", "double")) else "any"
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
options(eigencore.threads = 1L, eigencore.require_completeness = TRUE)

known <- function(n, gap, opposite, full) {
  d <- c(1, 1 - gap, -1 + opposite, runif(n - 3L, -.84, .84))
  if (full) {
    j <- seq_len(n)
    Q <- sqrt(2 / n) * cos((pi / n) * (j - .5) %o% (j - 1L))
    Q[, 1L] <- 1 / sqrt(n)
    A <- tcrossprod(Q, t(d * t(Q)))
    first <- Q[, 1L]
  } else {
    # Reflect a diagonal matrix in a random subspace. This gives known
    # reference vectors also for large dimensions, without a dense QR.
    U <- qr.Q(qr(matrix(rnorm(n * 12L), n)))
    X <- d * U
    T <- tcrossprod(U, X)
    A <- 4 * tcrossprod(U %*% crossprod(U, X), U) - 2 * (T + t(T))
    diag(A) <- diag(A) + d
    first <- -2 * drop(U %*% U[1L, ])
    first[1L] <- first[1L] + 1
  }
  list(A = (A + t(A)) / 2, x = first)
}

trial <- function(n, i, sign) {
  seed <- 218471L + n * 17L + i
  set.seed(seed)
  gap <- c(.08, .004, .0015, .015, .08)[i]
  opposite <- c(.07, .00001, .03, .008, .02)[i]
  exponent <- c(0L, 15L, -15L, 0L, if (n %% 2L) 200L else -200L)[i]
  magnitude <- i %% 2L == 0L
  target <- if (magnitude) largest_magnitude() else if (sign > 0) largest() else smallest()
  full <- n <= 1537L && i %in% c(2L, 4L)
  z <- known(n, gap, opposite, full)
  scale <- sign * 2^exponent
  fit <- eig_partial(scale * z$A, 1L, target, seed = seed + 1L, tol = 1e-8,
                     allow_dense_fallback = "never")
  edge <- fit$restart$edge_trial
  check <- fit$certificate$completeness
  theta <- fit$values[[1L]] / scale
  v <- fit$vectors[, 1L]
  residual <- sqrt(sum((z$A %*% v - theta * v)^2))
  alignment <- abs(sum(z$x * v))
  bound <- edge$rounded_factor_bound
  reused <- isTRUE(check$reused_cholesky)
  rounded <- !is.null(bound)
  if (reused) {
    stopifnot(check$margin > check$cholesky_delta,
              check$factorizations == edge$factorizations,
              edge$factorizations == 1L + magnitude + edge$guarded_attempts - edge$guarded_factors,
              check$threshold_upper / abs(scale) > -1,
              check$threshold_upper / abs(scale) < -1 + min(gap, if (magnitude) opposite else Inf))
    if (rounded && edge$guarded_factors > 0L) {
      stopifnot(bound > 0, bound <= edge$diagonal_guard,
                identical(check$rounded_factor_bound, bound))
    }
  }
  stopifnot(fit$certificate$passed, abs(theta - 1) < 1e-10,
            residual < 3e-8, alignment > 1 - 1e-8)
  data.frame(n, seed, full, gap, opposite, sign, exponent, magnitude,
             method = fit$certificate$target_completeness,
             rounded, attempts = edge$guarded_attempts, retained = edge$guarded_factors,
             factors = edge$factorizations, width = edge$update_width, reused,
             allowance = edge$diagonal_guard, bound = if (rounded) bound else NA_real_,
             residual, error = abs(theta - 1), alignment)
}

for (n in c(512:514, 639:641, 767:769, 863:865, 895:897, 1023:1025, 1279:1281, 1535:1537,
            2047:2049, 2431L, 3071:3073)) {
  choices <- if (n <= 1537L) 1:5 else c(1L, 2L, 4L)
  d <- do.call(rbind, lapply(choices, function(i) {
    rbind(trial(n, i, 1), trial(n, i, -1))
  }))
  write.table(d, args[1L], append = file.exists(args[1L]), sep = ",",
              col.names = !file.exists(args[1L]), row.names = FALSE)
}
d <- read.csv(args[1L])
if (expected == "packed") {
  used <- d$retained > 0L
  stopifnot(any(used & d$magnitude), any(used & !d$magnitude),
            all(d$width[d$attempts > 0L] == 32L), all(d$n[used] <= 3072L),
            all(d$bound[used] > 0 & d$bound[used] <= d$allowance[used]))
} else if (expected == "double") {
  stopifnot(any(d$factors > 0L), all(d$attempts == 0L), all(d$retained == 0L))
}
print(with(d, table(method, reused)))
cat(nrow(d), "solves, worst residual", max(d$residual),
    "maximum scaled error", max(d$error), "minimum alignment", min(d$alignment), "\n")

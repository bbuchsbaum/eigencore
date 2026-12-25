# R_LIBS=<installed library> Rscript --vanilla benchmarks/check-sparse-magnitude.R \
#   results.csv replay screen
# Supply exact pairs, including an intentionally wrong set, to the verifier.
# Score independently of residual certification and of how Arnoldi found them.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
out <- args[1L]
study <- match.arg(args[2L], c("replay", "confirm", "validate"))
route <- match.arg(args[3L], c("screen", "ordinary"))
ns <- asNamespace("eigencore")
check <- ns$nonsym_completeness_check
powered <- "start_steps" %in% names(formals(check))
cat(find.package("eigencore"), sessionInfo()$BLAS, study, route, "power support", powered, "\n")
tol <- 1e-8

# Reproduce the first 252 omissions and the extra cases found during
# development. Keep them separate from different dimensions, ranks and seeds.
regular <- c("split", "close", "far", "near", "alias", "ring", "fp")
sectors <- c("diffuse", "sector", "buried", "uniform", "iso", "mid")
design <- function(styles, ks, sizes, cond, offset, reps) {
  x <- expand.grid(style = styles, k = ks, n = sizes, cond = cond,
                   rep = seq_len(reps), stringsAsFactors = FALSE)
  i <- seq_len(nrow(x))
  x$power <- c(-70, 0, 70)[1L + i %% 3L]
  x$seed <- offset + 113L * i
  x
}
if (study == "replay") {
  basic <- function(offset) {
    design(regular, c(4L, 8L, 12L), c(516L, 808L, 1404L), c(1, 2), offset, 2L)
  }
  angle <- function(offset, seeds) {
    x <- design(sectors, c(4L, 8L, 12L), c(520L, 924L, 1428L, 1952L), c(1, 3), offset, 6L)
    stopifnot(all(seeds %in% x$seed))
    x[x$seed %in% seeds, ]
  }
  cases <- rbind(basic(33804L), subset(basic(72023L), seed %in% c(78577L, 87278L)),
                 subset(basic(102612L), seed %in% c(102838L, 106793L, 116285L, 119449L)),
                 angle(419471L, c(429641L, 450320L, 450885L)), angle(849715L, 899887L),
                 angle(1276313L, 1323999L), angle(1612709L, 1671017L))
  stopifnot(nrow(cases) == 264L)
} else if (study == "confirm") {
  cases <- design(c(regular, sectors), c(3L, 6L, 9L, 10L), c(552L, 912L, 1240L, 1820L),
                  c(1, 2.5), 3562391L, 1L)
} else {
  cases <- design(c(regular, sectors), c(4L, 5L, 7L, 8L, 11L),
                  c(592L, 1004L, 1492L, 1964L), c(1, 3.5), 5102423L, 1L)
}
stopifnot(!anyDuplicated(cases$seed))

spectrum <- function(style, m, h) {
  if (style %in% regular) {
    r <- switch(style, split = c(1.25, 1.12, 1.005), close = c(1.005, 1.003, 1.0003),
                far = c(3.5, 1.05, 1.00005), near = c(1.7, 1.005, 1.000001),
                alias = c(1.1, 1.1, 1.002), ring = c(1.01, 1.002, 1.0001),
                fp = c(1.002, 1.001, 1.0000001))
    f <- runif(m, .05, pi - .05)
    if (style == "alias") f[1:6] <- .024 + (0:5) * (2 * pi / 13)
    if (style == "ring") f <- runif(1, .035, .155) + seq(0, pi - .31, length.out = m)
    bulk <- if (style %in% c("ring", "close")) {
      sort(runif(m - h - 2L, .75, .9995), decreasing = TRUE)
    } else {
      c(seq(.99, .97, length.out = 7), sort(runif(m - h - 9L, .2, .84), decreasing = TRUE))
    }
    return(c(seq(r[1], r[2], length.out = h)[-h], 1, r[3], .993, bulk) * exp(1i * f))
  }
  edge <- 1 + 10^runif(1, -6.5, -2.5)
  clearance <- 10^runif(1, -4, -1.5)
  span <- 10^runif(1, -1.6, -.02)
  f <- runif(m, .05, pi - .05)
  if (style == "sector") {
    f <- runif(m, .06, 1.26)
    f[h + 1L] <- mean(f)
  }
  if (style == "uniform") f <- runif(1, .035, .155) + seq(0, pi - .31, length.out = m)
  if (style %in% c("buried", "mid", "iso")) {
    count <- if (style == "iso") 6L else 20L
    delta <- if (style == "mid") .004 else .002
    f[h + 1L] <- if (style == "buried") 1.5 else 1.3
    j <- seq_len(count)
    f[h + 1L + j] <- f[h + 1L] + delta * (j - (count + 1) / 2)
  }
  bulk <- sort(runif(m - h - 1L, max(.02, 1 - span - clearance), 1 - clearance),
               decreasing = TRUE)
  if (style == "iso") {
    bulk <- c(seq(1 - clearance, 1 - clearance - .009, length.out = 12),
              sort(runif(m - h - 13L, .2, .81), decreasing = TRUE))
  }
  if (style == "mid") {
    bulk <- seq(1 - clearance, max(.05, 1 - span - clearance), length.out = m - h - 1L)
  }
  c(seq(1.02, 1.006, length.out = h - 1), 1, edge, bulk) * exp(1i * f)
}
blocks <- function(z) {
  j <- 2L * seq_along(z)
  sparseMatrix(i = c(j - 1L, j, j - 1L, j), j = c(j - 1L, j - 1L, j, j),
               x = c(Re(z), Im(z), -Im(z), Re(z)))
}

exercise <- function(d) {
  set.seed(d$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  n <- d$n
  k <- d$k
  h <- (k + 1L) %/% 2L
  z <- spectrum(d$style, n / 2L, h)
  perm <- sample.int(n)
  U <- blocks(exp(1i * runif(n / 2, .15, 1.4)))[, perm]
  D <- Diagonal(x = exp(runif(n, -log(d$cond) / 2, log(d$cond) / 2)))
  L <- D %*% U
  A <- L %*% blocks(z) %*% t(U) %*% Diagonal(x = 1 / diag(D))
  s <- 2^d$power
  op <- as_operator(A * s)
  certificate_op <- ns$arnoldi_certificate_operator(op)
  certify <- function(values, vectors) {
    ns$certify_general_eigen_operator(certificate_op, values, vectors, tol = tol)
  }
  # Use the known similarity for vectors, and rank the full original
  # spectrum independently. For odd k either sign of the last pair works.
  pair <- function(index) {
    j <- 2L * index
    V <- as.matrix(L[, j - 1L]) - 1i * as.matrix(L[, j])
    V <- sweep(V, 2, sqrt(colSums(Mod(V)^2)), "/")
    ix <- seq_len(k)
    list(values = c(z[index], Conj(z[index]))[ix] * s,
         vectors = cbind(V, Conj(V))[, ix, drop = FALSE])
  }
  wanted <- order(Mod(z), decreasing = TRUE)[seq_len(h)]
  stopifnot(max(wanted) == h + 1L, !h %in% wanted)
  correct <- pair(wanted)
  wrong <- pair(seq_len(h))
  value_error <- function(v) {
    if (length(v) != k || any(!is.finite(v))) return(Inf)
    v <- v / s
    distance <- numeric(k)
    for (i in seq_len(k)) {
      root <- correct$values[i] / s
      diff <- Mod(v - root)
      if (k %% 2L && i == h) diff <- pmin(diff, Mod(v - Conj(root)))
      j <- which.min(diff)
      distance[i] <- diff[j]
      v <- v[-j]
    }
    max(distance) / max(Mod(z))
  }
  residual <- function(v, X) {
    AX <- as.matrix(A %*% Re(X)) + 1i * as.matrix(A %*% Im(X))
    max(sqrt(colSums(Mod(AX - sweep(X, 2L, v / s, "*"))^2)) /
          (sqrt(colSums(Mod(X)^2)) * (norm(A, "I") + Mod(v / s))))
  }
  stopifnot(value_error(wrong$values) > tol, value_error(correct$values) < tol,
            residual(wrong$values, wrong$vectors) < 1e-12,
            residual(correct$values, correct$vectors) < 1e-12)
  one <- function(task) {
    supplied <- if (task == "valid") correct else wrong
    verify <- if (task == "repair") certify else function(...) list(passed = FALSE)
    params <- c(list(op = op), supplied, list(target = largest_magnitude(), tol = tol,
                                             certify_fn = verify))
    if (route == "screen") {
      params$screen_width <- 36L
      if (powered) params$start_steps <- if (n <= 1024L) 144L else 384L
    }
    state <- .Random.seed
    result <- do.call(check, params)
    stopifnot(identical(.Random.seed, state))
    r <- result$record
    starts <- r$power_starts
    charged <- sum(vapply(starts, function(a) a$columns, integer(1)))
    used <- sum(vapply(starts, function(a) if (a$used) a$columns else 0L, integer(1)))
    stopifnot(charged >= used, charged <= r$operator_columns, charged <= r$operator_block_calls)
    if (powered && route == "screen") stopifnot(charged > 0L)
    err <- value_error(result$values)
    res <- residual(result$values, result$vectors)
    passed <- result$status %in% c("probed", "repaired")
    if (result$status == "repaired") stopifnot(task == "repair", result$certificate$passed)
    data.frame(d, study, route, task, powered, status = result$status,
               passed, err, res, miss = passed && (err > tol || res > tol),
               charged, used, columns = r$operator_columns, restarts = r$restarts,
               reason = if (is.null(r$reason)) "" else r$reason)
  }
  do.call(rbind, lapply(c("omit", "repair", "valid"), one))
}

for (i in seq_len(nrow(cases))) {
  rows <- exercise(cases[i, ])
  write.table(rows, out, row.names = FALSE, sep = ",", col.names = i == 1L, append = i > 1L)
  if (i %% 32L == 0L) cat(i, "of", nrow(cases), "\n")
}
x <- read.csv(out)
print(with(x, table(task, status)))
print(subset(x, miss))
print(subset(x, task == "valid" & status == "failed"))
stopifnot(nrow(x) == 3L * nrow(cases), !any(x$miss), !any(x$passed[x$task == "omit"]),
          !any(x$status[x$task == "valid"] == "failed"),
          any(x$passed[x$task == "valid"]), any(x$passed[x$task == "repair"]))

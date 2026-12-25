# R_LIBS=<library> Rscript --vanilla benchmarks/check-power-trials.R out.csv
# Exercise the full sparse magnitude route from a fresh start. The
# independent oracle is the list of roots before a known similarity.
suppressPackageStartupMessages({library(Matrix); library(eigencore)})
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
source("benchmarks/check-sparse-sets.R", local = TRUE)
out <- args[1L]
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
run <- function(d) {
  set.seed(d$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  n <- d$n
  k <- d$k
  h <- (k + 1L) %/% 2L
  # Distinct pairs, a nearby pair outside the requested set, and
  # different arguments mapped onto the same thirteenth power.
  alias <- d$style == "alias"
  top <- if (alias) exp(1i * (.025 + 2 * pi * seq_len(h) / 13)) else
    seq(1.10, 1, length.out = h) * exp(1i * runif(h, .12, pi - .12))
  m <- n %/% 2L - h - 1L
  z <- c(top, (if (d$style == "close") .999 else .962) * exp(.47i),
         runif(m, .56, .92) * exp(1i * runif(m, .07, pi - .07)))
  B <- blocks(z)
  # Add an upper block coupling before similarity, preserving the roots.
  if (d$coupled) {
    B <- B + sparseMatrix(i = seq_len(n - 2L), j = 3:n,
                          x = runif(n - 2L, -.06, .06), dims = c(n, n))
  }
  U <- blocks(exp(1i * runif(n / 2, .12, 1.45)))[, sample.int(n)]
  scale <- if (d$coupled) exp(runif(n, -.25, .25)) else rep(1, n)
  A <- Diagonal(x = scale) %*% U %*% B %*% t(U) %*% Diagonal(x = 1 / scale)
  s <- 2^d$exponent
  fit <- eig_partial(A * s, k, largest_magnitude(), tol = 1e-8, seed = d$seed + 1L,
                     left_vectors = "none", allow_dense_fallback = "never")
  tr <- fit$restart$polynomial_trial
  v <- fit$values / s
  X <- fit$vectors
  stopifnot(!is.null(tr), tr$degree == 13L,
            tr$attempt$matvecs == tr$degree * tr$filtered_products + tr$projection_columns,
            length(v) == k, ncol(X) == k)
  # Claim distinct roots. For odd k the one unclaimed root must lie
  # on the cutoff circle. Either sign of the last pair is eligible.
  available <- c(top, Conj(top))
  err <- 0
  for (a in v) {
    i <- which.min(Mod(available - a))
    err <- max(err, Mod(available[i] - a))
    available <- available[-i]
  }
  if (length(available)) err <- max(err, abs(Mod(available) - min(Mod(top))))
  AX <- as.matrix(A %*% Re(X)) + 1i * as.matrix(A %*% Im(X))
  residual <- max(sqrt(colSums(Mod(AX - sweep(X, 2L, v, "*"))^2)) /
                    (sqrt(colSums(Mod(X)^2)) * (norm(A, "I") + Mod(v))))
  record <- fit$certificate$completeness
  data.frame(d, passed = isTRUE(fit$certificate$passed), accepted = isTRUE(tr$accepted),
             outcome = fit$certificate$target_completeness,
             reason = if (is.null(record$reason)) "" else record$reason,
             probes = record$operator_columns, err, residual,
             projected = tr$projection_columns, budget = tr$width, mv = fit$matvecs)
}
cases <- expand.grid(k = 3:12, style = c("split", "close", "alias"),
                     coupled = c(FALSE, TRUE), n = c(516L, 912L, 1352L, 2016L),
                     stringsAsFactors = FALSE)
i <- seq_len(nrow(cases))
cases$seed <- 3760001L + 857L * i
cases$exponent <- c(-72L, 0L, 72L)[1L + (i + i %/% 19L) %% 3L]
for (j in i) {
  x <- run(cases[j, ])
  write.table(x, out, append = j > 1L, col.names = j == 1L, row.names = FALSE, sep = ",")
  if (j %% 30L == 0L) cat(j, "of", nrow(cases), "\n")
}
x <- read.csv(out)
print(with(x, table(style, accepted, outcome)))
print(table(x$reason))
print(subset(x, err >= 1e-7 | residual >= 1e-8))
stopifnot(nrow(x) == nrow(cases), !anyNA(x), all(is.finite(x$err)), all(is.finite(x$residual)),
          all(x$err < 1e-7), all(x$residual < 1e-8), all(x$outcome[!x$passed] == "inconclusive"),
          all(x$passed[x$accepted]), any(x$accepted), any(!x$accepted),
          all(x$projected >= x$k), all(x$projected <= x$budget))

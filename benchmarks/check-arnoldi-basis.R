# R_LIBS=<installed library> Rscript --vanilla benchmarks/check-arnoldi-basis.R results.csv
# Check the retained space even when a search stalls. A small factorization
# defect alone cannot detect a rank-deficient Krylov basis.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
out <- args[1L]
ns <- asNamespace("eigencore")

study <- function(family, route, n, widths, cycles, shapes) {
  compact <- family == "arc"
  limits <- if (compact) seq(.44, 2.65, length.out = 23L) else
    c(.925, 1.43, 1.9, 2.27, 2.45, 2.61, 2.799, 2.9, 3.02, 3.12)
  grid <- expand.grid(angle = limits, width = widths, shape = shapes)
  d <- 8L
  for (i in seq_len(nrow(grid))) {
    seed <- if (compact) 2386L + 73L * i + n else 54386L + 67L * i + n
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    x <- grid[i, ]
    f <- runif(n / 2, .04, x$angle)
    if (x$shape == 3L) f <- f + (pi - x$angle - .05) / 2
    r <- runif(n / 2, .98, 1)
    r[1:4] <- 1.03
    if (x$shape == 2L) r[-(1:4)] <- runif(n / 2 - 4L, .85, 1)
    if (x$shape == 4L) r[] <- 1
    z <- r * exp(1i * f)
    j <- 2L * seq_along(z)
    A <- sparseMatrix(i = c(j - 1L, j, j - 1L, j), j = c(j - 1L, j - 1L, j, j),
                      x = c(Re(z), Im(z), -Im(z), Re(z)))
    D <- diag(1, n, d)
    # Removing the first four blocks leaves a normal contraction. After
    # a diagonal similarity, use its condition number times the original
    # norm as an upper bound, also valid for any orthogonal compression.
    bound <- 1
    if (family == "similarity") {
      kappa <- c(1.01, 1.5, 4, 16, 100)[1L + i %% 5L]
      scales <- rep(c(kappa, 1), length.out = n)
      A <- Diagonal(x = scales) %*% A %*% Diagonal(x = 1 / scales)
      if (i %% 2L == 0L) D <- qr.Q(qr(matrix(rnorm(n * d), n)))
      bound <- kappa * max(r)
    }
    power <- c(-70, 0, 70)[1L + i %% 3L]
    scale <- 2^power
    At <- t(A * scale)
    op <- list("csc", At@i, At@p, At@x, At@Dim, TRUE, route == "grouped")
    if (route == "power") op[[8L]] <- c(scale, 4096)
    tol <- if (route == "grouped") 1e-4 else 1e-10
    fit <- .Call(ns$eigencore_arnoldi_ks_deflated, op, rnorm(n), 6L, x$width,
                 2L, tol, cycles, D)
    V <- fit$V
    AV <- as.matrix(A %*% V[, seq_len(fit$iterations), drop = FALSE])
    projected <- AV - D %*% crossprod(D, AV)
    row <- data.frame(family, route, i, seed, n, x, power, cycles, bound,
                      converged = fit$converged, matvecs = fit$matvecs,
                      panels = if (route == "grouped") fit$panel_columns else 0L,
                      discarded = if (route == "grouped") fit$discarded_columns else 0L,
                      orthogonality = max(abs(crossprod(V) - diag(ncol(V)))),
                      overlap = max(abs(crossprod(D, V))),
                      defect = max(abs(projected - V %*% (fit$H / scale))) / bound,
                      largest = max(Mod(fit$schur_values / scale)))
    write.table(row, out, row.names = FALSE, sep = ",",
                col.names = !file.exists(out), append = file.exists(out))
  }
  cat(family, route, nrow(grid), "searches\n")
}

for (route in c("scalar", "grouped", "power")) {
  study("arc", route, 688L, c(36L, 72L, 96L), 16L, 1:2)
}
study("long", "grouped", 1616L, c(56L, 96L), 128L, c(1L, 4L))
study("long", "scalar", 2048L, c(128L, 180L), 64L, c(1L, 4L))
study("long", "power", 1592L, c(56L, 96L, 128L), 88L, c(1L, 4L))
for (route in c("scalar", "grouped")) {
  study("similarity", route, 924L, c(36L, 72L, 96L), 48L, 1:4)
}
x <- read.csv(out)
print(aggregate(cbind(orthogonality, overlap, defect, ratio = largest / bound) ~
                family + route, x, max))
stopifnot(nrow(x) == 794L, !anyNA(x), any(!x$converged),
          all(x$panels + x$discarded <= x$matvecs),
          max(x$orthogonality, x$overlap, x$defect) < 1e-10,
          all(x$largest <= (1 + 1e-10) * x$bound))

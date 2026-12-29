# R_LIBS=<installed library> Rscript --vanilla benchmarks/check-sparse-magnitude.R \
#   results.csv replay screen
# Use "dense" as the last argument for the same problems in dense storage.
# The "reflect" study also mixes all coordinates with a Householder reflection.
# Supply exact pairs, including an intentionally wrong set, to the verifier.
# Score independently of residual certification and of how Arnoldi found them.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
out <- args[1L]
study <- match.arg(args[2L], c("replay", "confirm", "validate", "reflect", "few"))
route <- match.arg(args[3L], c("screen", "ordinary", "dense"))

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
} else if (study %in% c("confirm", "few")) {
  cases <- design(c(regular, sectors), c(3L, 6L, 9L, 10L), c(552L, 912L, 1240L, 1820L),
                  c(1, 2.5), 3562391L, 1L)
  if (study == "few") {
    stopifnot(route == "dense")
    cases <- rbind(design(c(regular, sectors), 1:2, c(512L, 832L, 1240L),
                          c(1, 2), 2481977L, 1L),
                   subset(cases, k == 3L))
  }
} else if (study == "reflect") {
  stopifnot(route == "dense")
  cases <- design(c(regular, sectors), c(4L, 7L, 12L), c(674L, 1070L),
                  c(1, 2.7), 7201493L, 1L)
} else {
  cases <- design(c(regular, sectors), c(4L, 5L, 7L, 8L, 11L),
                  c(592L, 1004L, 1492L, 1964L), c(1, 3.5), 5102423L, 1L)
}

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

source("benchmarks/check-sparse-sets.R", local = TRUE)
run_set_checks(cases, spectrum, study, route, out)

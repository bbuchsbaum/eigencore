# R_LIBS=<installed library> Rscript --vanilla benchmarks/check-sparse-real.R \
#   results.csv stress screen
# Supply exact pairs, including an intentionally wrong set, to the verifier.
# Score independently of residual certification and of how Arnoldi found them.
suppressPackageStartupMessages({ library(Matrix); library(eigencore) })
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
out <- args[1L]
study <- match.arg(args[2L], c("stress", "confirm", "validate", "few"))
route <- match.arg(args[3L], c("screen", "base", "ordinary", "dense"))

# The first h - 1 conjugate pairs are wanted, the h-th is just outside
# the cutoff and the next pair must displace it. Vary how easy the extra
# pair is to see among clustered real parts or large imaginary parts.
styles <- c("far", "local", "hidden", "real", "complex", "crowded", "band",
            "both", "needle", "sector")
design <- function(k, n, cond, offset) {
  x <- expand.grid(style = styles, k = k, n = n, cond = cond, stringsAsFactors = FALSE)
  i <- seq_len(nrow(x))
  x$power <- c(-70L, 0L, 70L)[1L + i %% 3L]
  x$dir <- (-1)^(i + i %/% length(styles))
  x$seed <- offset + 113L * i
  x
}
cases <- switch(study,
  stress = design(c(4L, 8L, 11L), c(528L, 916L, 1448L), c(1, 3), 8000000L),
  confirm = design(c(3L, 6L, 10L), c(620L, 1056L, 1616L), c(1, 2), 9000000L),
  validate = design(c(5L, 7L, 12L), c(512L, 812L, 1248L, 1984L), c(1, 3.5), 10000000L),
  few = {
    stopifnot(route == "dense")
    design(1:3, c(1072L, 1832L), c(1, 2.75), 11936317L)
  }
)

spectrum <- function(style, m, h) {
  remain <- m - h - 1L
  gap <- switch(style, far = .2, local = .03, complex = .014, hidden = .02,
                crowded = .00004, sector = .00001, both = .001, .004)
  clearance <- switch(style, far = .08, local = .04, hidden = .004, real = .02,
                      sector = .0005, crowded = .00002, needle = .005, .012)
  span <- switch(style, sector = .13, crowded = .005, needle = .104, .49)
  real <- runif(remain, -.8, 1 - clearance - span)
  q <- if (style %in% c("hidden", "sector", "crowded", "needle")) remain else 20L
  real[seq_len(q)] <- seq(1 - clearance, 1 - clearance - span, length.out = q)
  imag <- switch(style, real = runif(remain, .002, .025), hidden = runif(remain, .19, .41),
                 band = runif(remain, .12, 2.0), sector = runif(remain, .87, .93),
                 crowded = runif(remain, .18, .82), both = runif(remain, .3, 1.4),
                 needle = runif(remain, .08, .2), runif(remain, .02, .67))
  miss <- switch(style, hidden = .015, sector = .04, real = .002, needle = .001,
                 complex = 3, crowded = .41, both = 1.66, runif(1, .03, .34))
  c(seq(1.43, 1.27, length.out = h - 1L), 1, 1 + gap, real) +
    1i * c(runif(h, .03, .43), miss, imag)
}

source("benchmarks/check-sparse-sets.R", local = TRUE)
run_set_checks(cases, spectrum, study, route, out)

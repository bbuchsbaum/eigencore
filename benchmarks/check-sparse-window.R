# R_LIBS=<installed library> Rscript --vanilla benchmarks/check-sparse-window.R result.csv
# The reference roots precede the similarity. Supply exact vectors for a
# correct set and an incomplete set, then repeat with repairs enabled.
suppressPackageStartupMessages({library(Matrix); library(eigencore)})
args <- commandArgs(TRUE)
dense <- identical(args[-1L], "dense")
stopifnot(length(args) == 1L || dense, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
source("benchmarks/check-sparse-sets.R", local = TRUE)
out <- args[1L]

design <- function(condition, seed) {
  cases <- expand.grid(style = c("isolated", "tied", "crowded", "sector", "sensitive"),
                       k = c(4L, 6L, 8L, 10L, 12L), n = c(578L, 898L, 1310L, 1834L),
                       cond = condition, stringsAsFactors = FALSE)
  i <- seq_len(nrow(cases))
  cases$seed <- seed + 227L * i
  cases$power <- c(-70L, 0L, 70L)[1L + i %% 3L]
  cases
}
cases <- rbind(design(c(1, 3), 7238111L), design(c(30, 300, 3000), 9345277L))

if (dense) {
  # Mix all coordinates. Large cases exercise the window and the smaller
  # control cases exercise the complete complement after a repair.
  cases <- subset(cases, n > 1024L | (n == 578L & cond == 1))
  cases$seed <- cases$seed + 13930000L
}

spectrum <- function(style, m, h) {
  # Rank h cuts an isolated near pair. A tie or crowd at the end of
  # the six extra real directions must not be split. Very small gaps
  # inside the group can also be below the uncertainty of its roots.
  delta <- if (style == "sensitive") 3e-8 else runif(1L, 1e-5, 8e-5)
  top <- c(seq(1.04, 1.008, length.out = h)[-h], 1, 1 + delta)
  next_roots <- switch(style,
    tied = c(.996, .992, .992, .98, .965),
    crowded = 1 - seq(.0002, .0004, length.out = 9L),
    c(.996, .992, .986, .978, .966))
  tail <- sort(runif(m - length(top) - length(next_roots), .15, .91), decreasing = TRUE)
  angle <- runif(m, .09, pi - .09)
  j <- h + seq_len(6L)
  angle[j] <- c(1.05, 2.44, .53, 2.11, .65, 2.7)
  if (style == "sector") angle <- runif(m, .05, 1.4)
  c(top, next_roots, tail) * exp(1i * angle)
}
run_set_checks(cases, spectrum, "window", if (dense) "dense" else "screen", out)
x <- read.csv(out)
print(with(subset(x, task == "valid"), table(style, resolved)))
stopifnot(any(x$resolved & x$task == "valid" & x$style == "isolated"),
          !any(x$resolved & x$style %in% c("crowded", "tied", "sensitive", "sector")))
if (dense) {
  stopifnot(!any(x$resolved & (x$n <= 1024L | x$task != "valid")))
} else {
  stopifnot(any(x$resolved & x$task == "repair" & x$style == "isolated"))
}

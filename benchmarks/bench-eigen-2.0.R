#!/usr/bin/env Rscript
# Run in a fresh R process with a single BLAS thread. See
# docs/plans/2.0.0-integration.md for commands and interpretation.
# This script is outside the package. PRIMME is a benchmark dependency only.
suppressPackageStartupMessages({
  library(Matrix)
  library(eigencore)
})
options(eigencore.threads = 1L, eigencore.require_completeness = TRUE)
stopifnot(requireNamespace("RSpectra", quietly = TRUE),
          requireNamespace("PRIMME", quietly = TRUE))

arg <- function(name, default) {
  prefix <- paste0("--", name, "=")
  x <- commandArgs(trailingOnly = TRUE)
  hit <- x[startsWith(x, prefix)]
  if (length(hit)) substring(hit[[1]], nchar(prefix) + 1L) else default
}
profile <- match.arg(arg("profile", "quick"),
                     c("quick", "tuning", "holdout", "confirm", "matrix", "focus", "applications"))
reps <- as.integer(arg("reps", if (profile == "quick") 1L else 7L))
out <- arg("out", paste0("eigen-", profile, ".csv"))
only <- strsplit(arg("cases", ""), ",", fixed = TRUE)[[1L]]
# Compare right eigenvectors by default. The two-sided comparison includes
# the adjoint solve and verifies the matched left vectors on both sides.
sides <- match.arg(arg("sides", "right"), c("right", "both"))
both <- sides == "both"
settings <- match.arg(arg("settings", "standard"), c("standard", "extended", "window"))
# Leave exploratory samples 12, 13, 16, 17, 19 and 20 out of confirmation.
sample_id <- as.integer(match.arg(arg("sample", "0"), as.character(c(0:11, 14:15, 18L, 21:168))))
if (sample_id != 0L && profile != "focus") stop("--sample requires --profile=focus")
if (settings == "window") {
  stopifnot(sample_id == 11L, !both, identical(only, c("sparse8192", "sparse16384", "sparse32768")))
}
save_inputs <- arg("save-inputs", "")
load_inputs <- arg("load-inputs", "")
if (nzchar(save_inputs) || nzchar(load_inputs)) {
  stopifnot(profile %in% c("focus", "applications"), xor(nzchar(save_inputs), nzchar(load_inputs)))
  if (nzchar(save_inputs)) {
    if (!dir.create(save_inputs, showWarnings = FALSE))
      stop("--save-inputs requires a new directory.")
  } else if (!dir.exists(load_inputs)) stop("Missing --load-inputs directory.")
}
engines <- strsplit(arg("engines", "eigencore,RSpectra,PRIMME"), ",", fixed = TRUE)[[1L]]
stopifnot(reps > 0, length(engines) > 0, !anyDuplicated(engines),
          all(engines %in% c("eigencore", "RSpectra", "PRIMME")))
threads <- c("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS", "OMP_NUM_THREADS")
if (!all(Sys.getenv(threads) == "1")) {
  stop("Set these variables to 1 before starting R: ", paste(threads, collapse = ", "))
}
if (!nzchar(save_inputs) && file.exists(out))
  stop("Choose a new --out path. Existing results are preserved.")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
tol <- 1e-8
quick <- profile == "quick"
held <- profile %in% c("holdout", "confirm", "focus")
confirm <- profile == "confirm"
size <- function(quick_n, tune_n, held_n, confirm_n) {
  as.integer(if (quick) quick_n else if (confirm) confirm_n else if (held) held_n else tune_n)
}
# Parameters and seeds for the confirmation panel differ from the tuning
# problems. Keep failing rows. Do not choose the best trial or the best seed.
cases <- list(
  wishart     = list(n = size(384, 1500, 1728, 1600), k = 10L, which = "LA"),
  power       = list(n = size(384, 2000, 1856, 2048), k = 10L, which = "LA"),
  cluster     = list(n = size(384, 2000, 1920, 1824), k = 10L, which = "LA"),
  wigner      = list(n = size(400, 1100, 1320, 1440), k = 8L, which = "LM"),
  dense_large = list(n = size(512, 3000, 3328, 3200), k = 6L, which = "LA"),
  sparse_la   = list(n = size(800, 20000, 23500, 22800), k = 10L, which = "LA", d = 5),
  sparse_sa   = list(n = size(800, 20000, 23500, 22800), k = 10L, which = "SA", d = 5),
  sparse_lm   = list(n = size(800, 18000, 24500, 23100), k = 8L, which = "LM", d = 15),
  sparse_wide = list(n = size(900, 20000, 21500, 22500), k = 30L, which = "LA", d = 6),
  band        = list(n = size(700, 12500, 15500, 14000), k = 12L, which = "LA"),
  path        = list(n = size(500, 20000, 25000, 24000), k = 8L, which = "SA"),
  grid        = list(g = size(25, 150, 128, 135), k = 10L, which = "SA"),
  interior    = list(g = size(24, 100, 112, 108), k = 6L, which = "near"),
  fem         = list(g = size(15, 50, 46, 48), k = 6L, which = "SA"),
  directed    = list(n = size(300, 3500, 4800, 5200), k = 6L, which = "LM"),
  nonsym      = list(n = size(150, 720, 800, 896), k = 6L, which = "LM"),
  dense_top   = list(n = size(480, 1650, 1900, 1760), k = 1L, which = "LA"),
  graph_top   = list(n = size(900, 50000, 58000, 56000), k = 1L, which = "LA", d = 8),
  general     = list(n = size(160, 768, 864, 928), k = 6L, which = "LM")
)
# Additional cases fixed after tuning the three optimization priorities.
# Vary dimension, spectral shape and target. Keep the original panel intact.
if (profile == "focus") {
  cases <- list(
    directed4 = list(family = "directed", n = 8192L, k = 4L, which = "LM"),
    directed6 = list(family = "directed", n = 15872L, k = 6L, which = "LM"),
    sparse_mod = list(family = "nonsym", n = 654L, k = 4L, which = "LM"),
    sparse_real = list(family = "nonsym", n = 1196L, k = 9L, which = "SR"),
    dense_mod = list(family = "general", n = 717L, k = 6L, which = "LM"),
    dense_real = list(family = "general", n = 1088L, k = 8L, which = "LR"),
    cov_small = list(family = "wishart", n = 720L, k = 1L, which = "LA"),
    cov_mid = list(family = "wishart", n = 1712L, k = 1L, which = "LA"),
    cov_large = list(family = "wishart", n = 2896L, k = 1L, which = "LA"),
    indefinite = list(family = "wigner", n = 1333L, k = 1L, which = "LM"),
    lower = list(family = "wigner", n = 1984L, k = 1L, which = "SA"),
    decay = list(family = "power", n = 2032L, k = 1L, which = "LA"),
    rank20 = list(family = "sparse_wide", n = 10100L, k = 20L, which = "LA", d = 7),
    rank24 = list(family = "sparse_wide", n = 14750L, k = 24L, which = "SA", d = 10),
    rank32 = list(family = "sparse_wide", n = 19100L, k = 32L, which = "LM", d = 5),
    rank40 = list(family = "sparse_wide", n = 21780L, k = 40L, which = "LA", d = 11),
    rank48 = list(family = "sparse_wide", n = 26350L, k = 48L, which = "SA", d = 8),
    rank60 = list(family = "sparse_wide", n = 32300L, k = 60L, which = "LM", d = 5)
  )
  # Reserve a second set of dimensions and seeds for validation after
  # the solver changes. Keep the target, rank and expected degree fixed.
  if (sample_id == 3L) {
    cases <- lapply(cases, function(x) {
      x$n <- (9L * x$n) %/% 8L + 1L
      x
    })
  }
  # The portability panel has new seeds, new dimensions and denser
  # sparse symmetric inputs. Freeze it after the product kernels.
  if (sample_id == 4L) {
    cases <- lapply(cases, function(x) {
      x$n <- (17L * x$n) %/% 16L + 3L
      if (x$family == "sparse_wide") x$d <- x$d + 2L
      x
    })
  }
  # Independent replication after the real norm and dense product changes.
  if (sample_id == 5L) {
    cases <- lapply(cases, function(x) {
      x$n <- (5L * x$n) %/% 4L + 5L
      if (x$family == "sparse_wide") x$d <- x$d + 1L
      x
    })
  }
  # Sample 7 changes both size and seed for the integrated 2.0 solver.
  # Sample 8 independently repeats those sizes after the solver was frozen.
  if (sample_id %in% 7:8) {
    cases <- lapply(cases, function(x) {
      x$n <- (19L * x$n) %/% 16L + 7L
      if (x$family == "sparse_wide") x$d <- x$d + 3L
      x
    })
  }
  # Keep dimensions fixed when drawing fresh matrices for the same task.
  if (sample_id %in% c(9:10, 14:15, 21:32, 41:42, 49:50, 57:58, 73:74, 89:90)) {
    cases <- lapply(cases, function(x) {
      x$n <- (9L * x$n) %/% 8L + 13L
      if (x$family == "sparse_wide") x$d <- x$d + 2L
      x
    })
  }
  # Separate size study for the three original gaps. Each requested
  # nonsymmetric rank occurs at two sizes and both real-part directions.
  # The LAPACK reference can add one root to complete a conjugate pair.
  if (sample_id %in% c(33:40, 59:66, 75:82, 91:98)) {
    varied <- sample_id >= 59L
    starts <- c(33L, 59L, 75L, 91L)
    first <- max(starts[starts <= sample_id])
    j <- sample_id - first
    ranks <- if (varied) c(4L, 7L, 10L, 11L) else c(4L, 7L, 9L, 11L)
    k <- c(ranks, rev(ranks))[j + 1L]
    cases <- cases[c("directed4", "directed6", "sparse_mod", "sparse_real",
                     "dense_mod", "dense_real", "cov_mid", "indefinite", "lower", "decay")]
    cases$directed4$n <- if (varied) 5807L + 1141L * j else 5341L + 1117L * j
    cases$directed6$n <- if (varied) 9811L + 1951L * j else 9239L + 1907L * j
    ns <- if (varied) 557L + 203L * j else 631L + 199L * j
    nd <- if (varied) 543L + 180L * j else 527L + 170L * j
    if (varied) {
      # Use the same range of average row lengths in opposite orders.
      degree <- c(3L, 6L, 9L, 12L, 10L, 7L, 4L, 5L)
      cases$sparse_mod$degree <- degree[j + 1L]
      cases$sparse_real$degree <- degree[8L - j]
    }
    for (id in c("sparse_mod", "sparse_real", "dense_mod", "dense_real")) {
      cases[[id]]$n <- if (startsWith(id, "sparse")) ns else nd
      cases[[id]]$k <- k
    }
    cases$sparse_real$which <- if (j %% 2L) "LR" else "SR"
    cases$dense_real$which <- if (j %% 2L) "SR" else "LR"
    for (id in c("cov_mid", "indefinite", "lower", "decay")) {
      cases[[id]]$n <- if (varied) 798L + 237L * j else 777L + 211L * j
    }
  }
  # Vary decay on independent orthogonal similarities. Rotate the three
  # requests so that each exponent gets each target at two dimensions.
  if (sample_id %in% c(43:48, 51:56, 67:72)) {
    if (sample_id <= 48L) {
      j <- sample_id - 43L
      n <- c(771L, 1033L, 1525L, 1967L, 2297L, 2653L)[j + 1L]
      rates <- c(power085 = .85, power115 = 1.15, power165 = 1.65)
    } else {
      # Include a slow decay for which the residual count may fall short,
      # and a spectrum that alternates signs on both sides of zero.
      if (sample_id <= 56L) {
        j <- sample_id - 51L
        n <- c(893L, 1195L, 1537L, 1879L, 2221L, 2581L)[j + 1L]
      } else {
        j <- sample_id - 67L
        n <- c(811L, 1117L, 1439L, 1771L, 2101L, 2491L)[j + 1L]
      }
      rates <- c(power066 = .66, power073 = .73, power079 = .79,
                 power085 = .85, power099 = .99, mixed076 = .76)
    }
    cases <- setNames(lapply(seq_along(rates), function(i) {
      target <- c("LA", "SA", "LM")[(i - 1L + j) %% 3L + 1L]
      sign <- if (target == "SA" || (target == "LM" && j %% 2L)) -1 else 1
      spec <- list(family = "power", n = n, k = 1L, which = target, sign = sign,
                   exponent = rates[[i]])
      if (names(rates)[i] == "mixed076") spec$mixed <- TRUE
      spec
    }), names(rates))
  }
  # Repeat the factor study on fresh draws and extend it across the
  # 24 MiB search workspace limit between 3452 and 3453 rows.
  # Keep an isolated root in each panel to cover the path without a factor.
  if (sample_id %in% 99:132) {
    n <- if (sample_id <= 104L) {
      c(512L, 559L, 613L, 671L, 719L, 767L)[sample_id - 98L]
    } else {
      pos <- sample_id - if (sample_id <= 116L) 104L else 116L
      c(512L, 661L, 767L, 823L, 1024L, 1281L, 1536L, 1939L,
        2048L, 2431L, 2767L, 3072L, 3271L, 3452L, 3453L, 4096L)[pos]
    }
    cases <- cases[c("cov_mid", "indefinite", "lower", "decay")]
    for (id in names(cases)) cases[[id]]$n <- n
  }
  # Fresh sparse column lengths and long one-vector searches. Keep both
  # dense general targets on each side of the 16 MiB copy limit and an
  # isolated root as a control. Case order determines the seeds for
  # both inputs and solves.
  if (sample_id %in% 133:144) {
    j <- sample_id - 133L
    cases <- cases[c("directed4", "directed6", "sparse_mod", "sparse_real",
                     "dense_mod", "dense_real", "cov_mid", "indefinite", "lower", "decay")]
    cases$directed4$n <- 5549L + 821L * j
    cases$directed6$n <- 9901L + 1423L * j
    degree <- c(4L, 9L, 6L, 11L, 5L, 8L, 7L, 12L, 10L, 4L, 6L, 3L)
    cases$sparse_mod$degree <- degree[j + 1L]
    cases$sparse_real$degree <- degree[12L - j]
    ranks <- c(4L, 6L, 7L, 9L, 11L, 10L)
    for (id in c("sparse_mod", "sparse_real", "dense_mod", "dense_real")) {
      cases[[id]]$n <- if (startsWith(id, "sparse")) 597L + 109L * j else 545L + 127L * j
      cases[[id]]$k <- c(ranks, rev(ranks))[j + 1L]
    }
    cases$sparse_real$which <- if (j %% 2L) "LR" else "SR"
    cases$dense_real$which <- if (j %% 2L) "SR" else "LR"
    n <- c(2048L, 2141L, 2359L, 2483L, 2637L, 2849L, 3025L, 3173L,
           3331L, 3451L, 3581L, 3959L)[j + 1L]
    for (id in c("cov_mid", "indefinite", "lower", "decay")) cases[[id]]$n <- n
  }
  # Pair the three original gaps with two larger symmetric sparse
  # problems per draw. Cross the 16 MiB dense copy boundary and both
  # sides of the sparse packing limit. Only the four general random
  # problems can grow by one root to complete a conjugate pair.
  if (sample_id %in% 145:168) {
    # Draws 157–168 repeat the design on independent matrices. Only
    # the schedule wraps. Matrix and solver seeds always use sample_id.
    j <- (sample_id - 145L) %% 12L
    i <- j + 1L
    cases <- cases[c("directed4", "directed6", "sparse_mod", "sparse_real",
                     "dense_mod", "dense_real", "cov_mid", "indefinite", "lower", "decay")]
    cases$directed4$n <- 5849L + 827L * j
    cases$directed6$n <- 9389L + 1523L * j
    degree <- c(3L, 5L, 7L, 8L, 10L, 11L, 4L, 9L, 12L, 6L, 7L, 5L)
    cases$sparse_mod$degree <- degree[i]
    cases$sparse_real$degree <- rev(degree)[i]
    sp <- c(512L, 641L, 731L, 883L, 1007L, 1024L, 1025L, 1211L,
            1411L, 1561L, 1847L, 2003L)[i]
    de <- c(559L, 713L, 793L, 991L, 1079L, 1311L, 1448L, 1449L,
            1537L, 1801L, 2029L, 2048L)[i]
    ranks <- c(4L, 5L, 7L, 8L, 11L, 10L)
    for (id in c("sparse_mod", "sparse_real", "dense_mod", "dense_real")) {
      cases[[id]]$n <- if (startsWith(id, "sparse")) sp else de
      cases[[id]]$k <- c(ranks, rev(ranks))[i]
    }
    cases$sparse_real$which <- if (j %% 2L) "LR" else "SR"
    cases$dense_real$which <- if (j %% 2L) "SR" else "LR"
    n <- c(557L, 701L, 768L, 913L, 1193L, 1543L, 2017L, 2197L,
           2491L, 3089L, 3453L, 4001L)[i]
    for (id in c("cov_mid", "indefinite", "lower", "decay")) cases[[id]]$n <- n
    width <- c(5L, 7L, 9L, 11L, 13L, 15L, 16L, 17L, 12L, 8L, 6L, 14L)
    slot <- 1L + (j + j %/% 3L) %% 3L
    cases$rank_a <- list(family = "sparse_wide", n = 9997L + 541L * j,
                         k = c(20L, 24L, 32L)[slot], d = width[i],
                         which = c("LA", "SA", "LM")[1L + j %% 3L])
    cases$rank_b <- list(family = "sparse_wide", n = 19681L + 1399L * j,
                         k = c(60L, 48L, 40L)[slot], d = rev(width)[i],
                         which = c("LM", "LA", "SA")[1L + j %% 3L])
  }
  # Six real dense triangular families. Every family has one rank-one
  # and one rank-six problem for each of the three nonsymmetric targets.
  if (sample_id %in% 83:88) {
    j <- sample_id - 83L
    n <- c(593L, 863L, 1163L, 1511L, 1907L, 2371L)[j + 1L]
    ids <- c("band_real", "band_pair", "full_real", "full_pair", "perm_real", "perm_pair")
    cases <- setNames(lapply(seq_along(ids), function(i) {
      offset <- j + i - 1L
      list(family = "dense_triangular", n = n, k = if (offset %% 2L) 6L else 1L,
           which = c("LM", "LR", "SR")[offset %% 3L + 1L], upper = j >= 3L)
    }), ids)
  }
  # Hold size and expected degree fixed while varying target and rank.
  # Each cell uses a different matrix. Keep this study separate from the
  # two broad comparison panels.
  if (sample_id == 18L) {
    grid <- expand.grid(k = c(6L, 8L, 10L, 12L), target = c("LA", "SA", "LM"),
                        stringsAsFactors = FALSE)
    cases <- setNames(lapply(seq_len(nrow(grid)), function(i) {
      list(family = "sparse_wide", n = 20000L, k = grid$k[i], which = grid$target[i], d = 5L)
    }), paste0("rank", grid$k, grid$target))
  }
  # A separate scale test. Never pool these cases into the focus scores.
  if (sample_id == 6L) {
    cases <- list(
      rank72 = list(family = "sparse_wide", n = 43000L, k = 72L, which = "LA", d = 7),
      rank84 = list(family = "sparse_wide", n = 52001L, k = 84L, which = "SA", d = 6),
      rank100 = list(family = "sparse_wide", n = 70001L, k = 100L, which = "LM", d = 5)
    )
  }
  # A separate size study after draws 9 and 10. Do not pool these with
  # either the original comparisons or the previously examined stress case.
  if (sample_id == 11L) {
    cases <- list(
      sparse8192 = list(family = "sparse_edge", n = 8192L, k = 6L, which = "LM", d = 5),
      sparse16384 = list(family = "sparse_edge", n = 16384L, k = 8L, which = "LR", d = 7),
      sparse32768 = list(family = "sparse_edge", n = 32768L, k = 10L, which = "LM", d = 6),
      cov4096 = list(family = "wishart", n = 4096L, k = 1L, which = "LA"),
      indefinite5120 = list(family = "wigner", n = 5120L, k = 1L, which = "LM"),
      cov6144 = list(family = "wishart", n = 6144L, k = 1L, which = "LA")
    )
  }
}
# Supplementary, fixed examples distributed with Matrix. Report these
# separately from the 19-case panel. Use the same audit and timing loop.
if (profile == "matrix") {
  cases <- list(
    KNex = list(k = 10L, which = "LA"),
    USCounties = list(k = 10L, which = "LA"),
    wrld_1deg = list(k = 10L, which = "LA")
  )
}
# A separate supplement applies the three priority workloads to fixed
# data. Construction and the reference eigensolves are outside the timer.
if (profile == "applications") {
  cases <- list(
    county_walk = list(k = 6L, which = "LR"),
    KNexPCA = list(k = 1L, which = "LA"),
    KNex = list(k = 24L, which = "LA"),
    USCounties = list(k = 24L, which = "LA"),
    wrld_1deg = list(k = 24L, which = "LA")
  )
}
# This previously examined matrix is an opt-in stress test, never a
# held-out case. Older versions may require multiple dense 20000^2 copies.
if (identical(only, "stress")) {
  stopifnot(profile == "tuning", !both, packageVersion("eigencore") >= "2.0.0")
  cases <- list(stress = list(n = 20000L, k = 6L, which = "LM"))
}
if (length(only)) stopifnot(all(only %in% names(cases)))
if (both) {
  eligible <- names(cases)[vapply(names(cases), function(id) {
    family <- cases[[id]][["family"]]
    if (is.null(family)) family <- id
    family %in% c("directed", "dense_triangular", "nonsym", "general", "sparse_edge", "county_walk")
  }, logical(1))]
  if (!length(only)) only <- eligible
  stopifnot(length(only) > 0L, all(only %in% eligible))
}
as_csc <- function(A) methods::as(methods::as(A, "generalMatrix"), "CsparseMatrix")
path_matrix <- function(n) {
  Matrix::bandSparse(n, k = -1:1,
    diagonals = list(rep(-1, n - 1L), rep(2, n), rep(-1, n - 1L)))
}
order_target <- function(v, z) {
  switch(z$which, LA = order(-v), SA = order(v), LM = order(-Mod(v)),
         LR = order(-Re(v)), SR = order(Re(v)),
         near = order(abs(v - z$sigma)))
}
make_case <- function(id, z) {
  z$id <- id
  offset <- if (profile == "focus") 3718219L else if (confirm) 6139947L else 902113L
  offset <- offset + 10000019L * sample_id
  z$seed <- if (held) offset + 71L * match(id, names(cases)) else
    switch(id, wishart = 105L, sparse_la = 101L, sparse_sa = 101L,
           100L + match(id, names(cases)))
  if (!is.null(z[["family"]])) id <- z[["family"]]
  if (id == "sparse_sa") z$seed <- if (held) offset + 71L * 6L else 101L
  if (id == "stress") z$seed <- 102L
  z$general <- id %in% c("directed", "dense_triangular", "nonsym", "general", "stress", "sparse_edge", "county_walk")
  set.seed(z$seed)
  n <- z$n
  full <- NULL
  source <- "analytic"
  if (profile %in% c("matrix", "applications")) {
    store <- new.env(parent = baseenv())
    dataset <- switch(id, county_walk = "USCounties", KNexPCA = "KNex", id)
    utils::data(list = dataset, package = "Matrix", envir = store)
    X <- store[[dataset]]
    if (id == "county_walk") {
      # A simple random walk on the largest connected component has
      # a nonsymmetric transition matrix D^-1 G. The similar symmetric
      # matrix D^(-1/2) G D^(-1/2) gives a full independent reference.
      G <- as_csc(1 * (X != 0))
      cc <- Matrix::dmperm(G + Matrix::Diagonal(nrow(G)))
      j <- which.max(diff(cc$r))
      ix <- cc$p[seq.int(cc$r[j] + 1L, cc$r[j + 1L])]
      G <- G[ix, ix]
      d <- Matrix::rowSums(G)
      stopifnot(all(d > 0), isTRUE(Matrix::isSymmetric(G, tol = 0)))
      A <- as_csc(Matrix::Diagonal(x = 1 / d) %*% G)
      stopifnot(!Matrix::isSymmetric(A), max(abs(Matrix::rowSums(A) - 1)) < 1e-13)
      S <- as.matrix(G) / sqrt(outer(d, d))
      full <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
      source <- "symmetric similarity and LAPACK"
    } else if (id == "KNexPCA") {
      A <- stats::cov(as.matrix(X$mm))
    } else {
      A <- as_csc(if (id == "KNex") Matrix::crossprod(X$mm) else X)
      stopifnot(nrow(A) == ncol(A), isTRUE(Matrix::isSymmetric(A, tol = 0)))
    }
    if (id %in% c("KNex", "KNexPCA") || (profile == "applications" && id == "USCounties")) {
      full <- eigen(as.matrix(A), symmetric = TRUE, only.values = TRUE)$values
      source <- "LAPACK"
    } else if (id == "wrld_1deg") {
      # Normalized adjacency D^(-1/2) G D^(-1/2). Each connected
      # nontrivial component supplies one largest eigenvalue of one.
      # Both oversized scalar solves can miss copies in this spectrum.
      d <- Matrix::rowSums(A != 0)
      entries <- summary(A)
      blocks <- Matrix::dmperm(A + Matrix::Diagonal(nrow(A)))
      stopifnot(min(entries$x) > 0, all(Matrix::diag(A) == 0),
                max(abs(entries$x - 1 / sqrt(d[entries$i] * d[entries$j]))) < 1e-14,
                sum(diff(blocks$r) > 1L) >= z$k)
      full <- rep(1, z$k)
      source <- "normalized adjacency components"
    }
  } else if (id %in% c("wishart", "dense_large", "wigner", "dense_top")) {
    X <- matrix(rnorm(n * n), n)
    A <- if (id == "wigner") (X + t(X)) / sqrt(2 * n) else crossprod(X) / n
    full <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
    source <- "LAPACK"
  } else if (id %in% c("power", "cluster")) {
    Q <- qr.Q(qr(matrix(rnorm(n * n), n)))
    top <- c(1, 1, 1, 1 - 1e-6 * (1:3), 0.9, 0.9, 0.85, 0.8)
    full <- if (!is.null(z$exponent)) {
      z$sign * seq_len(n)^(-z$exponent)
    } else if (id == "power") {
      seq_len(n)^(-if (confirm) 1.08 else if (held) 1.15 else 1)
    } else c(top, runif(n - length(top), 0, 0.7))
    if (isTRUE(z$mixed)) full[seq(2L, n, by = 2L)] <- -full[seq(2L, n, by = 2L)]
    A <- Q %*% (full * t(Q))
    A <- (A + t(A)) / 2
  } else if (id == "sparse_edge") {
    A <- Matrix::rsparsematrix(n, n, z$d / n)
    # Resolve the ordering and the gap to the next pair before timing.
    # Check the selected set separately against ARPACK on the saved input.
    extra <- z$k + 12L
    set.seed(z$seed + 421L)
    full <- RSpectra::eigs(A, extra, which = z$which, opts = list(
      tol = 1e-11, ncv = 120L, maxitr = 3000L))$values
    stopifnot(length(full) >= z$k + 2L, all(is.finite(full)))
    keys <- if (z$which == "LM") Mod(full) else Re(full)
    keys <- sort(keys, decreasing = TRUE)
    if (keys[z$k] - keys[z$k + 1L] < 1e-10) z$k <- z$k + 1L
    stopifnot(keys[z$k] - keys[z$k + 1L] > 1e-7 * abs(keys[1L]))
    source <- "oversampled RSpectra"
  } else if (startsWith(id, "sparse_") || id == "graph_top") {
    A <- as_csc(Matrix::rsparsematrix(n, n, z$d / n, symmetric = TRUE))
    if (id == "graph_top") {
      A <- abs(A)
      Matrix::diag(A) <- 0
      A <- Matrix::drop0(A)
    }
  } else if (id == "band") {
    bands <- 0:8
    U <- Matrix::bandSparse(n, k = bands, diagonals = lapply(bands, function(j) rnorm(n - j)))
    A <- as_csc(U + Matrix::t(U) - Matrix::Diagonal(x = Matrix::diag(U)))
  } else if (id == "path") {
    A <- as_csc(path_matrix(n))
    full <- 4 * sin(seq_len(n) * pi / (2 * (n + 1)))^2
  } else if (id %in% c("grid", "interior", "fem")) {
    g <- z$g
    L <- path_matrix(g)
    t <- pi * seq_len(g) / (g + 1)
    w <- 4 * sin(t / 2)^2
    if (id == "fem") {
      M <- Matrix::bandSparse(g, k = -1:1,
        diagonals = list(rep(1/6, g - 1L), rep(2/3, g), rep(1/6, g - 1L)))
      z$B <- as_csc(Matrix::kronecker(M, M))
      w <- w / (2/3 + cos(t)/3)
    } else M <- Matrix::Diagonal(g)
    A <- as_csc(Matrix::kronecker(L, M) + Matrix::kronecker(M, L))
    full <- as.vector(outer(w, w, "+"))
    if (id == "interior") z$sigma <- if (confirm) 3.971 else if (held) 3.943 else 4.01
  } else if (id == "dense_triangular") {
    # A real leading root and five more separated from the background.
    # In pair cases, replace four of the six roots with two rotation blocks.
    width <- if (startsWith(z$id, "band_")) 6L else n - 1L
    A <- matrix(0, n, n)
    for (d in seq_len(width)) {
      col <- seq_len(n - d)
      A[cbind(col + d, col)] <- rnorm(n - d, sd = 0.18 / sqrt(width))
    }
    full <- runif(n, -1, 1)
    paired <- endsWith(z$id, "_pair")
    leading <- if (paired) c(1.6, 1.5, 1.3, 1.2) else c(1.6, 1.5, 1.4, 1.3, 1.2, 1.1)
    index <- sample.int(n %/% 2L, length(leading)) * 2L - 1L
    sign <- if (z$which == "SR" || (z$which == "LM" && z$upper)) -1 else 1
    full[index] <- sign * leading
    if (paired) {
      start <- index[c(2L, 4L)]
      b <- c(.24, .19)
      A[cbind(start, start + 1L)] <- b
      A[cbind(start + 1L, start)] <- -b
      full[start + 1L] <- full[start] - 1i * b
      full[start] <- full[start] + 1i * b
    }
    diag(A) <- Re(full)
    if (z$upper) A <- t(A)
    if (startsWith(z$id, "perm_")) {
      perm <- sample.int(n)
      A <- A[perm, perm]
    }
    source <- "known diagonal blocks"
  } else if (id == "directed") {
    # Non-normal block triangular problem. Three leading conjugate pairs
    # have known eigenvalues. A permutation removes the triangular ordering.
    U <- Matrix::triu(Matrix::rsparsematrix(n, n, 8/n), 1L) * 0.15
    d <- c(rep(c(5, -4, 3), each = 2), runif(n - 6, -1, 1))
    s <- c(1, 2, 1.5)
    A <- U + Matrix::Diagonal(x = d)
    j <- c(1L, 3L, 5L)
    A[cbind(j, j + 1L)] <- -s
    A[cbind(j + 1L, j)] <- s
    perm <- sample.int(n)
    A <- as_csc(A[perm, perm])
    full <- c(d[1:6] + 1i * rep(s, each = 2) * c(1, -1), d[-(1:6)])
  } else if (id == "stress") {
    A <- Matrix::rsparsematrix(n, n, 5/n)
    oversample <- function(k, m) {
      set.seed(231L + k)
      v <- RSpectra::eigs(A, k, which = "LM",
              opts = list(ncv = m, tol = 1e-11, maxitr = 3000L))$values
      stopifnot(length(v) >= z$k)
      v[order(-Mod(v))[seq_len(z$k)]]
    }
    full <- oversample(14L, 78L)
    alt <- oversample(26L, 125L)
    d <- Mod(outer(full, alt, "-"))
    stopifnot(all(rowSums(d < 1e-7) == 1L), all(colSums(d < 1e-7) == 1L))
    source <- "two enlarged RSpectra windows"
  } else if (id %in% c("nonsym", "general")) {
    A <- if (id == "general") {
      matrix(rnorm(n * n), n) / sqrt(n)
    } else {
      degree <- if (is.null(z$degree)) 5L else z$degree
      Matrix::rsparsematrix(n, n, degree / n)
    }
    full <- eigen(as.matrix(A), symmetric = FALSE, only.values = TRUE)$values
    source <- "LAPACK"
    # Avoid splitting the last conjugate pair.
    sorted <- switch(z$which, LM = sort(Mod(full), decreasing = TRUE),
                     LR = sort(Re(full), decreasing = TRUE), SR = sort(Re(full)))
    if (abs(sorted[z$k] - sorted[z$k + 1L]) < 1e-10) z$k <- z$k + 1L
  }
  if (is.null(full)) {
    # Agreement of two independently implemented, oversized solves is
    # evidence for this window. It is not an analytic completeness proof.
    extra <- z$k + 6L
    set.seed(z$seed + 812L)
    full <- RSpectra::eigs_sym(A, extra, which = z$which, opts = list(
      tol = 1e-11, ncv = max(80L, 3L * extra), maxitr = 3000L))$values
    set.seed(z$seed + 1421L)
    alt <- PRIMME::eigs_sym(A, NEig = extra, which = z$which, targetShifts = if (z$which == "LM") 0 else NULL, tol = 1e-10)$values
    take <- function(x) sort(x[order_target(x, z)[seq_len(z$k)]])
    stopifnot(length(full) >= z$k, length(alt) >= z$k,
              max(abs(take(full) - take(alt))) <= 1e-8 * max(abs(full)))
    source <- "oversampled consensus"
  }
  z$ref <- full[order_target(full, z)[seq_len(z$k)]]
  z$reference <- source
  z$A <- A
  z$n <- nrow(A)
  z$normA <- as.numeric(if (is.matrix(A)) norm(A, "I") else Matrix::norm(A, "I"))
  z$normB <- if (is.null(z$B)) 1 else as.numeric(Matrix::norm(z$B, "I"))
  z
}

graph_case <- function(id) id %in% c("USCounties", "wrld_1deg")
solve_shift <- function(z, engine) {
  if (!is.null(z$sigma)) return(z$sigma)
  if (startsWith(engine, "RSpectra.shift") || engine == "PRIMME.block.shift") {
    return(if (graph_case(z$id) || z$id == "county_walk") 1.00001 else 0)
  }
  NULL
}

solve_one <- function(z, engine) {
  A <- z$A
  k <- z$k
  if (engine == "eigencore") {
    target <- switch(z$which, LA = largest(), SA = smallest(),
                     LR = largest_real(), SR = smallest_real(),
                     LM = largest_magnitude(), near = nearest(z$sigma))
    if (z$general) {
      return(eigencore::eig_partial(
        A, k = k, target = target, B = z$B, tol = tol,
        left_vectors = if (both) "compute" else "none"
      ))
    }
    return(eigencore::eig_partial(A, k = k, target = target, B = z$B, tol = tol))
  }
  if (startsWith(engine, "PRIMME")) {
    prec <- NULL
    if (startsWith(engine, "PRIMME.block")) {
      if (engine == "PRIMME.block.shift") {
        F <- Matrix::Cholesky(solve_shift(z, engine) * Matrix::Diagonal(nrow(A)) -
                               Matrix::forceSymmetric(A), LDL = FALSE)
        prec <- function(x) as.matrix(Matrix::solve(F, x))
      }
      return(PRIMME::eigs_sym(
        A, NEig = k, which = "LA", tol = tol, maxBlockSize = k,
        x0 = matrix(rnorm(nrow(A) * k), nrow(A), k), maxMatvecs = 12000L,
        prec = prec
      ))
    }
    if (startsWith(engine, "PRIMME.prec")) {
      # Factor setup belongs inside the timed solve for every engine.
      sigma <- if (is.null(z$sigma)) 0 else z$sigma
      factor <- Matrix::Cholesky(Matrix::forceSymmetric(A),
                                 LDL = TRUE, super = FALSE, Imult = -sigma)
      prec <- function(x) as.matrix(Matrix::solve(factor, x))
    }
    return(PRIMME::eigs_sym(
      A, NEig = k, which = if (z$which == "near") z$sigma else z$which,
      targetShifts = if (z$which == "LM") 0 else NULL,
      tol = if (endsWith(engine, ".tight")) tol / 10 else tol,
      prec = prec, B = z$B, maxMatvecs = 12000L
    ))
  }
  opts <- list(tol = if (startsWith(engine, "RSpectra.tight")) tol / 100 else tol,
               maxitr = 1000L)
  if (startsWith(engine, "RSpectra.plus")) {
    # The larger study exposed missed sets even with a wider basis. Also
    # request extra eigenpairs and charge the selection to the timed solve.
    extra <- as.integer(sub("RSpectra.plus", "", engine, fixed = TRUE))
    opts$ncv <- switch(engine, RSpectra.plus4 = 64L, RSpectra.plus8 = 96L,
                       RSpectra.plus12 = 120L)
    fit <- RSpectra::eigs(A, k + extra, which = z$which, opts = opts)
    j <- head(order_target(fit$values, z), k)
    fit$values <- fit$values[j]
    fit$vectors <- fit$vectors[, j, drop = FALSE]
    return(fit)
  }
  if (engine == "RSpectra.wide" && z$id == "stress") {
    # A second fully timed configuration gets more room to resolve a
    # difficult nonsymmetric edge. Keep only the requested number of pairs.
    opts$ncv <- 78L
    fit <- RSpectra::eigs(A, 14L, which = "LM", opts = opts)
    j <- head(order(-Mod(fit$values)), k)
    fit$values <- fit$values[j]
    fit$vectors <- fit$vectors[, j, drop = FALSE]
    return(fit)
  }
  # Also allow an enlarged subspace for both symmetric and general cases.
  # On structured edge problems use it with the zero shift too.
  if (endsWith(engine, ".wide")) opts$ncv <- min(nrow(A), max(64L, 4L * k + 16L))
  if (engine == "RSpectra.narrow") opts$ncv <- min(nrow(A), k + max(8L, ceiling(k/2)))
  if (engine == "RSpectra.mid") opts$ncv <- min(nrow(A), max(32L, 3L * k + 1L))
  if (engine == "RSpectra.shift.224") opts$ncv <- 224L
  if (engine %in% c("RSpectra.shift.36", "RSpectra.shift.48")) {
    # A multiple root can defeat a scalar restart. Time the larger window
    # and recovery of the originally requested subspace together.
    extra <- if (engine == "RSpectra.shift.36") 36L else 48L
    opts$ncv <- 4L * extra + 16L
    fit <- RSpectra::eigs_sym(A, extra, which = "LM", sigma = solve_shift(z, engine),
                              opts = opts)
    j <- head(order_target(fit$values, z), k)
    fit$values <- fit$values[j]
    fit$vectors <- fit$vectors[, j, drop = FALSE]
    return(fit)
  }
  if (z$general) {
    # On the reversible walk the largest real values are also the
    # closest to a shift just above one. Include factorization time.
    sigma <- solve_shift(z, engine)
    which <- if (is.null(sigma)) z$which else "LM"
    fit <- RSpectra::eigs(A, k, which = which, sigma = sigma, opts = opts)
    if (!both || length(fit$values) != k) return(fit)
    # Count the transpose, independent left solve, matching and rescaling.
    # For real A use t(A) W = W Lambda and t(W) V = I, as in eigencore.
    At <- if (is.matrix(A)) t(A) else Matrix::t(A)
    left <- RSpectra::eigs(At, k, which = which, sigma = sigma, opts = opts)
    if (length(left$values) != k) return(fit)
    distance <- Mod(outer(fit$values, left$values, "-"))
    order_left <- max.col(-distance, ties.method = "first")
    if (anyDuplicated(order_left)) return(fit)
    W <- left$vectors[, order_left, drop = FALSE]
    scale <- colSums(W * fit$vectors)
    if (any(Mod(scale) < 100 * .Machine$double.eps)) return(fit)
    fit$left_vectors <- sweep(W, 2L, scale, "/")
    return(fit)
  }
  if (!is.null(z$B)) {
    # B = R'R. Include both factorization and recovery of original vectors.
    R <- Matrix::chol(Matrix::forceSymmetric(z$B))
    Rt <- Matrix::t(R)
    if (startsWith(engine, "RSpectra.shift")) {
      F <- Matrix::Cholesky(Matrix::forceSymmetric(A), LDL = FALSE)
      op <- function(y, args) as.numeric(R %*% Matrix::solve(F, Rt %*% y))
      fit <- RSpectra::eigs_sym(op, k, n = nrow(A), which = "LA", opts = opts)
      fit$values <- 1 / fit$values
    } else {
      op <- function(y, args) as.numeric(Matrix::solve(Rt, A %*% Matrix::solve(R, y)))
      fit <- RSpectra::eigs_sym(op, k, n = nrow(A), which = "SA", opts = opts)
    }
    fit$vectors <- as.matrix(Matrix::solve(R, fit$vectors))
    return(fit)
  }
  sigma <- solve_shift(z, engine)
  RSpectra::eigs_sym(A, k, which = if (is.null(sigma)) z$which else "LM",
                     sigma = sigma, opts = opts)
}

# Reapply the original source outside every timed region. No dense copy of
# a sparse operator is needed even when the eigenvectors are complex.
set_tolerance <- function(z) {
  1e-7 * max(Mod(z$ref)) + 500 * .Machine$double.eps * z$normA
}

audit <- function(z, result) {
  bad <- c(count = 0, residual = Inf, backward = Inf, orth = NA_real_,
           set_error = Inf, valid = 0)
  if (inherits(result, "error")) return(bad)
  w <- result$values
  V <- result$vectors
  bad["count"] <- length(w)
  if (length(w) != z$k || !is.matrix(V) || !identical(dim(V), c(z$n, z$k)) ||
      any(!is.finite(w)) || any(!is.finite(V))) return(bad)
  AV <- if (is.complex(V)) {
    as.matrix(z$A %*% Re(V)) + 1i * as.matrix(z$A %*% Im(V))
  } else as.matrix(z$A %*% V)
  BV <- if (is.null(z$B)) V else as.matrix(z$B %*% V)
  vnorm <- sqrt(colSums(Mod(V)^2))
  if (any(vnorm == 0)) return(bad)
  res <- sqrt(colSums(Mod(AV - sweep(BV, 2, w, "*"))^2))
  backward <- max(res / (vnorm * (z$normA + Mod(w) * z$normB)))
  orth <- if (z$general) NA_real_ else max(abs(crossprod(V, BV) - diag(z$k)))
  # Match with multiplicity. Only non-normal examples require complex matching.
  if (!z$general) {
    err <- abs(sort(w) - sort(z$ref))
  } else {
    err <- numeric(z$k)
    for (j in seq_along(z$ref)) {
      nearest <- which.min(Mod(z$ref[j] - w))
      err[j] <- Mod(z$ref[j] - w[nearest])
      w <- w[-nearest]
    }
  }
  ok <- backward <= tol && (z$general || orth <= 1e-7) &&
    max(err) <= set_tolerance(z)
  c(count = z$k, residual = max(res), backward = backward, orth = orth,
    set_error = max(err), valid = as.numeric(isTRUE(ok)))
}

# On the smallest problems proc.time() can round a successful solve to
# zero. Use process user + system time in microseconds for every size-study
# method. Resolve the symbol on the warm-up, outside both timed regions.
size_study <- sample_id >= 33L
size_cpu <- local({
  clock <- NULL
  function() {
    if (is.null(clock)) {
      path <- Sys.getenv("EIGENCORE_BENCH_CLOCK")
      if (!nzchar(path)) stop("Set EIGENCORE_BENCH_CLOCK to the built process-clock library.")
      clock <<- getNativeSymbolInfo("eigencore_bench_cpu_seconds", dyn.load(path))
    }
    .Call(clock)
  }
})

measure <- function(z, engine, seed, rep) {
  warnings <- character()
  invisible(gc())
  set.seed(seed)
  cpu <- if (size_study) size_cpu() else proc.time()
  start <- Sys.time()
  obj <- tryCatch(withCallingHandlers(solve_one(z, engine), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = identity)
  elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  cpu <- if (size_study) size_cpu() - cpu else sum((proc.time() - cpu)[1:2])
  quality <- audit(z, obj)
  if (inherits(obj, "error")) warnings <- c(warnings, conditionMessage(obj))
  cert <- if (engine == "eigencore") isTRUE(obj$certificate$passed) else NA
  if (isTRUE(cert)) {
    stopifnot(isTRUE(obj$certificate$residual_passed),
              isTRUE(obj$certificate$target_passed),
              obj$certificate$target_completeness %in%
                c("exact", "inertia_verified", "probed", "repaired"))
  }
  counts <- if (engine == "eigencore" && !inherits(obj, "error")) work(obj)
  edge <- if (engine == "eigencore" && is.list(obj$restart)) obj$restart$edge_trial
  number <- function(x) if (length(x) == 1L) as.numeric(x) else NA_real_
  left_error <- biorth <- NA_real_
  if (z$general && !is.null(obj$left_vectors)) {
    W <- obj$left_vectors
    At <- if (is.matrix(z$A)) t(z$A) else Matrix::t(z$A)
    AtW <- as.matrix(At %*% Re(W)) + 1i * as.matrix(At %*% Im(W))
    normAt <- if (is.matrix(At)) norm(At, "I") else Matrix::norm(At, "I")
    left_error <- max(sqrt(colSums(Mod(AtW - sweep(W, 2, obj$values, "*"))^2)) /
      ((normAt + Mod(obj$values)) * sqrt(colSums(Mod(W)^2))))
    biorth <- max(Mod(crossprod(W, obj$vectors) - diag(ncol(W))))
  }
  left_ok <- !both || isTRUE(left_error <= tol && biorth <= 1e-7 &&
    (engine != "eigencore" || isTRUE(obj$left_certificate$passed)))
  if (sides == "right" && z$general && engine == "eigencore") {
    stopifnot(is.null(obj$left_vectors), is.null(obj$left_certificate))
  }
  data.frame(
    case = z$id, n = z$n, k = z$k, target = z$which,
    sigma = if (is.null(solve_shift(z, engine))) NA_real_ else solve_shift(z, engine),
    matrix_seed = z$seed, solve_seed = seed, profile = profile,
    rep = rep, planned_reps = reps, engine = engine, general = z$general,
    version = as.character(packageVersion(sub("[.].*$", "", engine))),
    requested_tol = if (startsWith(engine, "RSpectra.tight")) tol / 100 else
      if (endsWith(engine, ".tight")) tol / 10 else tol,
    completeness = if (length(obj$certificate$target_completeness)) {
      obj$certificate$target_completeness
    } else NA_character_,
    sides_required = if (both) "both" else "right",
    sides_mode = sides, settings = settings, sample_id = sample_id,
    elapsed_ms = elapsed * 1000, cpu_ms = cpu * 1000,
    cpu_clock = if (size_study) "getrusage" else "proc.time",
    reference = z$reference, count = quality[["count"]],
    max_residual = quality[["residual"]], backward = quality[["backward"]],
    orthogonality = quality[["orth"]], set_error = quality[["set_error"]],
    allowed_set_error = set_tolerance(z),
    certificate = cert, left_backward = left_error, biorthogonality = biorth,
    left_certificate = if (engine == "eigencore" && z$general && sides != "right") {
      isTRUE(obj$left_certificate$passed)
    } else NA,
    valid = quality[["valid"]] == 1 && !isFALSE(cert) && left_ok,
    method = if (engine == "eigencore" && length(obj$method)) obj$method[[1L]] else engine,
    matvecs = number(obj$matvecs),
    operator_columns = number(counts$operator_columns),
    certification_columns = number(counts$certification_operator_columns),
    adjoint_columns = number(counts$adjoint_columns),
    probe_columns = number(obj$certificate$completeness$operator_columns),
    single_steps = number(edge$single_steps),
    guarded_attempts = number(edge$guarded_attempts),
    guarded_factors = number(edge$guarded_factors),
    factor_ms = 1000 * number(edge$factor_seconds),
    diagnostic = if (length(warnings)) gsub("[\r\n]+", " ", paste(unique(warnings), collapse = " | ")) else "",
    row.names = NULL
  )
}

read_case <- function(id, directory = load_inputs) {
  file <- file.path(directory, case_file(id))
  z <- readRDS(file)
  z$input_md5 <- unname(tools::md5sum(file))
  spec <- cases[[id]]
  index <- match(id, names(cases))
  seed <- if (profile == "applications") 100L + index else
    3718219L + 10000019L * sample_id + 71L * index
  # is.finite() on implicit zeros would materialize a dense logical matrix.
  entries <- if (inherits(z$A, "sparseMatrix")) z$A@x else z$A
  if (sample_id %in% c(43:48, 51:56, 67:72)) {
    stopifnot(identical(z$exponent, spec$exponent), identical(z$sign, spec$sign),
              identical(z$mixed, spec$mixed), identical(z$ref, spec$sign))
  }
  if (identical(spec$family, "dense_triangular")) {
    stopifnot(is.matrix(z$A), is.double(z$A), isTRUE(z$general), z$k == spec$k,
              identical(z$upper, spec$upper), identical(z$reference, "known diagonal blocks"))
  }
  if (sample_id %in% 145:168 && identical(spec$family, "sparse_wide")) {
    stopifnot(identical(z$d, spec$d), identical(z$k, spec$k), identical(z$general, FALSE),
              identical(z$reference, "oversampled consensus"),
              inherits(z$A, "dgCMatrix"), Matrix::isSymmetric(z$A, tol = 0))
  }
  if (!is.null(spec$degree)) {
    stopifnot(identical(z$degree, spec$degree), inherits(z$A, "dgCMatrix"),
              length(entries) == spec$degree * spec$n)
  }
  stopifnot(!is.na(z$input_md5), identical(z$id, id), z$n > 0L,
            profile == "applications" || z$n == spec$n,
            identical(dim(z$A), c(z$n, z$n)), z$which == spec$which, z$seed == seed,
            all(is.finite(entries)), all(is.finite(z$ref)), is.finite(z$normA), z$normA > 0,
            z$k == length(z$ref), z$k == spec$k || (z$general && z$k == spec$k + 1L))
  z
}

case_file <- function(id) {
  if (profile == "applications") paste0("applications-", id, ".rds") else
    paste0("draw-", sample_id, "-", id, ".rds")
}

run_suite <- function() {
  candidate <- unname(tools::md5sum(getLoadedDLLs()[["eigencore"]][["path"]]))
  stopifnot(!is.na(candidate))
  for (id in names(cases)) {
    if (length(only) && !id %in% only) next
    # Form the inputs once across BLAS implementations. In particular,
    # rounding in crossprod() and QR can otherwise change the matrix.
    input <- case_file(id)
    if (nzchar(load_inputs)) {
      z <- read_case(id)
      cat("Loaded", input, z$input_md5, "\n")
    } else {
      cat("Building", id, "\n")
      z <- make_case(id, cases[[id]])
      if (nzchar(save_inputs)) {
        file <- file.path(save_inputs, input)
        saveRDS(z, file, compress = FALSE)
        cat("Saved", input, unname(tools::md5sum(file)), "\n")
        next
      }
    }
    methods <- engines
    if (z$general) methods <- setdiff(methods, "PRIMME")
    if ("RSpectra" %in% engines && !id %in% c("path", "grid", "fem")) {
      methods <- c(methods, "RSpectra.wide")
    }
    # Give RSpectra additional subspace widths on the three optimization
    # families. Compare nonsymmetric solves at a tighter tolerance too,
    # since a converged Ritz set can miss the leading pair.
    # Draw 18 compares all four subspace widths at each rank from 6 to 12.
    extended <- settings == "extended" && id != "stress" &&
      (z$general || z$k == 1L || z$k >= 12L || sample_id == 18L)
    if (extended && "RSpectra" %in% engines) {
      methods <- c(methods, "RSpectra.narrow", "RSpectra.mid")
    }
    if ((both || (extended && z$general)) && "RSpectra" %in% engines) {
      methods <- c(methods, "RSpectra.tight", "RSpectra.tight.wide")
    }
    if (id == "fem" && "PRIMME" %in% engines) methods <- c(methods, "PRIMME.tight")
    if (id %in% c("path", "grid", "interior", "fem") && "PRIMME" %in% engines) {
      methods <- c(methods, "PRIMME.prec", "PRIMME.prec.tight")
    }
    if (graph_case(id) && "PRIMME" %in% engines) {
      methods <- c(methods, "PRIMME.block", "PRIMME.block.shift")
    }
    if ((id %in% c("path", "grid", "fem", "county_walk") || graph_case(id)) &&
        "RSpectra" %in% engines) {
      methods <- c(methods, "RSpectra.shift", "RSpectra.shift.wide")
      if (extended && graph_case(id)) {
        methods <- c(methods, "RSpectra.shift.224", "RSpectra.shift.36", "RSpectra.shift.48")
      }
    }
    if (settings == "window") {
      stopifnot(z$general, all(c("eigencore", "RSpectra") %in% engines))
      methods <- c("eigencore", "RSpectra.plus4", "RSpectra.plus8", "RSpectra.plus12")
    }
    if (!length(methods)) next
    # Each method gets a warm-up on this exact input. Rotate order, use the
    # same solve seed in each matched round, retain failures in the CSV.
    for (i in 0:reps) {
      for (engine in methods[(seq_along(methods) + i - 1L) %% length(methods) + 1L]) {
        r <- measure(z, engine, z$seed + 10000L + i, i)
        if (i == 0L) next
        r$planned_methods <- paste(methods, collapse = "|")
        r$candidate_binary <- candidate
        if (nzchar(load_inputs)) r$input_md5 <- z$input_md5
        cat(sprintf("  %s %d %s %.2f ms valid=%s err=%.2g residual=%.2g %s\n",
                    id, i, engine, r$elapsed_ms, r$valid, r$set_error,
                    r$max_residual, substr(r$diagnostic, 1, 100)))
        append <- file.exists(out)
        write.table(r, file = out, sep = ",", row.names = FALSE, append = append,
                    col.names = !append, qmethod = "double")
        flush.console()
      }
    }
  }
  print(sessionInfo())
  print(Sys.getenv(threads))
}

if (sys.nframe() == 0L) run_suite()

#!/usr/bin/env Rscript
# From the project root, with the thread limits and process clock used by
# run-eigen-2.0.sh. Generate inputs once, then share them across all builds.
# Rscript benchmarks/bench-dense-restart.R generate NEW_INPUT_DIR
# Rscript benchmarks/bench-dense-restart.R compare OLD_LIB NEW_LIB INPUT_DIR OUT.csv
source("benchmarks/compare-eigen-builds.R")

# These are new draws, separate from the numbered panels in bench-eigen-2.0.R.
# The ranks change when necessary to include both members of a conjugate pair.
generate <- function(out) {
  stopifnot(dir.create(out, showWarnings = FALSE))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  sizes <- c(1119L, 1210L, 1382L, 1472L, 1591L, 1737L, 1909L, 2024L)
  meta <- vector("list", 24L)
  for (j in seq_along(meta)) {
    d <- 1000L + j
    n <- sizes[1L + (j - 1L) %% 8L]
    k <- c(4L, 7L, 10L)[1L + (j - 1L) %% 3L]
    seed <- 52198121L + 251L * j
    set.seed(seed)
    A <- matrix(rnorm(n * n) / sqrt(n), n)
    style <- c("normal entries", "bounded entries", "diagonally scaled")[
      1L + (j - 1L + (j - 1L) %/% 8L) %% 3L]
    if (style == "bounded entries") A <- matrix(runif(n * n, -sqrt(3 / n), sqrt(3 / n)), n)
    if (style == "diagonally scaled") {
      v <- exp(runif(n, -.55, .55))
      A <- sweep(v * A, 2, v, "/")
    }
    full <- eigen(A, symmetric = FALSE, only.values = TRUE)$values
    vals <- full[order(Mod(full), decreasing = TRUE)]
    if (abs(Mod(vals[k]) - Mod(vals[k + 1L])) < 1e-10) k <- k + 1L
    gap <- (Mod(vals[k]) - Mod(vals[k + 1L])) / Mod(vals[1L])
    stopifnot(gap > 0, all(is.finite(vals)))
    z <- list(id = "dense_mod", family = "general", style = style, n = n, k = k,
              which = "LM", seed = seed, A = A, ref = vals[seq_len(k)], reference = "LAPACK",
              general = TRUE, normA = norm(A, "I"), normB = 1)
    path <- file.path(out, sprintf("confirm-%04d.rds", d))
    saveRDS(z, path, compress = FALSE)
    meta[[j]] <- data.frame(stage = "confirm", d, n, k, seed, style, gap,
                            md5 = unname(tools::md5sum(path)))
  }
  write.csv(do.call(rbind, meta), file.path(out, "inputs.csv"), row.names = FALSE)
  print(sessionInfo())
}

load_dense <- function(directory, item) {
  path <- file.path(directory, sprintf("confirm-%04d.rds", item$d))
  z <- readRDS(path)
  md5 <- unname(tools::md5sum(path))
  stopifnot(md5 == item$md5, z$style == item$style, z$n == item$n, z$k == item$k,
            z$seed == item$seed, z$which == "LM", z$id == "dense_mod", z$general,
            identical(dim(z$A), rep(z$n, 2L)), length(z$ref) == z$k,
            all(is.finite(z$A)), all(is.finite(z$ref)), z$normA == norm(z$A, "I"))
  suite$size_study <- TRUE
  suite$settings <- "extended"
  assign("problem", z, envir = globalenv())
  md5
}

measure_dense <- function(i, engine) {
  suite$measure(problem, engine, problem$seed + 10000L + i, i)
}

compare <- function(libs, inputs, out) {
  stopifnot(!file.exists(out))
  libs <- normalizePath(libs, mustWork = TRUE)
  inputs <- normalizePath(inputs, mustWork = TRUE)
  specs <- read.csv(file.path(inputs, "inputs.csv"), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(libs), identical(specs$d, 1001:1024), all(specs$stage == "confirm"),
            !anyDuplicated(specs$md5), all(specs$seed == 52198121L + 251L * seq_len(24L)))
  script <- normalizePath("benchmarks/bench-eigen-2.0.R", mustWork = TRUE)
  methods <- c("previous", "eigencore", "RSpectra", "RSpectra.wide",
               "RSpectra.narrow", "RSpectra.mid", "RSpectra.tight", "RSpectra.tight.wide")
  reps <- length(methods)
  cl <- parallel::makePSOCKcluster(2L, master = "127.0.0.1",
                                   setup_strategy = "sequential", timeout = 600)
  on.exit(parallel::stopCluster(cl))
  ask <- function(j, fn, ...) parallel::clusterCall(cl[j], fn, ...)[[1L]]
  meta <- lapply(1:2, function(j) ask(j, setup_worker, libs[j], script, 0L, reps))
  print(meta)
  shared <- c("R", "blas", "Matrix")
  binaries <- vapply(meta, function(x) x$binary, "")
  stopifnot(identical(meta[[1L]][shared], meta[[2L]][shared]),
            !anyNA(binaries), !anyDuplicated(binaries))
  for (pos in seq_len(nrow(specs))) {
    item <- specs[pos, ]
    hashes <- vapply(1:2, function(j) ask(j, load_dense, inputs, item), "")
    stopifnot(all(hashes == item$md5))
    # The workers isolate DLLs. Wait for each solve before starting another.
    # One warm-up per method, then each setting occupies every position once.
    for (i in 0:reps) {
      order <- methods[1L + (seq_along(methods) + i + pos - 2L) %% reps]
      for (method in order) {
        old <- method == "previous"
        worker <- if (old) 1L else 2L
        row <- ask(worker, measure_dense, i, if (old) "eigencore" else method)
        if (!i) next
        row$profile <- "dense_restart"
        row$sample_id <- item$d
        row$engine <- method
        row$position <- match(method, order)
        row$binary <- binaries[worker]
        row$input_md5 <- hashes[worker]
        row$planned_methods <- paste(methods, collapse = "|")
        append <- file.exists(out)
        write.table(row, out, sep = ",", append = append, row.names = FALSE,
                    col.names = !append, qmethod = "double")
      }
    }
    cat(item$d, item$n, item$k, item$md5, "\n")
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (length(args) == 2L && args[1L] == "generate") {
    generate(args[2L])
  } else if (length(args) == 5L && args[1L] == "compare") {
    compare(args[2:3], args[4L], args[5L])
  } else stop("Expected generate INPUTS or compare OLD_LIB NEW_LIB INPUTS OUT.csv")
}

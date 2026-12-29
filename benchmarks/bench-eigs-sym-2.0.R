#!/usr/bin/env Rscript
# The eigs_sym interface on the same dense inputs as the full comparison.
# Run from the repository root with the process clock and one BLAS thread.
# Arguments: prior library, candidate library, inputs, new CSV, draw.
source("benchmarks/compare-eigen-builds.R")

setup_interface <- function(lib, script, sample_id, init, pkg) {
  meta <- init(lib, script, sample_id, 6L)
  # Keep the regular timing, seed, external audit and certification checks.
  # Both eigs_sym implementations receive exactly the same arguments.
  suite$size_study <- TRUE
  suite$solve_one <- function(z, engine) {
    solve_sym <- if (engine == "eigencore") eigencore::eigs_sym else RSpectra::eigs_sym
    solve_sym(z$input, z$k, which = z$which, opts = list(tol = 1e-8), lower = z$lower)
  }
  suite$work <- function(obj) obj$diagnostics$work
  audit <- suite$audit
  suite$audit <- function(z, result) {
    if (!is.null(result$diagnostics$plan)) {
      stopifnot(identical(result$diagnostics$plan$problem$A$metadata$source, z$A))
    }
    audit(z, result)
  }
  # The three worker functions share this updated environment.
  assign("suite", suite, envir = globalenv())
  meta$binary <- unname(tools::md5sum(getLoadedDLLs()[[pkg]][["path"]]))
  meta
}

prepare_triangle <- function(id, directory, layout) {
  z <- suite$read_case(id, directory)
  stopifnot(!z$general, z$k == 1L, is.double(z$A), identical(z$A, t(z$A)))
  z$input <- z$A
  z$lower <- layout != "upper"
  if (layout == "lower") z$input[upper.tri(z$input)] <- 0
  if (layout == "upper") z$input[lower.tri(z$input)] <- 0
  assign("problem", z, envir = globalenv())
  c(z$input_md5, eigencore:::stable_raw_hash(z$input))
}

measure_interface <- function(engine, rep) {
  suite$measure(problem, engine, problem$seed + 10000L + rep, rep)
}

run_interface <- function(args) {
  stopifnot(length(args) == 5L, !file.exists(args[4]))
  dirs <- normalizePath(args[1:3], mustWork = TRUE)
  ids <- c("cov_small", "cov_mid", "cov_large", "indefinite", "lower", "decay")
  methods <- c("previous", "eigencore", "RSpectra")
  packages <- c("eigencore", "eigencore", "RSpectra")
  # Each method runs first, middle and last twice. Include both orders
  # for its two neighbors. Warm up once per method and layout.
  orders <- list(1:3, 1:3, c(2, 3, 1), c(3, 1, 2), 3:1, c(1, 3, 2), c(2, 1, 3))
  cl <- parallel::makePSOCKcluster(3L, master = "127.0.0.1",
                                   setup_strategy = "sequential", timeout = 600)
  on.exit(parallel::stopCluster(cl))
  ask <- function(j, fn, ...) parallel::clusterCall(cl[j], fn, ...)[[1L]]
  script <- normalizePath("benchmarks/bench-eigen-2.0.R", mustWork = TRUE)
  meta <- lapply(1:3, function(j) ask(j, setup_interface, dirs[min(j, 2L)], script,
                                     args[5], setup_worker, packages[j]))
  print(meta)
  keys <- c("R", "blas", "Matrix", "cases")
  stopifnot(all(ids %in% meta[[1]]$cases), identical(meta[[1]][keys], meta[[2]][keys]),
            identical(meta[[2]][keys], meta[[3]][keys]))
  binaries <- vapply(meta, function(m) m$binary, "")
  stopifnot(!anyNA(binaries), !anyDuplicated(binaries))
  for (id in ids) for (layout in c("full", "lower", "upper")) {
    hashes <- vapply(1:3, function(j) ask(j, prepare_triangle, id, dirs[3], layout), c("", ""))
    stopifnot(!anyNA(hashes), all(hashes == hashes[, 1]))
    for (i in 0:6) for (j in orders[[i + 1L]]) {
      row <- ask(j, measure_interface, packages[j], i)
      if (!i) next
      row$engine <- methods[j]
      row$binary <- binaries[j]
      row$input_md5 <- hashes[1, 1]
      row$triangle_hash <- hashes[2, 1]
      row$layout <- layout
      append <- file.exists(args[4])
      write.table(row, file = args[4], sep = ",", append = append,
                  row.names = FALSE, col.names = !append, qmethod = "double")
    }
    cat(id, layout, "complete\n")
  }
}

if (sys.nframe() == 0L) run_interface(commandArgs(TRUE))

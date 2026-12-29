#!/usr/bin/env Rscript
# From the repository root, supply two distinct native 2.0 builds, a frozen
# input directory, a new CSV, a sample number or "applications", and an even repeat count.
# Optional remaining arguments are case names. Only one worker solves at a time.
setup_worker <- function(lib, script, sample_id, reps) {
  .libPaths(c(lib, .libPaths()))
  h <- new.env()
  h$commandArgs <- function(...) {
    selection <- if (sample_id == "applications") "--profile=applications" else
      c("--profile=focus", paste0("--sample=", sample_id))
    c(selection, "--engines=eigencore", "--sides=right", paste0("--reps=", reps),
      paste0("--out=", tempfile()))
  }
  sys.source(script, envir = h)
  stopifnot(packageVersion("eigencore") == "2.0.0",
            normalizePath(find.package("eigencore")) == file.path(lib, "eigencore"))
  assign("suite", h, envir = globalenv())
  list(library = lib, R = R.version.string, blas = sessionInfo()$BLAS,
       Matrix = as.character(packageVersion("Matrix")), cases = names(h$cases),
       binary = unname(tools::md5sum(getLoadedDLLs()[["eigencore"]][["path"]])))
}

receive_case <- function(id, directory) {
  z <- suite$read_case(id, directory)
  assign("problem", z, envir = globalenv())
  z$input_md5
}

solve_case <- function(i) {
  suite$measure(problem, "eigencore", problem$seed + 10000L + i, i)
}

main <- function(args) {
  stopifnot(length(args) >= 6L, !file.exists(args[4]))
  paths <- normalizePath(args[1:3], mustWork = TRUE)
  out <- args[4]
  sample_id <- args[5]
  reps <- as.integer(args[6])
  stopifnot(paths[1] != paths[2], reps > 0L, reps %% 2L == 0L)
  script <- normalizePath("benchmarks/bench-eigen-2.0.R", mustWork = TRUE)
  cl <- parallel::makePSOCKcluster(2L, master = "127.0.0.1",
                                   setup_strategy = "sequential", timeout = 600)
  on.exit(parallel::stopCluster(cl))
  ask <- function(j, fn, ...) parallel::clusterCall(cl[j], fn, ...)[[1L]]
  builds <- c("upstream", "eigencore")
  meta <- lapply(1:2, function(j) ask(j, setup_worker, paths[j], script, sample_id, reps))
  print(meta)
  shared <- c("R", "blas", "Matrix", "cases")
  stopifnot(identical(meta[[1]][shared], meta[[2]][shared]))
  binaries <- vapply(meta, function(x) x$binary, character(1))
  if (anyNA(binaries) || anyDuplicated(binaries)) {
    stop("Expected two distinct native binaries. Reinstall both packages with --preclean.")
  }
  ids <- meta[[1]]$cases
  if (length(args) > 6L) {
    requested <- args[-(1:6)]
    stopifnot(all(requested %in% ids))
    ids <- intersect(ids, requested)
  }
  for (pos in seq_along(ids)) {
    id <- ids[pos]
    hashes <- vapply(1:2, function(j) ask(j, receive_case, id, paths[3]), "")
    stopifnot(!anyNA(hashes), hashes[1] == hashes[2])
    for (i in 0:reps) {
      order <- if ((i + pos) %% 2L == 0L) 1:2 else 2:1
      for (j in order) {
        row <- ask(j, solve_case, i)
        row$engine <- builds[j]
        row$binary <- meta[[j]]$binary
        row$first <- j == order[1]
        row$input_md5 <- hashes[j]
        row$planned_methods <- paste(builds, collapse = "|")
        cat(id, i, row$engine, round(row$elapsed_ms, 2), row$valid,
            row$completeness, row$diagnostic, "\n")
        if (i == 0L) next
        append <- file.exists(out)
        write.table(row, file = out, sep = ",", append = append,
                    row.names = FALSE, col.names = !append, qmethod = "double")
      }
    }
  }
}

if (sys.nframe() == 0L) main(commandArgs(TRUE))

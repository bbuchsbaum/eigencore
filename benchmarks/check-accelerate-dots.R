# Run from the source root with an installed package, e.g.
# Rscript --vanilla benchmarks/check-accelerate-dots.R [--suite]
# Private test processes on Apple Silicon, with the CRAN R 4.5 to 4.7 ABI.
# Its temporary BLAS re-exports Accelerate and adapts two complex functions.
# Leave the framework, the installed package and parent environment untouched.
args <- commandArgs(TRUE)
if (!identical(Sys.info()[["sysname"]], "Darwin") ||
    !identical(R.version$arch, "aarch64") ||
    getRversion() < "4.5" || getRversion() >= "4.8") {
  stop("This diagnostic requires macOS arm64 and R 4.5 to 4.7.")
}
if (!identical(Sys.getenv("EIGENCORE_DOT_CHILD"), "yes")) {
  stopifnot(!length(args) || identical(args, "--suite"))
  directory <- tempfile("accelerate-")
  stopifnot(dir.create(directory))
  directory <- normalizePath(directory, mustWork = TRUE)
  lib <- file.path(directory, "libRblas.dylib")
  status <- system2("clang", c(
    "-std=c11 -O2 -Wall -Wextra -Werror -dynamiclib",
    "-install_name", shQuote(lib), "-Wl,-reexport_framework,Accelerate",
    "benchmarks/accelerate-dots.c", "-o", shQuote(lib)
  ))
  stopifnot(status == 0L)
  # A child started through bin/R can drop DYLD_LIBRARY_PATH on macOS.
  # Give the tests a private R home so every such launch sets the same path.
  home <- file.path(directory, "R")
  bin <- file.path(home, "bin")
  stopifnot(dir.create(bin, recursive = TRUE))
  dirs <- c("etc", "lib", "library", "modules", "include", "doc", "share")
  executables <- setdiff(list.files(R.home("bin")), "R")
  stopifnot(all(file.symlink(file.path(R.home(), dirs), file.path(home, dirs))),
            all(file.symlink(file.path(R.home("bin"), executables),
                             file.path(bin, executables))))
  shell <- readLines(file.path(R.home("bin"), "R"))
  set_home <- grep("^R_HOME_DIR=", shell)
  start <- grep('  exec "${R_binary}"', shell, fixed = TRUE)
  stopifnot(length(set_home) == 1L, length(start) == 1L)
  shell[set_home] <- paste0("R_HOME_DIR=", shQuote(home))
  paths <- paste(directory, R.home("lib"), sep = ":")
  shell <- append(shell, paste0("  export DYLD_LIBRARY_PATH=", shQuote(paths)),
                  after = start - 1L)
  launcher <- file.path(bin, "R")
  writeLines(shell, launcher)
  Sys.chmod(launcher, "0700")
  status <- system2(launcher,
    c("--vanilla --no-echo -f benchmarks/check-accelerate-dots.R --args", args),
    # Rscript consults RHOME and R itself uses R_HOME.
    env = c(paste0(c("R_HOME=", "RHOME="), shQuote(home)),
            "EIGENCORE_DOT_CHILD=yes",
            paste0("EIGENCORE_DOT_LIB=", shQuote(lib)),
            "VECLIB_MAXIMUM_THREADS=1", "OMP_NUM_THREADS=1"))
  quit(status = status)
}

# Prove that LAPACK uses the adapter. Inspect the counts before loading
# eigencore, since even a base R call can fail with an incompatible BLAS.
stopifnot(grepl("Accelerate.framework", sessionInfo()$BLAS, fixed = TRUE),
          endsWith(sessionInfo()$LAPACK, "libRlapack.dylib"),
          !"eigencore" %in% loadedNamespaces())
lib <- Sys.getenv("EIGENCORE_DOT_LIB")
stopifnot(startsWith(Sys.getenv("DYLD_LIBRARY_PATH"), paste0(dirname(lib), ":")))
dll <- dyn.load(lib)
sym <- getNativeSymbolInfo("eigencore_dot_counts", dll)
counts <- function() unlist(.C(sym, zdotc = double(1L), zdotu = double(1L)))
before <- counts()
A <- matrix(c(1, 1i, -1i, 2), 2L)
expected <- (3 + c(1, -1) * sqrt(5)) / 2
fit <- eigen(A, symmetric = TRUE)
stopifnot(max(abs(fit$values - expected)) < 1e-12,
          counts()[["zdotc"]] > before[["zdotc"]])
library(eigencore)
fit <- eigs_sym(A, 2L, which = "LA", tol = 1e-10)
stopifnot(isTRUE(fit$certificate$passed), max(abs(fit$values - expected)) < 1e-12)
cat(R.version.string, find.package("eigencore"), sessionInfo()$BLAS,
    sessionInfo()$LAPACK, sep = "\n")
print(counts() - before)
if (identical(args, "--suite")) {
  if (requireNamespace("callr", quietly = TRUE)) {
    child <- callr::r(function() c(R.home(), Sys.getenv("DYLD_LIBRARY_PATH"),
                                   sessionInfo()$BLAS, sessionInfo()$LAPACK))
    stopifnot(identical(child, c(R.home(), Sys.getenv("DYLD_LIBRARY_PATH"),
                                 sessionInfo()$BLAS, sessionInfo()$LAPACK)))
    cat("Child R home, search path, BLAS and LAPACK match.\n")
  }
  result <- testthat::test_dir("tests/testthat", load_package = "installed",
                               package = "eigencore", reporter = "summary",
                               stop_on_failure = TRUE)
  report <- as.data.frame(result)
  print(colSums(report[c("passed", "failed", "warning", "skipped", "error")]))
}

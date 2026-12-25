# Run with R_LIBS pointing at the installed candidate. The separate
# identity, norm and one-norm calls are the reference for the joint pass.
suppressPackageStartupMessages(library(eigencore))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]),
          dirname(find.package("eigencore")) == normalizePath(Sys.getenv("R_LIBS")))
cat(find.package("eigencore"), sessionInfo()$BLAS, "\n")
set.seed(8319312L)
scan <- function(x, A) .Call("eigencore_dense_identity", x, A, PACKAGE = "eigencore")
exact <- function(x, A) .Call("eigencore_dense_exact_identity", x, A, PACKAGE = "eigencore")
hash <- eigencore:::stable_raw_hash
same <- function(x, y) identical(x, y, num.eq = FALSE, single.NA = FALSE)

run <- function(n) {
  A <- matrix(rnorm(n * n), n)
  dimnames(A) <- list(NULL, as.character(seq_len(n)))
  attr(A, "labels") <- list("record", 1:3)
  i <- seq_len(n)
  A[, 1L] <- rep_len(c(0, -0), n)
  A[, 2L] <- rep_len(c(0, 2^-1074, -2^-1074), n)
  A[, 3L] <- A[, 3L] * 2^-500
  A[, 4L] <- A[, 4L] * 2^460
  A[cbind(i, n + 1L - i)] <- -0
  if (n %% 2L == 0L) A <- A + t(A)
  norms <- eigencore:::col_norms(A)
  one <- .Call("eigencore_dense_one_norm", A, PACKAGE = "eigencore")
  d <- character(4L)
  for (j in 0:3) {
    x <- list(numeric(j), list(A = A), after = c(NA_real_, NaN, -0, Inf, -Inf, pi))
    z <- scan(x, A)
    eager <- exact(x, A)
    if (n %% 2L == 0L) {
      stopifnot(same(eager, z))
    } else {
      stopifnot(identical(eager, eigencore:::dense_finite_symmetric(A)))
    }
    d[j + 1L] <- z[[1L]]
    stopifnot(identical(z[[1L]], hash(x)), same(z[[2L]], norms), same(z[[3L]], one))
  }
  stopifnot(!anyDuplicated(d))
  op <- as_operator(A)
  id <- operator_identity(op)
  plan <- plan_solver(eigen_problem(op), k = 1L)
  stopifnot(identical(id$revision, hash(eigencore:::builtin_operator_identity_payload(op))),
            same(eigencore:::two_norm_structural_bound(op)$value, max(norms)),
            identical(operator_identity(plan)$A, id))
  if (n >= 512L) {
    # Make the first pair conclusive despite the large fourth column.
    # In the second case a late diagonal entry changes the global scale.
    B <- A
    B[1L, 2L] <- 0
    B[2L, 1L] <- 2^460
    for (late in c(1, 2^500)) {
      B[n, n] <- late
      prepared <- eigencore:::eigen_plan_source(B)
      ref <- as_operator(B)
      stopifnot(identical(prepared$structure, ref$structure),
                identical(operator_identity(prepared), operator_identity(ref)),
                identical(eigencore:::dense_exact_symmetric_flag(prepared),
                          eigencore:::dense_exact_symmetric_flag(ref)),
                same(eigencore:::two_norm_structural_bound(prepared)$value,
                     eigencore:::two_norm_structural_bound(ref)$value))
    }
  }
  # Exercise the complete fallback, including nonfinite entries occurring
  # after a long prefix of perfectly usable columns.
  bad <- c(.Machine$double.xmax, NA_real_, NaN, Inf, -Inf)
  special <- character(length(bad))
  for (j in seq_along(bad)) {
    A[n + 1L - j, n] <- bad[j]
    x <- list(numeric(j), A, "end")
    z <- scan(x, A)
    stopifnot(identical(exact(x, A), eigencore:::dense_finite_symmetric(A)))
    special[j] <- z[[1L]]
    stopifnot(identical(z, list(hash(x), NULL, NULL)))
    A[n + 1L - j, n] <- -0
  }
  data.frame(n, revision = id$revision, prefix = paste(d, collapse = " "),
             exceptional = paste(special, collapse = " "), norm_digest = hash(norms),
             one_digest = hash(one))
}

widths <- c(8:32, 119:137, 245:270, 511:640, 767:769, 819L, 1023:1025,
            1535:1537, 1939L, 2047:2049, 2299L, 3073L)
for (n in widths) {
  write.table(run(n), args[1L], append = file.exists(args[1L]), sep = ",",
              col.names = !file.exists(args[1L]), row.names = FALSE)
}
cat(length(widths), "matrices,", 4L * length(widths), "joint scans and",
    5L * length(widths), "exceptional scans passed\n")

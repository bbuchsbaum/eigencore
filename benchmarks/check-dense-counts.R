#!/usr/bin/env Rscript
# Recheck the analytic spectra used in the single-vector comparisons.
# Run separately from timing, from the repository root, with R_LIBS set.
# Usage: Rscript benchmarks/check-dense-counts.R INPUTS STUDY BUILD OUTPUT.csv
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L, dir.exists(args[1]), !file.exists(args[4]))
draws <- switch(args[2], decay = 43:48, concentrated = 51:56,
                `power-repeat` = 67:72, stop("Unknown study"))
reps <- switch(args[3], previous = 6L, candidate = 7L, stop("Unknown build"))
stopifnot(normalizePath(find.package("eigencore")) ==
          file.path(normalizePath(Sys.getenv("R_LIBS")), "eigencore"))

check_one <- function(suite, z, d, rep) {
  seed <- z$seed + 10000L + rep
  set.seed(seed)
  fit <- suite$solve_one(z, "eigencore")
  audit <- suite$audit(z, fit)
  cert <- fit$certificate
  ev <- cert$completeness
  trial <- fit$restart$edge_trial
  aux <- ev$interior
  theta <- fit$values[[1L]]
  # The exact spectral norm is one. Check the residual and target
  # independently of the solver's backward error and count.
  v <- fit$vectors
  r <- sqrt(sum((z$A %*% v - theta * v)^2) / sum(v^2))
  err <- abs(theta - d[1L])
  stopifnot(isTRUE(cert$passed), audit[["valid"]] == 1L,
            r <= (1 + abs(theta)) * 1e-8, err <= 1e-8)
  preference <- function(x) switch(z$which, LA = -x, SA = x, LM = -abs(x))
  separated <- identical(ev$proof, "frobenius_separation")
  used <- length(aux$values)
  if (separated) {
    stopifnot(sum(preference(d) < ev$threshold_upper) == 1L,
              abs(theta - d[1L]) <= ev$rho, ev$count_upper == 1L)
  }
  if (used) {
    # Check coverage against every known root, including the opposite end.
    hit <- sweep(abs(outer(d, aux$values, "-")), 2L, aux$rho, "<=")
    stopifnot(separated, !trial$factored, trial$accepted,
              used <= if (args[3] == "previous") 4L else 8L,
              trial$residual_checks > used, all(colSums(hit) > 0L),
              fit$operator_columns == trial$steps + trial$residual_checks + trial$probe_columns,
              all(rowSums(hit) <= 1L), !any(hit[1L, ]),
              all(preference(aux$values) - aux$rho > ev$threshold_upper))
    intervals <- order(aux$values)
    hi <- (aux$values + aux$rho)[intervals]
    lo <- (aux$values - aux$rho)[intervals]
    stopifnot(all(hi[-used] < lo[-1L]))
  }
  data.frame(sample = suite$sample_id, case = z$id, n = z$n, target = z$which,
             build = args[3], rep = rep, seed = seed, input_md5 = z$input_md5,
             binary = unname(tools::md5sum(getLoadedDLLs()[["eigencore"]][["path"]])),
             residual = r, error = err, certified = cert$passed,
             status = cert$target_completeness, separated = separated,
             measured = length(trial$interior_values), used = used,
             factors = trial$factorizations, steps = trial$steps,
             checks = trial$residual_checks, products = fit$matvecs,
             columns = fit$operator_columns)
}

rows <- list()
for (draw in draws) {
  h <- new.env()
  h$commandArgs <- function(...) c("--profile=focus", paste0("--sample=", draw),
                                  paste0("--out=", tempfile()))
  sys.source("benchmarks/bench-eigen-2.0.R", envir = h)
  for (id in names(h$cases)) {
    z <- h$read_case(id, args[1])
    rate <- as.numeric(sub("^(power|mixed)", "", id)) / 100
    d <- z$sign * seq_len(z$n)^(-rate)
    if (startsWith(id, "mixed")) d <- d * (-1)^(seq_along(d) - 1L)
    stopifnot(isSymmetric(z$A, tol = 0), abs(sum(diag(z$A)) - sum(d)) < 1e-9,
              abs(sum(z$A^2) - sum(d^2)) < 1e-10, z$ref == d[1L])
    for (r in seq_len(reps)) rows[[length(rows) + 1L]] <- check_one(h, z, d, r)
  }
}
out <- do.call(rbind, rows)
write.csv(out, args[4], row.names = FALSE)
print(with(out, table(case, used)))

# A polynomial can increase separation at an exterior edge, trading cheap
# sparse products for fewer orthogonalizations and Schur solves. Use it
# only as a bounded trial for an unconstrained, right-only automatic solve.
# block_triangular_candidate() has already excluded explicit controls.
sparse_arnoldi_filter <- function(problem, k, execution) {
  op <- problem$A
  n <- op$dim[[1L]]
  A <- op$metadata$matrix
  kind <- problem$target$kind
  if (!identical(execution$left_vectors, "none") || !isTRUE(execution$vectors) ||
      n < 512L || n > 4096L || k < 3L || k > 12L || !inherits(A, "dgCMatrix") ||
      !kind %in% c("largest_magnitude", "largest_real", "smallest_real") ||
      length(A@x) < 3 * n || length(A@x) > 12 * n) return(NULL)
  if (nonsym_probe_overridden()) return(NULL)
  rms <- op$metadata$frobenius_norm / sqrt(n)
  if (length(rms) != 1L || !is.finite(rms) || rms < 1e-100 || rms > 1e100 ||
      !isTRUE(max(op$metadata$column_sum_squares) <= (4 * rms)^2)) return(NULL)
  # An odd power distinguishes opposite real roots. The real-part
  # heuristic approximates exp(+/- t A). A longer Taylor series permits
  # a steeper filter and fewer restarts on a broad real edge. Neither
  # transform determines multiplicity or ordering in the original spectrum.
  taylor <- kind != "largest_magnitude"
  # A power can place many arguments in the same angular sector.
  # A quarter of the space can be retained as a guard band. Leave
  # room to expand again at high rank, even after keeping that band.
  width <- if (taylor) 32L else if (k >= 7L) max(36L, 4L * (k - 1L)) else 28L
  list(polynomial = if (taylor) "taylor" else "power",
       degree = if (taylor) 16L else 13L, width = width, cycles = 8L,
       scale = switch(kind, largest_real = 11, smallest_real = -11, 1) / rms)
}

# A wider retained window usually needs more separation. Allow half
# the matrix order in cheap starting products, rounded to complete
# four-column groups. A fast primary trial can take the shorter start.
sparse_magnitude_start_steps <- function(n, k, quick = FALSE) {
  if (k >= 7L && !quick) return(as.integer(4 * ceiling(n / 8)))
  if (n <= 1024L) 144L else 384L
}

# For the trial basis X, decompose A X = X T + Q R. Minimizing
# ||[T - lambda I; R] y|| gives the refined vector X y for the original
# matrix. The extracted residual is always measured anew on A.
sparse_arnoldi_trial_space <- function(op, start, k, filter, tol) {
  At <- native_arnoldi_kernel_transpose(native_arnoldi_kernel(op), remember = TRUE)
  # The transformed residual only stops trial-space construction.
  # Enforce the requested tolerance on A, including on aliased roots.
  cycle <- .Call(
    eigencore_arnoldi_ks_filter, At@i, At@p, At@x, At@Dim, filter$scale,
    start, k, filter$width, filter$degree, filter$polynomial == "taylor",
    max(100 * .Machine$double.eps, tol), filter$cycles
  )
  m <- cycle$iterations
  cycle$schur_values <- NULL
  cycle$residual_estimates <- NULL
  cycle$matvecs <- cycle$matvecs * filter$degree + m
  cycle$native_workspace_bytes <- cycle$native_workspace_bytes + 8 * (nrow(cycle$V) + length(At@x))
  cycle
}

# A filtered solve is accepted only with the ordinary residual certificate
# and a clean, independent, unfiltered complement search. If either test
# fails, restart the original algorithm from the same random vector.
sparse_arnoldi_search <- function(plan, op, k, target, tol, ordinary) {
  filter <- plan$controls$polynomial_trial
  start <- stats::rnorm(op$dim[[1L]])
  start <- start / sqrt(sum(start^2))
  trial <- native_arnoldi_general(
    op, k, target, tol, maxit = filter$width, max_restarts = 0L,
    extraction = "refined_ritz", krylov_schur_maxit = filter$cycles,
    start = start, filter = filter
  )
  history <- trial$restart$attempt_history
  if (isTRUE(history$krylov_schur_converged) && isTRUE(trial$certificate$passed)) {
    trial_plan <- plan
    if (!is.null(plan$controls$complement_power) && 2L * trial$iterations < filter$cycles) {
      trial_plan$controls$complement_power <- sparse_magnitude_start_steps(
        op$dim[[1L]], k, quick = TRUE)
    }
    trial <- nonsym_completeness_after_arnoldi(op, trial, k, target, tol, TRUE, trial_plan)
  }
  status <- trial$certificate$target_completeness %||% "not_checked"
  accepted <- isTRUE(trial$certificate$passed) && identical(status, "probed")
  probe <- trial$certificate$completeness
  record <- c(filter, list(
    accepted = accepted, target_completeness = status,
    filtered_products = (history$matvecs - history$retained_subspace) %/% filter$degree,
    projection_columns = history$retained_subspace,
    probe_columns = probe$operator_columns %||% 0L,
    probe_block_calls = probe$operator_block_calls %||% 0L,
    merge_certifications = probe$merge_certifications %||% 0L,
    matvecs = trial$matvecs, iterations = trial$iterations,
    attempt = history
  ))
  if (accepted) {
    iter <- trial
    attempts <- 1L
  } else {
    iter <- ordinary(start)
    attempts <- 1L + nrow(iter$restart$attempt_history)
    iter$matvecs <- iter$matvecs + trial$matvecs
    iter$iterations <- iter$iterations + trial$iterations
    iter$restart$stage_seconds <- iter$restart$stage_seconds + trial$restart$stage_seconds
    iter$restart$krylov_schur_stage_seconds <- iter$restart$krylov_schur_stage_seconds +
      trial$restart$krylov_schur_stage_seconds
    for (name in c("native_workspace_bytes", "krylov_schur_restarts",
                   "reorthogonalization_passes")) {
      iter$restart[[name]] <- iter$restart[[name]] + trial$restart[[name]]
    }
  }
  # Legacy matvecs include merge checks but exclude the initial
  # residual block of each attempt. Separate both in the typed record.
  merges <- record$merge_certifications
  saved <- record$projection_columns - 1L +
    (record$probe_columns - record$probe_block_calls)
  if (!accepted) {
    extra <- iter$certificate$completeness
    merges <- merges + (extra$merge_certifications %||% 0L)
    saved <- saved + (extra$operator_columns %||% 0L) - (extra$operator_block_calls %||% 0L)
  }
  iter$certification_operator_columns <- (attempts + merges) * k
  iter$certification_operator_block_calls <- attempts + merges
  iter$operator_columns <- iter$matvecs + attempts * k
  iter$operator_block_calls <- iter$matvecs - saved + attempts
  iter$restart$polynomial_trial <- record
  iter
}

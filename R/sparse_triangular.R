# A simultaneous row and column permutation that makes a real matrix
# block triangular gives its entire spectrum from the diagonal blocks.
# The same kernel recognises the structure at planning time (sides = 0)
# and substitutes on the original column storage at execution.
#' @keywords internal
sparse_triangular_label <- function() {
  "sparse block triangular substitution"
}

#' @keywords internal
dense_triangular_label <- function() {
  "dense block triangular substitution"
}

#' @keywords internal
block_triangular_method <- function(method) {
  identical(method, sparse_triangular_label()) || identical(method, dense_triangular_label())
}

#' @keywords internal
triangular_blocks <- function(problem, k, sides) {
  if (identical(problem$A$metadata$storage, "dgCMatrix"))
    return(sparse_triangular(problem, k, sides))
  .Call(eigencore_dense_triangular, problem$A$metadata$source, as.integer(k),
        arnoldi_target_code(problem$target), as.integer(sides))
}

#' @keywords internal
sparse_triangular <- function(problem, k, sides) {
  A <- problem$A$metadata$matrix
  if (!inherits(A, "dgCMatrix")) return(NULL)
  .Call("eigencore_csc_triangular", methods::slot(A, "i"), methods::slot(A, "p"),
        methods::slot(A, "x"), as.integer(k), arnoldi_target_code(problem$target),
        as.integer(sides), PACKAGE = "eigencore")
}

# A closed set of 1x1 and 2x2 blocks can dominate a general complement.
# Only the right eigenvectors need no solve on the complement.
#' @keywords internal
sparse_closed_blocks <- function(problem, k, sides) {
  A <- problem$A$metadata$matrix
  if (!inherits(A, "dgCMatrix")) return(NULL)
  .Call("eigencore_csc_closed_blocks", A@i, A@p, A@x, as.integer(k),
        arnoldi_target_code(problem$target), as.integer(sides), PACKAGE = "eigencore")
}

# An immediate solve can substitute while recognizing the blocks. The
# buffer belongs only to this call. A saved or separately requested plan
# stores the counts and the selected roots for checking any fallback.
#' @keywords internal
plan_block_triangular <- function(problem, k, execution, ..., .substitution = NULL) {
  immediate <- is.environment(.substitution)
  start <- work_clock()
  both <- isTRUE(execution$vectors) && !identical(execution$left_vectors, "none")
  sides <- if (!immediate) 0L else if (both) 2L else 1L
  blocks <- if (!both && problem$A$dim[1L] >= 512L &&
                identical(problem$A$metadata$storage, "dgCMatrix")) {
    sparse_closed_blocks(problem, k, sides)
  }
  if (is.null(blocks)) blocks <- triangular_blocks(problem, k, sides)
  if (is.null(blocks)) return(NULL)
  if (immediate) {
    .substitution$seconds <- work_clock() - start
    .substitution$blocks <- blocks
  }
  list(counts = blocks[[1L]], values = blocks[[2L]])
}

# Freeze recognition in the plan. Explicit Arnoldi budgets, nonstandard
# problems and requests for a particular verification policy keep their route.
#' @keywords internal
block_triangular_candidate <- function(problem, k, method, execution) {
  op <- problem$A
  if (!is_auto_method(method) || !is.null(method$max_subspace) ||
      !is.null(execution$maxit) || !is.null(execution$initial_subspace) ||
      !isTRUE(execution$certify) ||
      (!isTRUE(execution$vectors) && identical(execution$left_vectors, "compute")) ||
      !identical(target_completeness_mode(method), "auto") ||
      !is.null(getOption("eigencore.arnoldi_max_restarts")) ||
      !identical(problem$structure$kind, "general") ||
      !is.null(problem$metric) || !is.null(problem$transform) ||
      !isTRUE(op$metadata$native) ||
      !reference_arnoldi_target_supported(problem$target) ||
      op$dim[1L] < 128L || k > op$dim[1L] / 4) return(FALSE)
  # Dense inputs must still have the source and apply closures installed
  # by the validated constructor. Do not infer exact structure from a
  # user-provided view of an operator.
  identical(op$metadata$storage, "dgCMatrix") ||
    (!nonsym_probe_overridden() && isFALSE(dense_exact_symmetric_flag(op)) &&
     identical(op$apply_adjoint, op$cache$wrapped_apply_adjoint))
}

# An iterative fallback can give a small backward error on a highly
# nonnormal matrix while missing a known root. Match one copy at a time.
# A different tied choice may be legitimate, so report any disagreement
# as inconclusive. A match never upgrades a failed certificate.
#' @keywords internal
check_block_targets <- function(iter, expected, tol) {
  if (is.null(expected) || !isTRUE(iter$certificate$passed)) return(iter)
  remaining <- iter$values
  matched <- length(remaining) == length(expected) && all(is.finite(remaining))
  if (matched) for (root in expected) {
    distance <- Mod(remaining - root)
    j <- which.min(distance)
    if (!length(j) || distance[j] > max(sqrt(.Machine$double.eps), tol) *
        max(Mod(root), .Machine$double.xmin)) {
      matched <- FALSE
      break
    }
    remaining <- remaining[-j]
  }
  if (!matched) {
    record <- iter$certificate$completeness
    record$reason <- "Arnoldi results disagree with the selected diagonal block roots"
    record$block_values <- expected
    iter$certificate <- nonsym_certificate_with_completeness(
      iter$certificate, "inconclusive", record
    )
  }
  iter
}

# Return NULL for any unsafe substitution, including a failed residual or
# biorthogonality check. The plan retains the original Arnoldi controls.
#' @keywords internal
solve_block_triangular <- function(plan, blocks = NULL) {
  a <- plan$problem
  k <- plan$requested
  tol <- plan$execution$tol
  vectors <- isTRUE(plan$execution$vectors)
  both <- vectors && !identical(plan$execution$left_vectors, "none")
  closed <- plan$controls$closed_block_size
  if (both && !is.null(closed)) return(NULL)
  if (is.null(blocks)) {
    blocks <- if (!is.null(closed)) sparse_closed_blocks(a, k, 1L) else
      triangular_blocks(a, k, if (both) 2L else 1L)
  }
  pairs <- plan$controls$two_by_two_blocks
  if (!is.list(blocks) || is.null(blocks[[3L]]) ||
      !identical(blocks[[1L]], c(pairs, closed))) {
    return(NULL)
  }
  values <- blocks[[2L]]
  right <- blocks[[3L]]
  left <- blocks[[4L]]
  if (all(Im(values) == 0)) {
    values <- Re(values)
    right <- Re(right)
    if (both) left <- Re(left)
  }
  cert <- certify_general_eigen_operator(a$A, values, right, tol)
  if (!isTRUE(cert$passed)) return(NULL)
  left_cert <- cross <- NULL
  if (both) {
    left <- normalize_left_eigenvectors(left, right, triangular = TRUE)
    left_cert <- certify_left_eigen_operator(a$A, values, left, right, tol)
    if (!isTRUE(left_cert$passed)) return(NULL)
    cross <- ritz_overlap(left, right)
  }
  proof <- list(
    method = "block_triangular_spectrum", spectrum_size = a$A$dim[1L],
    two_by_two_blocks = pairs, operator_columns = 0L, operator_block_calls = 0L
  )
  if (!is.null(closed)) {
    proof$method <- "closed_block_bound"
    proof$closed_block_size <- closed
    proof$complement_bound <- blocks[[5L]]
  }
  cert <- certificate_with_completeness(cert, "exact", proof)
  # The CSC kernel accepts complex vectors directly. The dense
  # operator applies one real block with real and imaginary parts.
  columns <- as.integer(k)
  if (is.complex(right) && identical(plan$method, dense_triangular_label()))
    columns <- 2L * columns
  iter <- list(
    iterations = 0L, matvecs = 0L, vectors = right,
    operator_block_calls = 1L, operator_columns = columns,
    adjoint_block_calls = 0L, adjoint_columns = 0L,
    certification_operator_block_calls = 1L,
    certification_operator_columns = columns,
    certification_adjoint_block_calls = as.integer(both),
    certification_adjoint_columns = if (both) columns else 0L
  )
  if (!vectors) right <- NULL
  make_eigen_result(
    values, right, cert, iter, k, plan$method, target_label(a$target), plan, character(),
    extras = list(
      restart = list(kind = "direct_block_substitution", restart_count = 0L),
      restarts = 0L, locked = seq_along(values),
      right_vectors = right, left_vectors = left,
      left_certificate = left_cert, biorthogonality = cross
    )
  )
}

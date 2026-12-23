# A simultaneous row and column permutation that makes a CSC matrix
# block triangular gives its entire spectrum from the diagonal blocks.
# The same kernel recognises the structure at planning time (sides = 0)
# and substitutes on the original sparse storage at execution.
#' @keywords internal
sparse_triangular_label <- function() {
  "sparse block triangular substitution"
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
# stores the block count and its ordinary Arnoldi fallback as before.
#' @keywords internal
plan_sparse_triangular <- function(problem, k, execution, ..., .substitution = NULL) {
  immediate <- is.environment(.substitution)
  start <- work_clock()
  both <- isTRUE(execution$vectors) && !identical(execution$left_vectors, "none")
  sides <- if (!immediate) 0L else if (both) 2L else 1L
  blocks <- if (!both && problem$A$dim[1L] >= 512L) {
    sparse_closed_blocks(problem, k, sides)
  }
  if (is.null(blocks)) blocks <- sparse_triangular(problem, k, sides)
  if (is.null(blocks) || !immediate) return(blocks)
  .substitution$seconds <- work_clock() - start
  .substitution$blocks <- blocks
  # If substitution failed the kernel returns only the recognition
  # counts. Execution then uses the frozen Arnoldi fallback.
  if (is.list(blocks)) blocks[[1L]] else blocks
}

# Freeze recognition in the plan. Explicit Arnoldi budgets, nonstandard
# problems and requests for a particular verification policy keep their route.
#' @keywords internal
sparse_general_candidate <- function(problem, k, method, execution) {
  op <- problem$A
  if (!is_auto_method(method) || !is.null(method$max_subspace) ||
      !is.null(execution$maxit) || !is.null(execution$initial_subspace) ||
      !isTRUE(execution$certify) ||
      (!isTRUE(execution$vectors) && identical(execution$left_vectors, "compute")) ||
      !identical(target_completeness_mode(method), "auto") ||
      !is.null(getOption("eigencore.arnoldi_max_restarts")) ||
      !identical(problem$structure$kind, "general") ||
      !is.null(problem$metric) || !is.null(problem$transform) ||
      !identical(op$metadata$storage, "dgCMatrix") || !isTRUE(op$metadata$native) ||
      !reference_arnoldi_target_supported(problem$target) ||
      op$dim[1L] < 128L || k > op$dim[1L] / 4) return(FALSE)
  TRUE
}

# Return NULL for any unsafe substitution, including a failed residual or
# biorthogonality check. The plan retains the original Arnoldi controls.
#' @keywords internal
solve_sparse_triangular <- function(plan, blocks = NULL) {
  a <- plan$problem
  k <- plan$requested
  tol <- plan$execution$tol
  vectors <- isTRUE(plan$execution$vectors)
  both <- vectors && !identical(plan$execution$left_vectors, "none")
  closed <- plan$controls$closed_block_size
  if (both && !is.null(closed)) return(NULL)
  if (is.null(blocks)) {
    blocks <- if (!is.null(closed)) sparse_closed_blocks(a, k, 1L) else
      sparse_triangular(a, k, if (both) 2L else 1L)
  }
  pairs <- plan$controls$two_by_two_blocks
  if (!is.list(blocks) || !identical(blocks[[1L]], c(pairs, closed))) {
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
    left <- normalize_left_eigenvectors(left, right)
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
  # One logical block of k vectors on each requested side.
  columns <- as.integer(k)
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

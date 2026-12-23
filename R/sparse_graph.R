#' @keywords internal
component_edge_label <- function() "sparse component eigenvectors (scaled row bound)"

# For a symmetric matrix with nonnegative off-diagonals and w > 0,
# max((Aw)/w) bounds its largest eigenvalue. A component attaining the
# bound in every row supplies an independent eigenvector. Use -A for the
# lower edge. The subsequent residual and target checks use the original A.
#' @keywords internal
sparse_component_edge <- function(problem, k, scaling = NULL) {
  A <- problem$A$metadata$matrix
  if (!inherits(A, "dgCMatrix") || !isTRUE(problem$A$metadata$native) ||
      !is.null(problem$metric) || !is.null(problem$transform) ||
      !inherits(problem$target, "eigencore_target") ||
      !problem$target$kind %in% c("largest", "smallest") ||
      k < 2L || k > nrow(A) / 4L) return(NULL)
  sign <- if (problem$target$kind == "largest") 1L else -1L
  groups <- .Call("eigencore_csc_edge_components", A@i, A@p, A@x, sign,
                  PACKAGE = "eigencore")
  if (is.null(groups) || max(groups[, 1L]) < k ||
      !is_square_symmetric(A, tol = 0)) return(NULL)
  group <- groups[, 1L]
  sizes <- tabulate(group)
  diag_scale <- abs(Matrix::diag(A))
  # Constant weights cover graph Laplacians. Square-root degrees cover
  # normalized adjacency and normalized Laplacians.
  for (kind in scaling %||% c("constant", "sqrt_degree")) {
    w <- if (kind == "constant") rep(1, nrow(A)) else sqrt(pmax(groups[, 2L], 1))
    row_bound <- sign * as.numeric(A %*% w) / w
    if (any(!is.finite(row_bound))) next
    upper <- max(row_bound)
    fuzz <- 64 * .Machine$double.eps * pmax(abs(row_bound), abs(upper), diag_scale)
    tight <- rep(TRUE, length(sizes))
    tight[group[upper - row_bound > fuzz]] <- FALSE
    if (sum(tight) < k || !any(tight & sizes > 1L)) next
    if (is.null(scaling)) {
      # Keep the frozen plan small even for a graph with many components.
      return(list(scaling = kind, count = sum(tight)))
    }
    mass <- as.numeric(rowsum(w^2, group))
    delta <- row_bound - upper
    delta[!tight[group]] <- 0
    values <- upper + as.numeric(rowsum(w^2 * delta, group)) / mass
    ids <- which(tight)
    take <- ids[order(values[ids], decreasing = TRUE)[seq_len(k)]]
    j <- match(group, take)
    i <- which(!is.na(j))
    V <- matrix(0, nrow(A), k)
    V[cbind(i, j[i])] <- w[i] / sqrt(mass[group[i]])
    return(list(values = sign * values[take], vectors = V, bound = sign * upper))
  }
  NULL
}

#' @keywords internal
solve_component_edge <- function(plan) {
  a <- plan$problem
  k <- plan$requested
  edge <- plan$controls$component_edge
  pair <- sparse_component_edge(a, k, edge$scaling)
  if (is.null(pair)) return(NULL)
  cert <- certify_eigen_operator(a$A, pair$values, pair$vectors, tol = plan$execution$tol)
  if (!isTRUE(cert$passed)) return(NULL)
  # One application to w at execution, followed by the k-column certificate.
  iter <- list(iterations = 0L, matvecs = 1L,
               operator_block_calls = 2L, operator_columns = k + 1L,
               certification_operator_block_calls = 1L, certification_operator_columns = k)
  make_eigen_result(
    pair$values, pair$vectors, cert, iter, k, plan$method, target_label(a$target),
    plan, character(), extras = list(
      restart = list(kind = "component_edge", scaling = edge$scaling,
                     components = edge$count, bound = pair$bound),
      restarts = 0L, locked = seq_len(k)
    )
  )
}

#' @keywords internal
reversible_walk_label <- function() "reversible sparse walk (diagonal similarity)"

# D A = A' D with positive diagonal D makes S = sqrt(D) A / sqrt(D)
# symmetric. A stochastic matrix has spectral radius one, so a shift
# just above one selects S's largest algebraic eigenvalues.
#' @keywords internal
reversible_walk <- function(A, shift) {
  data <- .Call("eigencore_csc_reversible", A@i, A@p, A@x, !is.null(shift),
                PACKAGE = "eigencore")
  if (is.null(data)) return(NULL)
  inner <- NULL
  if (!is.null(shift)) {
    A@x <- data[[3L]]
    A@factors <- list()
    inner <- eigen_problem(A, target = nearest(shift), transform = shift_invert(shift))
  }
  list(w = data[[1L]], row = data[[2L]], problem = inner)
}

#' @keywords internal
reversible_walk_controls <- function(problem, k, tol) {
  A <- problem$A$metadata$matrix
  if (!inherits(problem$target, "eigencore_target") ||
      !problem$target$kind %in% c("largest", "largest_real") ||
      !inherits(A, "dgCMatrix") || length(A@x) > 2^23) return(NULL)
  # Bound even worst-case triangular fill at 2^23 entries. The single
  # stationary pair needs no factorization.
  n <- nrow(A)
  if (k > 1L && (as.double(n) * (n + 1) / 2 > 2^23 || tol / 10 == 0)) return(NULL)
  shift <- if (k > 1L) 1 + 1e-5 else NULL
  walk <- reversible_walk(A, shift)
  if (is.null(walk)) return(NULL)
  controls <- list(row = walk$row, shift = shift)
  if (k > 1L) {
    # Freeze the inner controls too. Reconstruct the similar matrix from
    # the original CSC at execution instead of serializing it a second time.
    inner <- plan_solver(walk$problem, k, tol = tol / 10, allow_dense_fallback = "never")
    controls$inner <- inner[c("method", "controls", "execution", "method_descriptor",
                              "reasons", "fallback")]
  }
  controls
}

#' @keywords internal
solve_reversible_walk <- function(plan) {
  op <- plan$problem$A
  k <- plan$requested
  tol <- plan$execution$tol
  vectors <- isTRUE(plan$execution$vectors)
  both <- vectors && !identical(plan$execution$left_vectors, "none")
  controls <- plan$controls$walk
  walk <- reversible_walk(op$metadata$matrix, controls$shift)
  attempt <- list(matvecs = 0L, iterations = 0L, right = 0L, left = 0L)
  if (is.null(walk) || !identical(walk$row, controls$row)) return(attempt)
  w <- walk$w
  if (k == 1L) {
    q <- if (walk$row) w else 1 / w
    Q <- matrix(q / sqrt(sum(q * q)), ncol = 1L)
    values <- 1
    status <- "stochastic_bound"
  } else {
    solve_window <- function(width) {
      inner <- do.call(new_plan, c(list(problem = walk$problem, k = width,
                                       planner_policy = plan$planner_policy), controls$inner))
      tryCatch(solve(inner), error = function(e) NULL)
    }
    width <- k
    fit <- solve_window(width)
    if (is.null(fit)) return(attempt)
    attempt$work <- fit$work
    # A tie can make an inertia count inconclusive even for accurate pairs.
    # If the enclosing count fits the frozen subspace, certify the full
    # cluster independently before taking its first k orthogonal directions.
    count <- fit$certificate$completeness$count_upper
    if (identical(fit$certificate$target_completeness, "inertia_inconclusive") &&
        isTRUE(fit$certificate$residual_passed) && isTRUE(count > k) &&
        isTRUE(count <= controls$inner$controls$max_subspace / 2)) {
      wider <- solve_window(as.integer(count))
      if (!is.null(wider)) {
        width <- as.integer(count)
        fields <- setdiff(work_record_fields(), c("schema_version", "complete"))
        for (field in fields) {
          attempt$work[[field]] <- attempt$work[[field]] + wider$work[[field]]
        }
        fit <- wider
      }
    }
    status <- fit$certificate$target_completeness %||% "not_checked"
    attempt$inner_status <- status
    attempt$matvecs <- attempt$work$legacy_matvecs
    attempt$iterations <- attempt$work$iterations
    if (!isTRUE(fit$certificate$passed) || !status %in% verified_completeness_states() ||
        length(fit$values) != width || !all(is.finite(fit$values)) ||
        any(fit$values > 1 + 64 * .Machine$double.eps)) return(attempt)
    ord <- order(fit$values, decreasing = TRUE)[seq_len(k)]
    Q <- fit$vectors[, ord, drop = FALSE]
    values <- fit$values[ord]
  }
  # Test both equations in the original coordinates. For the adjoint
  # vectors the same orthonormal basis is scaled in the opposite direction.
  right <- Q / w
  right <- sweep(right, 2L, col_norms(right), "/")
  cert <- certify_general_eigen_operator(op, values, right, tol)
  attempt$right <- k
  if (!isTRUE(cert$passed)) return(attempt)
  left <- left_cert <- cross <- NULL
  if (both) {
    left <- normalize_left_eigenvectors(Q * w, right)
    left_cert <- certify_left_eigen_operator(op, values, left, right, tol)
    attempt$left <- k
    if (!isTRUE(left_cert$passed)) return(attempt)
    cross <- ritz_overlap(left, right)
  }
  # Detailed balance is checked numerically. Preserve the inner verdict
  # without claiming an exact inertia count for the nonsymmetric matrix.
  cert <- certificate_with_completeness(cert, "probed", list(
    method = "reversible_similarity", symmetric_target = status,
    operator_columns = 0L, operator_block_calls = 0L
  ))
  W <- attempt$work
  checks <- (W$certification_operator_columns %||% 0L) + k
  blocks <- (W$certification_operator_block_calls %||% 0L) + 1L
  iter <- list(
    iterations = attempt$iterations, matvecs = attempt$matvecs, vectors = right,
    operator_columns = (W$operator_columns %||% 0L) + checks,
    operator_block_calls = (W$operator_block_calls %||% 0L) + blocks,
    certification_operator_columns = checks,
    certification_operator_block_calls = blocks,
    certification_adjoint_columns = attempt$left,
    certification_adjoint_block_calls = as.integer(both),
    restart = list(kind = "reversible_walk", inner_status = status,
                   inner_requested = if (k == 1L) 0L else width, inner_work = W),
    restarts = W$restarts %||% 0L
  )
  if (!vectors) right <- NULL
  list(result = make_eigen_result(
    values, right, cert, iter, k, plan$method, plan$target, plan, character(),
    extras = list(
      restart = iter$restart,
      restarts = iter$restarts, locked = seq_len(k),
      right_vectors = right, left_vectors = left,
      left_certificate = left_cert, biorthogonality = cross
    )
  ))
}

# Keep the cost of an inconclusive symmetric solve on the Arnoldi result.
#' @keywords internal
record_walk_attempt <- function(fit, attempt) {
  fit$restart$attempted_walk <- attempt
  fit$matvecs <- fit$matvecs + attempt$matvecs
  fit$iterations <- fit$iterations + attempt$iterations
  for (field in c(work_counter_fields(), "iterations", "restarts", "legacy_matvecs")) {
    extra <- attempt$work[[field]]
    if (isTRUE(extra > 0)) fit$work[[field]] <- fit$work[[field]] + extra
  }
  for (side in c("operator", "adjoint")) {
    n <- if (side == "operator") attempt$right else attempt$left
    if (n == 0L) next
    for (unit in c("block_calls", "columns")) {
      field <- paste("certification", side, unit, sep = "_")
      fit$work[[field]] <- fit$work[[field]] + if (unit == "columns") n else 1L
    }
  }
  fit
}

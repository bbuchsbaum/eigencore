#' Define an eigenproblem.
#'
#' @param A Matrix or operator defining the linear map.
#' @param metric Optional metric operator for generalized eigenproblems.
#' @param structure Optional structure descriptor; defaults to the operator
#'   structure.
#' @param target Eigencore target descriptor.
#' @param transform Optional transform method such as [shift_invert()].
#' @return An `eigencore_eigen_problem` object containing the operator, optional
#'   metric, structure, target, and transform metadata consumed by
#'   [plan_solver()] and [solve()].
#' @examples
#' A <- diag(c(4, 3, 2, 1))
#' P <- eigen_problem(A, target = largest())
#' fit <- solve(P, k = 2)
#' values(fit)
eigen_problem <- function(A, metric = NULL, structure = NULL, target = largest(),
                          transform = NULL) {
  Aop <- as_operator(A)
  if (is.null(structure)) {
    structure <- Aop$structure
  }
  Bop <- if (is.null(metric)) NULL else as_operator(metric)
  if (!is.null(metric)) {
    validate_metric_symmetric(metric, Bop, structure = structure)
  }
  problem <- list(
    type = "eigen",
    A = Aop,
    metric = Bop,
    structure = structure,
    target = canonical_hermitian_target(target, structure),
    transform = transform
  )
  class(problem) <- "eigencore_eigen_problem"
  problem
}

# Hermitian (and Hermitian-definite) problems have real spectra, so the
# real-part targets coincide with the algebraic ones. Canonicalising lets the
# native Lanczos routes (which accept largest/smallest) serve "LR"/"SR".
#' @keywords internal
canonical_hermitian_target <- function(target, structure) {
  if (inherits(target, "eigencore_target") &&
      identical(structure$kind %||% NULL, "hermitian")) {
    if (identical(target$kind, "largest_real")) {
      return(largest())
    }
    if (identical(target$kind, "smallest_real")) {
      return(smallest())
    }
  }
  target
}

#' @keywords internal
#' Enforce the Hermitian metric contract.
#'
#' Hermitian generalized eigenproblems interpret `metric =` as an
#' SPD/Hermitian metric. General-structure problems may use `metric =` as the
#' right-hand pencil only when a later planner branch explicitly accepts that
#' sparse partial boundary; unsupported cases fail before any SPD fallback.
validate_metric_symmetric <- function(metric, Bop, structure) {
  if (!identical(structure$kind, "hermitian")) {
    return(invisible(TRUE))
  }
  src <- if (is.matrix(metric) || inherits(metric, "Matrix")) {
    metric
  } else {
    source_or_null(Bop) %||% Bop$metadata$matrix %||% NULL
  }
  if (is.null(src) || !(is.matrix(src) || inherits(src, "Matrix"))) {
    return(invisible(TRUE))
  }
  if (!is_square_symmetric(src)) {
    stop(
      "metric B must be symmetric (real) or Hermitian (complex) for a ",
      "generalized eigenproblem; nonsymmetric or general right-hand pencils ",
      "are not accepted through Hermitian metric=. Use structure = general() ",
      "for supported sparse partial pencil boundaries or eig_full(A, B = ...) ",
      "for general dense pencils.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Define an SVD problem.
#'
#' @param A Matrix or operator defining the rectangular linear map.
#' @param domain Optional domain-space descriptor.
#' @param codomain Optional codomain-space descriptor.
#' @param target Eigencore singular-value target descriptor.
#' @return An `eigencore_svd_problem` object containing the operator, domain and
#'   codomain descriptors, and singular-value target consumed by [plan_solver()]
#'   and [solve()].
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(40), 8, 5)
#' S <- svd_problem(X, target = largest())
#' fit <- solve(S, rank = 2)
#' values(fit)
svd_problem <- function(A, domain = NULL, codomain = NULL, target = largest()) {
  Aop <- as_operator(A)
  if (is.null(domain)) {
    domain <- euclidean(Aop$dim[2L])
  }
  if (is.null(codomain)) {
    codomain <- euclidean(Aop$dim[1L])
  }
  problem <- list(
    type = "svd",
    A = Aop,
    domain = domain,
    codomain = codomain,
    target = target
  )
  class(problem) <- "eigencore_svd_problem"
  problem
}

#' Plan a solver for a problem.
#'
#' @param problem Eigencore eigen or SVD problem object.
#' @param ... Additional planning arguments passed to methods.
#' @return A schema-versioned executable `eigencore_plan` containing the
#'   problem, requested size, original method descriptor, frozen route,
#'   canonical controls and planner policy, execution arguments, operator
#'   identity, serialization capability, and retained-memory metadata.
#' @details The eigen and SVD methods accept their usual request and method
#'   arguments plus execution controls through `...`. Eigen plans freeze
#'   `tol`, `maxit`, `vectors`, `left_vectors`, `certify`,
#'   `allow_dense_fallback`, and an optional `initial_subspace`; SVD plans
#'   freeze `tol`, `vectors`, `certify`, and `allow_dense_fallback`. The
#'   eigen `maxit` is resolved into the route's iteration limit (see
#'   [eig_partial()]) and recorded in `plan$controls$iteration_limit` /
#'   `plan$controls$iteration_limit_kind`; the Krylov subspace size is
#'   `plan$controls$max_subspace`. Use `solve(plan)` to execute those values or
#'   `solve(plan, replan = TRUE)` to make a fresh decision under current
#'   policy.
#' @examples
#' A <- diag(c(4, 3, 2, 1))
#' plan <- plan_solver(eigen_problem(A), k = 2)
#' plan$method
#' plan$reasons
plan_solver <- function(problem, ...) {
  UseMethod("plan_solver")
}

#' @export
plan_solver.eigencore_eigen_problem <- function(
    problem, k = NULL, method = auto(), tol = 1e-8, maxit = NULL, vectors = TRUE,
    certify = TRUE,
    allow_dense_fallback = c("auto", "never", "always"),
    initial_subspace = NULL,
    left_vectors = c("auto", "none", "compute"), ...) {
  if (problem$A$dim[1L] != problem$A$dim[2L]) {
    stop("Eigenproblems require a square operator.", call. = FALSE)
  }
  if (is_interval_target(problem$target)) {
    check_iteration_limit_conflict(method, maxit)
    complex_route <- complex_hermitian_interval_plan(
      problem, k = k, method = method, tol = tol, maxit = maxit,
      vectors = vectors, certify = certify,
      allow_dense_fallback = match.arg(allow_dense_fallback),
      left_vectors = match.arg(left_vectors)
    )
    if (!is.null(complex_route)) {
      return(complex_route)
    }
    return(plan_interval_eigen(
      problem, k = k, method = method, tol = tol, maxit = maxit,
      vectors = vectors, certify = certify,
      allow_dense_fallback = match.arg(allow_dense_fallback),
      initial_subspace = initial_subspace,
      left_vectors = match.arg(left_vectors)
    ))
  }
  if (is.null(k)) {
    stop("k (the number of eigenpairs) is required unless the target is ",
         "interval(a, b).", call. = FALSE)
  }
  k <- validate_solution_count(k, problem$A$dim[1L], "k")
  left_vectors <- match.arg(left_vectors)
  check_iteration_limit_conflict(method, maxit)
  problem$target <- canonical_hermitian_target(problem$target, problem$structure)
  if (inherits(problem$target, "eigencore_target") &&
      identical(problem$target$kind, "both_ends")) {
    ends <- problem$target$value$k_low + problem$target$value$k_high
    if (!identical(as.integer(ends), k)) {
      stop("both_ends(k_low, k_high) requires k = k_low + k_high (", ends,
           "), got k = ", k, ".", call. = FALSE)
    }
  }
  validate_shift_invert_target(problem, method)
  method_descriptor <- method
  planner_policy <- planner_policy_snapshot()
  allow_dense_fallback <- match.arg(allow_dense_fallback)
  execution <- new_plan_execution(
    "eigen",
    tol = tol,
    maxit = maxit,
    vectors = vectors,
    certify = certify,
    allow_dense_fallback = allow_dense_fallback,
    initial_subspace = initial_subspace
  )
  execution$left_vectors <- left_vectors
  # Complex Hermitian problems (R/complex_hermitian.R): iterative routes run
  # on the real 2n embedding; small dense auto() solves keep zheev below.
  complex_route <- complex_hermitian_plan(
    problem, k, method, method_descriptor, execution, planner_policy, maxit,
    initial_subspace = initial_subspace
  )
  if (!is.null(complex_route)) {
    return(complex_route)
  }
  if (!is.null(initial_subspace) && is_auto_method(method)) {
    # A warm start needs a route that consumes it: no C60 shift-invert.
    method$no_ldl_route <- TRUE
  }
  auto_shift <- auto_shift_invert_route(problem, method)
  problem <- auto_shift$problem
  method <- auto_shift$method

  has_metric <- !is.null(problem$metric)
  has_shift <- inherits(problem$transform, "eigencore_method") &&
    identical(problem$transform$kind, "shift_invert")
  is_hermitian <- identical(problem$structure$kind, "hermitian")
  source_matrix <- source_or_null(problem$A)
  metric_matrix <- if (has_metric) source_or_null(problem$metric) else NULL
  is_dense_source <- is.matrix(source_matrix) && is.double(source_matrix)
  is_complex_dense_source <- is.matrix(source_matrix) && is.complex(source_matrix)
  is_dense_metric <- is.matrix(metric_matrix) && is.double(metric_matrix)
  is_native_csc <- identical(problem$A$metadata$storage, "dgCMatrix")
  preconditioner_reason <- if (inherits(method, "eigencore_method") &&
    identical(method$kind, "lobpcg")) {
    preconditioner_plan_reason(method$preconditioner)
  } else {
    NULL
  }
  constraints_reason <- if (inherits(method, "eigencore_method") &&
    identical(method$kind, "lobpcg")) {
    lobpcg_constraints_plan_reason(method$constraints)
  } else {
    NULL
  }
  native_lanczos_supported <- is_hermitian &&
    native_lanczos_target_supported(problem$target) &&
    (is_native_csc || is_dense_source)
  lanczos_block <- if (inherits(method, "eigencore_method") &&
    identical(method$kind, "lanczos")) method$block %||% 1L else 1L

  chosen <- if (inherits(method, "eigencore_method") &&
                identical(method$kind, "shift_invert")) {
    shift_invert_plan_label(problem, has_metric, is_hermitian,
                             is_dense_source, is_native_csc)
  } else if (inherits(method, "eigencore_method") && method$kind != "auto") {
    if (identical(method$kind, "lanczos")) {
      if (has_metric && is_hermitian &&
          native_generalized_lanczos_supported(problem$A, problem$metric, target = problem$target)) {
        native_generalized_lanczos_label()
      } else if (has_metric && is_hermitian &&
          generalized_lanczos_supported(problem$A, problem$metric, target = problem$target)) {
        generalized_lanczos_label()
      } else if (has_metric && is_hermitian) {
        "reference generalized SPD LOBPCG prototype"
      } else if (!is_hermitian) {
        "dense LAPACK eigen oracle (Lanczos requires Hermitian structure)"
      } else if (native_lanczos_supported && lanczos_block > 1L) {
        "native block Hermitian Lanczos (thick restart, locking)"
      } else if (native_lanczos_supported) {
        "native scalar thick-restart Hermitian Lanczos"
      } else if (native_lanczos_target_supported(problem$target) &&
                 native_matrix_free_block_lanczos_available(problem$A)) {
        # A matrix-free Hermitian operator runs the native thick-restart
        # kernel through its apply callback (scalar for block == 1, block
        # otherwise), as under auto() (C53). The scalar case used to take
        # the unrestarted R reference Lanczos, which stopped after its
        # 3k + 20 step budget and failed its certificate (F5).
        native_matrix_free_block_lanczos_label()
      } else if (native_both_ends_lanczos_supported(problem)) {
        # both_ends(): two native thick-restart solves, also with a warm
        # start (F4: eigs_sym(which = "BE", opts = list(initvec =))).
        native_both_ends_lanczos_label()
      } else {
        "reference Hermitian Lanczos (prototype/oracle fallback)"
      }
    } else if (identical(method$kind, "lobpcg")) {
      if (native_lobpcg_supported(
          problem$A,
          target = problem$target,
          preconditioner = method$preconditioner,
          Bop = problem$metric,
          constraints = method$constraints
      )) {
        "native standard Hermitian LOBPCG prototype"
      } else if (is_hermitian && !is.null(problem$metric) &&
        native_generalized_lobpcg_supported(
          problem$A,
          problem$metric,
          target = problem$target,
          preconditioner = method$preconditioner,
          constraints = method$constraints
        )) {
        native_generalized_lobpcg_label()
      } else if (is_hermitian && is.null(problem$metric)) {
        "reference LOBPCG prototype"
      } else if (is_hermitian && !is.null(problem$metric)) {
        "reference generalized SPD LOBPCG prototype"
      } else {
        "dense LAPACK eigen oracle (LOBPCG prototype requires Hermitian structure)"
      }
    } else {
      method_label(method)
    }
  } else if (has_shift) {
    shift_invert_plan_label(problem, has_metric, is_hermitian,
                             is_dense_source, is_native_csc)
  } else if (has_metric && !is_hermitian &&
      sparse_general_pencil_diagonal_arnoldi_supported(problem)) {
    sparse_general_pencil_diagonal_arnoldi_label()
  } else if (has_metric && !is_hermitian) {
    sparse_general_pencil_unsupported_label()
  } else if (has_metric && should_auto_native_generalized_lobpcg(problem, k)) {
    native_generalized_lobpcg_label()
  } else if (has_metric && should_auto_reference_generalized_lobpcg(problem, k)) {
    reference_generalized_lobpcg_label()
  } else if (has_metric && is_hermitian && is_dense_source && is_dense_metric) {
    "native dense generalized SPD LAPACK fallback"
  } else if (has_metric && is_hermitian) {
    "dense generalized SPD LAPACK oracle (prototype fallback)"
  } else if (is_hermitian && is_complex_dense_source) {
    native_dense_complex_hermitian_label()
  } else if (structured_grid_laplacian_2d_supported(problem, method, k)) {
    structured_grid_laplacian_2d_label()
  } else if (should_use_native_tridiagonal_hermitian(problem, k)) {
    native_tridiagonal_hermitian_label()
  } else if (!is.null(promoted_block_lanczos_controls(problem, k))) {
    "native block Hermitian Lanczos (thick restart, locking)"
  } else if (is_hermitian && is_native_csc && native_lanczos_target_supported(problem$target)) {
    "native scalar thick-restart Hermitian Lanczos"
  } else if (!is_hermitian && !has_metric &&
      native_arnoldi_target_supported(problem$target) &&
      native_arnoldi_available(problem$A) &&
      (is_native_csc || is_dense_source)) {
    native_refined_arnoldi_label()
  } else if (!is_hermitian && !has_metric &&
      native_arnoldi_target_supported(problem$target) &&
      native_matrix_free_arnoldi_available(problem$A)) {
    native_matrix_free_arnoldi_label()
  } else if (!is_hermitian && !has_metric &&
      reference_arnoldi_target_supported(problem$target) &&
      (is_native_csc || is.null(source_or_null(problem$A)))) {
    reference_arnoldi_label()
  } else if (is_hermitian &&
             (is_native_csc || is.null(source_or_null(problem$A))) &&
             native_both_ends_lanczos_supported(problem)) {
    native_both_ends_lanczos_label()
  } else if (is_hermitian && is_native_csc) {
    "reference Hermitian Lanczos (target unsupported by native path)"
  } else if (is_hermitian && !has_metric &&
             native_lanczos_target_supported(problem$target) &&
             native_matrix_free_block_lanczos_available(problem$A)) {
    # Matrix-free Hermitian operators (callbacks, lazy compositions,
    # crossprod_operator()) run the native thick-restart kernel through
    # their apply callback; the R reference Lanczos does not restart.
    native_matrix_free_block_lanczos_label()
  } else if (is_hermitian && is.null(source_or_null(problem$A))) {
    "reference Hermitian Lanczos (prototype/oracle fallback)"
  } else if (auto_dense_partial_lanczos(problem, k)) {
    "native scalar thick-restart Hermitian Lanczos"
  } else if (is_hermitian && is_dense_source) {
    "native dense Hermitian LAPACK fallback"
  } else if (!is_hermitian && !has_metric && is_complex_dense_source) {
    native_dense_complex_general_label()
  } else if (is_hermitian) {
    "dense LAPACK Hermitian eigen oracle (prototype fallback)"
  } else {
    "dense LAPACK general eigen oracle (prototype fallback)"
  }

  reasons <- c(
    paste0("structure: ", problem$structure$kind),
    paste0("target: ", target_label(problem$target)),
    if (has_metric) "metric/operator B supplied" else "standard eigenproblem",
    if (auto_shift$nearest_implicit) "nearest target routed through shift_invert(sigma)" else NULL,
    if (isTRUE(auto_shift$smallest_magnitude_implicit)) {
      "nonsymmetric smallest_magnitude target routed through shift_invert(sigma = 0) Arnoldi"
    } else {
      NULL
    },
    if (isTRUE(auto_shift$smallest_ldl_implicit)) {
      paste0(
        "smallest target of a sparse matrix with positive diagonal and a cheap ",
        "LDL' factor (predicted fill ", format(auto_shift$method$ldl_cost$lnz, digits = 3),
        ") auto-routed through shift_invert below the spectrum (C60)"
      )
    } else {
      NULL
    },
    if (auto_shift$tridiagonal_edge_implicit) {
      paste0(
        "tridiagonal ", target_label(problem$target),
        " target auto-routed through factorized shift_invert(sigma = ",
        format(auto_shift$sigma, digits = 8), ")"
      )
    } else {
      NULL
    },
    if (has_shift) "shift-invert transform requested" else NULL,
    preconditioner_reason,
    constraints_reason,
    operator_kernel_reason(problem$A),
    if (identical(chosen, structured_grid_laplacian_2d_label())) {
      "explicit 2D path-grid Laplacian metadata enables separable diagnostic prototype; no arbitrary sparse recognition"
    } else {
      NULL
    }
  )

  fallback <- if (identical(chosen, sparse_general_pencil_diagonal_arnoldi_label())) {
    "none; sparse general-pencil boundary is explicit"
  } else if (identical(chosen, sparse_general_pencil_unsupported_label())) {
    "none; unsupported sparse general-pencil boundary fails before dense fallback"
  } else if (grepl("Hermitian Lanczos", chosen, fixed = TRUE) ||
    grepl("LOBPCG", chosen, fixed = TRUE)) {
    "dense oracle prototype if unsupported"
  } else {
    "dense oracle prototype"
  }
  controls <- lanczos_plan_controls(problem, k = k, method = method, chosen = chosen)
  if (identical(chosen, "native scalar thick-restart Hermitian Lanczos") &&
      is_auto_method(method) && is.null(maxit) && is.null(initial_subspace) &&
      is.null(method_requested_max_subspace(method, problem)) &&
      is.null(problem$metric) && is.null(problem$transform)) {
    controls <- auto_scalar_lanczos_controls(
      problem, k, controls,
      edge_trial = isTRUE(certify) && identical(target_completeness_mode(method), "auto")
    )
  }
  if (identical(chosen, native_arnoldi_label()) ||
      identical(chosen, native_refined_arnoldi_label()) ||
      identical(chosen, native_matrix_free_arnoldi_label()) ||
      identical(chosen, reference_arnoldi_label())) {
    controls <- arnoldi_plan_controls(problem, k = k, chosen = chosen,
                                      method = method)
  }
  if (chosen %in% shift_invert_arnoldi_labels()) {
    controls <- shift_invert_arnoldi_plan_controls(problem, k = k)
  }
  if (identical(chosen, generalized_lanczos_label()) ||
      identical(chosen, native_generalized_lanczos_label())) {
    controls <- generalized_lanczos_plan_controls(problem, k = k, method = method)
  }
  if (identical(chosen, sparse_general_pencil_diagonal_arnoldi_label())) {
    controls <- sparse_general_pencil_arnoldi_plan_controls(problem, k = k,
                                                            method = method)
  }
  if (identical(chosen, structured_grid_laplacian_2d_label())) {
    controls <- structured_grid_laplacian_2d_controls(problem, k = k)
  }
  if (grepl("LOBPCG", chosen, fixed = TRUE)) {
    controls <- lobpcg_plan_controls(method, planner_policy = planner_policy)
  }
  controls <- resolve_iteration_limit_controls(controls, problem, chosen, maxit,
                                             method = method)
  # An exterior shift can still be too far from a clustered edge for a
  # single sweep. Freeze the retry here, only for unbounded automatic solves.
  if (isTRUE(auto_shift$tridiagonal_edge_implicit) && isTRUE(certify) &&
      is.null(maxit) && is.null(initial_subspace) &&
      is.null(method_requested_max_subspace(method, problem))) {
    controls$retry_tridiagonal_edge <- TRUE
    fallback <- native_tridiagonal_hermitian_label()
  }
  # An interior Ritz value can stall in a short restarted search. At most
  # 128 rows keeps each full Krylov basis within 128 KiB. Keep A and B sparse.
  if (is_native_csc && identical(problem$target$kind, "smallest_magnitude") &&
      is_auto_method(method) && isTRUE(certify) && is.null(problem$transform) &&
      is.null(maxit) && is.null(initial_subspace) && is.null(method$max_subspace) &&
      problem$A$dim[1L] <= 128L && k < problem$A$dim[1L]) {
    if (identical(chosen, "native scalar thick-restart Hermitian Lanczos")) {
      # In particular A can be singular, so do not require a zero shift.
      controls$max_subspace <- as.integer(problem$A$dim[1L])
    } else if (identical(chosen, native_generalized_lobpcg_label()) &&
               identical(problem$metric$metadata$storage, "dgCMatrix") &&
               identical(target_completeness_mode(method), "auto") &&
               is.null(getOption("eigencore.lobpcg_maxit"))) {
      # Keep the original LOBPCG attempt when the optional factor is singular.
      controls$retry_zero <- list(max_subspace = as.integer(problem$A$dim[1L]),
                                  max_restarts = 0L)
      fallback <- shift_invert_sparse_label(generalized = TRUE)
    }
  }
  # Dense matrix products dominate the restart cost at moderate sizes.
  # Retain more directions on the first search without increasing the
  # original adaptive cap. Explicit subspaces and budgets are unchanged.
  if (is_dense_source && identical(chosen, native_refined_arnoldi_label()) &&
      is_auto_method(method) && is.null(maxit) && is.null(initial_subspace) &&
      is.null(method$max_subspace) && is.null(problem$transform) &&
      problem$A$dim[1L] >= 512L &&
      problem$target$kind %in% c("largest_magnitude", "largest_real", "smallest_real") &&
      !is.null(controls$max_subspace_limit)) {
    if (k >= 4L) {
      controls$max_subspace <- min(controls$max_subspace_limit,
                                   max(32L, controls$max_subspace))
    }
    if (isTRUE(certify) && isTRUE(execution$vectors) &&
        identical(execution$left_vectors, "none") && k <= 12L &&
        problem$A$dim[1L] <= 2048L) {
      if (k < 4L) {
        # Keep the ordinary first search at low rank. Only a stalled
        # tight real-part check may expand to the whole complement.
        if (problem$A$dim[1L] > 1024L && problem$target$kind != "largest_magnitude") {
          controls$complement_full_retry <- TRUE
        }
      } else if (problem$target$kind == "largest_magnitude") {
        controls$max_subspace <- min(controls$max_subspace_limit,
                                     max(36L, controls$max_subspace))
        controls$complement_screen <- 56L
      } else {
        controls$complement_screen <- 48L
      }
    }
  }
  if (identical(chosen, native_refined_arnoldi_label()) &&
      block_triangular_candidate(problem, k, method, execution)) {
    blocks <- plan_block_triangular(problem, k, execution, ...)
    pairs <- blocks$counts
    controls$block_values <- blocks$values
    if (!is.null(pairs)) {
      fallback <- chosen
      chosen <- if (is_native_csc) sparse_triangular_label() else dense_triangular_label()
      controls$two_by_two_blocks <- pairs[[1L]]
      if (length(pairs) == 2L) {
        controls$closed_block_size <- pairs[[2L]]
        reasons <- c(reasons, "closed diagonal blocks dominate the spectral radius bound on the complement")
      } else {
        reasons <- c(reasons, "a common permutation gives diagonal blocks of order one or two")
      }
    } else if (!is.null(blocks)) {
      reasons <- c(reasons, "use Arnoldi for coalescing block roots and check the selected values")
    } else if (is_native_csc) {
      walk <- reversible_walk_controls(problem, k, tol)
      if (!is.null(walk)) {
        fallback <- chosen
        chosen <- reversible_walk_label()
        controls$walk <- walk
        reasons <- c(reasons, "a connected stochastic matrix satisfies detailed balance")
      } else {
        trial <- sparse_arnoldi_filter(problem, k, execution)
        if (!is.null(trial)) {
          controls$polynomial_trial <- trial
          if (problem$A$dim[1L] <= 2048L) {
            controls$complement_screen <- if (trial$polynomial == "taylor") 40L else 36L
            if (trial$polynomial == "power") {
              controls$complement_power <- sparse_magnitude_start_steps(problem$A$dim[1L], k)
            } else {
              controls$complement_taylor <- 256L
            }
          }
          reasons <- c(reasons, "try a filtered basis before ordinary Arnoldi, with extraction and a separate complement search on the original matrix")
        }
      }
    }
  }
  if (is_native_csc && identical(chosen, "native scalar thick-restart Hermitian Lanczos") &&
      is_auto_method(method) && is.null(maxit) && is.null(initial_subspace) &&
      is.null(method$max_subspace) && isTRUE(certify) &&
      identical(target_completeness_mode(method), "auto")) {
    edge <- sparse_component_edge(problem, k)
    if (!is.null(edge)) {
      fallback <- chosen
      chosen <- component_edge_label()
      controls$component_edge <- edge
      reasons <- c(reasons, "independent components attain the same scaled row bound")
    }
  }
  if (!is.null(initial_subspace) &&
      warm_start_plan_consumes_start(problem, list(method = chosen))) {
    controls$initial_subspace_supported <- TRUE
  }
  new_plan(
    problem,
    k = k,
    method = chosen,
    method_descriptor = method_descriptor,
    reasons = reasons,
    fallback = fallback,
    controls = controls,
    execution = execution,
    planner_policy = planner_policy
  )
}

#' @keywords internal
sparse_general_pencil_diagonal_arnoldi_label <- function() {
  "native transformed sparse general-pencil Arnoldi (diagonal B)"
}

#' @keywords internal
sparse_general_pencil_unsupported_label <- function() {
  "unsupported sparse general-pencil partial solver"
}

#' @keywords internal
sparse_general_pencil_diagonal_values <- function(Bop, require_nonsingular = TRUE) {
  Bop <- as_operator(Bop)
  storage <- Bop$metadata$storage %||% NULL
  values <- NULL
  if (identical(storage, "ddiMatrix")) {
    B <- Bop$metadata$matrix
    values <- if (identical(methods::slot(B, "diag"), "U")) {
      rep(1, Bop$dim[1L])
    } else {
      methods::slot(B, "x")
    }
  } else {
    source <- source_or_null(Bop)
    if (is.matrix(source) && nrow(source) == ncol(source) &&
        isTRUE(all(source[row(source) != col(source)] == 0))) {
      values <- diag(source)
    }
  }
  if (is.null(values)) {
    return(NULL)
  }
  values <- as.numeric(values)
  if (length(values) != Bop$dim[1L] || any(!is.finite(values))) {
    return(NULL)
  }
  if (isTRUE(require_nonsingular)) {
    scale <- max(1, abs(values))
    if (any(abs(values) <= sqrt(.Machine$double.eps) * scale)) {
      return(NULL)
    }
  }
  values
}

#' @keywords internal
sparse_general_pencil_diagonal_arnoldi_supported <- function(problem) {
  if (is.null(problem$metric) || identical(problem$structure$kind, "hermitian")) {
    return(FALSE)
  }
  if (!native_arnoldi_target_supported(problem$target)) {
    return(FALSE)
  }
  B_values <- sparse_general_pencil_diagonal_values(problem$metric)
  if (is.null(B_values)) {
    return(FALSE)
  }
  A_matrix <- problem$A$metadata$matrix %||% NULL
  inherits(A_matrix, "CsparseMatrix") &&
    identical(problem$A$metadata$storage %||% NULL, "dgCMatrix")
}

#' @keywords internal
sparse_general_pencil_arnoldi_plan_controls <- function(problem, k, method = NULL) {
  controls <- arnoldi_plan_controls(
    problem,
    k = k,
    chosen = native_refined_arnoldi_label()
  )
  controls$transformed_operator <- "B^{-1} A"
  controls$right_hand_pencil <- TRUE
  controls$metric_solve <- "nonsingular diagonal B row scaling"
  controls$certification_policy <- "generalized right residual A * x - lambda * B * x in original coordinates"
  controls$unsupported_sparse_qz <- TRUE
  controls$target_family <- "sparse_general_pencil_partial"
  controls$promotion_gate <- "sparse_general_pencil_partial:diagonal_B"
  controls$dense_fallback_policy <- "none; sparse general-pencil boundary is explicit"
  controls$alpha_beta_semantics <- "finite alpha/beta with beta = 1 from transformed Arnoldi"
  n <- as.integer(problem$A$dim[1L])
  requested_subspace <- method_requested_max_subspace(method, problem)
  controls$max_subspace <- if (is.null(requested_subspace)) {
    sparse_general_pencil_default_max_subspace(n, k)
  } else {
    min(n, requested_subspace)
  }
  controls
}

# An explicit shift_invert(sigma) computes the eigenvalues nearest sigma
# (largest magnitude of (A - sigma B)^-1). Some routes nevertheless labelled
# and ordered the result by the problem's target, so e.g. target = smallest()
# returned the k eigenvalues nearest sigma as a certified "smallest" set
# (found by the oracle sweep). Only targets that mean "nearest sigma" are
# accepted with an explicit transform.
#' @keywords internal
validate_shift_invert_target <- function(problem, method) {
  transform <- if (is_transform_method(problem$transform)) {
    problem$transform
  } else if (is_transform_method(method)) {
    method
  } else {
    NULL
  }
  if (is.null(transform) || !identical(transform$kind, "shift_invert") ||
      isTRUE(transform$perturb_on_singular)) {
    return(invisible(TRUE))
  }
  sigma <- transform$sigma
  target <- problem$target
  kind <- if (inherits(target, "eigencore_target")) target$kind else ""
  same_sigma <- function(a, b) {
    length(a) == 1L && length(b) == 1L && (is.numeric(a) || is.complex(a)) &&
      (is.numeric(b) || is.complex(b)) && is.finite(Mod(a)) &&
      Mod(a - b) <= 1e-12 * max(1, Mod(a), Mod(b))
  }
  ok <- (identical(kind, "nearest") && same_sigma(target$value, sigma)) ||
    (identical(kind, "smallest_magnitude") && length(sigma) == 1L &&
       isTRUE(Mod(sigma) == 0))
  if (!ok) {
    stop("shift_invert(sigma = ", format(sigma, digits = 8),
         ") computes the eigenvalues nearest sigma; use target = nearest(",
         format(sigma, digits = 8), ") (got target ", target_label(target),
         ").", call. = FALSE)
  }
  invisible(TRUE)
}

#' @keywords internal
is_auto_method <- function(method) {
  inherits(method, "eigencore_method") && identical(method$kind, "auto")
}

#' @keywords internal
is_nearest_target <- function(target) {
  inherits(target, "eigencore_target") && identical(target$kind, "nearest")
}

#' @keywords internal
auto_nearest_shift_invert <- function(problem, method) {
  if (!is_auto_method(method) ||
      is_transform_method(problem$transform) ||
      !is_nearest_target(problem$target)) {
    return(list(problem = problem, method = method, implicit = FALSE))
  }

  sigma <- problem$target$value
  if (length(sigma) != 1L || !is.finite(sigma)) {
    stop("nearest(sigma) auto-routing requires a single finite numeric sigma.", call. = FALSE)
  }

  transform <- shift_invert(sigma, max_subspace = method$max_subspace)
  problem$transform <- transform
  list(problem = problem, method = transform, implicit = TRUE)
}

#' @keywords internal
auto_shift_invert_route <- function(problem, method) {
  nearest_shift <- auto_nearest_shift_invert(problem, method)
  if (isTRUE(nearest_shift$implicit)) {
    nearest_shift$nearest_implicit <- TRUE
    nearest_shift$tridiagonal_edge_implicit <- FALSE
    nearest_shift$sigma <- nearest_shift$method$sigma
    nearest_shift$smallest_magnitude_implicit <- FALSE
    return(nearest_shift)
  }

  sm_shift <- auto_nonsymmetric_smallest_magnitude_shift_invert(problem, method)
  if (isTRUE(sm_shift$implicit)) {
    sm_shift$nearest_implicit <- FALSE
    sm_shift$tridiagonal_edge_implicit <- FALSE
    sm_shift$smallest_magnitude_implicit <- TRUE
    sm_shift$sigma <- 0
    return(sm_shift)
  }

  edge_shift <- auto_tridiagonal_edge_shift_invert(problem, method)
  edge_shift$nearest_implicit <- FALSE
  edge_shift$tridiagonal_edge_implicit <- isTRUE(edge_shift$implicit)
  edge_shift$smallest_magnitude_implicit <- FALSE
  edge_shift$smallest_ldl_implicit <- FALSE
  if (isTRUE(edge_shift$implicit)) {
    return(edge_shift)
  }
  spd_shift <- auto_smallest_ldl_shift_invert(edge_shift$problem, method)
  if (isTRUE(spd_shift$implicit)) {
    spd_shift$nearest_implicit <- FALSE
    spd_shift$tridiagonal_edge_implicit <- FALSE
    spd_shift$smallest_magnitude_implicit <- FALSE
    spd_shift$smallest_ldl_implicit <- TRUE
    spd_shift$sigma <- 0
    return(spd_shift)
  }
  edge_shift
}

#' @keywords internal
#' C60: smallest eigenvalues of a large sparse symmetric matrix that looks
#' positive definite (positive diagonal) and is cheap to factor route through
#' LDL' shift-invert at sigma = 0 (or a slightly negative shift for a
#' singular PSD matrix) instead of plain Lanczos, which converges slowly on
#' the clustered small end of, e.g., a 2-D Laplacian. The gate is
#' conservative: n >= getOption("eigencore.smallest_ldl_min_n", 10000), and
#' CHOLMOD's symbolic analysis must predict a factor with at most
#' getOption("eigencore.smallest_ldl_max_fill", 20) times the nonzeros of A
#' and at most getOption("eigencore.smallest_ldl_max_flops", 5e10) flops, so
#' random sparse matrices with catastrophic fill keep the Lanczos route. At
#' solve time the factorisation must prove sigma below the spectrum (a
#' positive definite factor, or an LDL' inertia with no negative pivot);
#' otherwise the solve falls back to the Lanczos route.
auto_smallest_ldl_shift_invert <- function(problem, method) {
  no_route <- list(problem = problem, method = method, implicit = FALSE)
  if (!is_auto_method(method) || isTRUE(method$no_ldl_route) ||
      is_transform_method(problem$transform) ||
      !is.null(problem$metric) ||
      !identical(problem$structure$kind, "hermitian") ||
      !inherits(problem$target, "eigencore_target") ||
      !identical(problem$target$kind, "smallest") ||
      !identical(problem$A$dtype %||% "double", "double") ||
      isFALSE(getOption("eigencore.smallest_ldl_route", TRUE))) {
    return(no_route)
  }
  A <- problem$A$metadata$matrix %||% NULL
  n <- problem$A$dim[[1L]]
  min_n <- as.numeric(getOption("eigencore.smallest_ldl_min_n", 10000))
  if (!inherits(A, "CsparseMatrix") || n < min_n || !cholmod_bridge_available() ||
      !is.null(tryCatch(structured_grid_laplacian_2d_metadata(problem$A),
                        error = function(e) NULL))) {
    # (A structured grid Laplacian keeps its analytic route.)
    return(no_route)
  }
  d <- tryCatch(as.numeric(Matrix::diag(A)), error = function(e) NULL)
  if (is.null(d) || !length(d) || any(!is.finite(d)) || any(d <= 0)) {
    return(no_route)
  }
  cost <- tryCatch(
    operator_memoised_value(problem$A, "smallest_ldl_cost", {
      M <- methods::as(Matrix::forceSymmetric(methods::as(A, "CsparseMatrix"), uplo = "U"),
                       "CsparseMatrix")
      a <- .Call("eigencore_cholmod_analyze", M, PACKAGE = "eigencore")
      list(lnz = a[["lnz"]], flops = a[["flops"]], nnz = length(methods::slot(M, "x")))
    }),
    error = function(e) NULL
  )
  if (is.null(cost) || !is.finite(cost$lnz) || !is.finite(cost$flops)) {
    return(no_route)
  }
  max_fill <- as.numeric(getOption("eigencore.smallest_ldl_max_fill", 20))
  max_flops <- as.numeric(getOption("eigencore.smallest_ldl_max_flops", 5e10))
  if (cost$lnz > max_fill * max(cost$nnz, 1) || cost$flops > max_flops) {
    return(no_route)
  }
  transform <- shift_invert(0, max_subspace = method$max_subspace)
  transform$auto_smallest_ldl <- TRUE
  transform$ldl_cost <- cost
  problem$transform <- transform
  list(problem = problem, method = transform, implicit = TRUE)
}

#' @keywords internal
#' Nonsymmetric smallest-magnitude targets (C41) with a factorisable source
#' (dense double or sparse CSC) route through shift-invert Arnoldi at
#' sigma = 0: the wanted values become the dominant ones of A^{-1}, where a
#' plain Krylov-Schur ranking by smallest magnitude converges slowly and can
#' settle on the wrong set. A singular A is retried with a small perturbed
#' shift at solve time. Matrix-free operators keep the direct Krylov-Schur
#' smallest-magnitude ranking.
auto_nonsymmetric_smallest_magnitude_shift_invert <- function(problem, method) {
  no_route <- list(problem = problem, method = method, implicit = FALSE)
  if (!is_auto_method(method) ||
      is_transform_method(problem$transform) ||
      !is.null(problem$metric) ||
      identical(problem$structure$kind, "hermitian") ||
      !inherits(problem$target, "eigencore_target") ||
      !identical(problem$target$kind, "smallest_magnitude")) {
    return(no_route)
  }
  source <- source_or_null(problem$A)
  factorisable <- (is.matrix(source) && is.double(source)) ||
    inherits(problem$A$metadata$matrix, "CsparseMatrix")
  if (!factorisable || !identical(problem$A$dtype, "double")) {
    return(no_route)
  }
  transform <- shift_invert(0, max_subspace = method$max_subspace)
  transform$perturb_on_singular <- TRUE
  problem$transform <- transform
  list(problem = problem, method = transform, implicit = TRUE)
}

#' @keywords internal
auto_tridiagonal_edge_shift_invert <- function(problem, method) {
  if (!is_auto_method(method) ||
      is_transform_method(problem$transform) ||
      !is.null(problem$metric) ||
      !identical(problem$structure$kind, "hermitian")) {
    return(list(problem = problem, method = method, implicit = FALSE, sigma = NULL))
  }

  target_kind <- if (inherits(problem$target, "eigencore_target")) {
    problem$target$kind
  } else {
    "largest"
  }
  if (!target_kind %in% c("largest", "smallest")) {
    return(list(problem = problem, method = method, implicit = FALSE, sigma = NULL))
  }

  A <- problem$A$metadata$matrix %||% source_or_null(problem$A)
  if (!(inherits(A, "CsparseMatrix") || inherits(A, "diagonalMatrix"))) {
    return(list(problem = problem, method = method, implicit = FALSE, sigma = NULL))
  }
  problem <- shift_invert_prepare_tridiagonal(problem)
  parts <- shift_invert_problem_tridiagonal_parts(problem)
  if (is.null(parts)) {
    return(list(problem = problem, method = method, implicit = FALSE, sigma = NULL))
  }

  sigma <- tridiagonal_edge_shift_sigma(parts, target_kind)
  if (is.null(sigma) || length(sigma) != 1L || !is.finite(sigma)) {
    return(list(problem = problem, method = method, implicit = FALSE, sigma = NULL))
  }

  transform <- shift_invert(sigma, max_subspace = method$max_subspace)
  problem$transform <- transform
  list(problem = problem, method = transform, implicit = TRUE, sigma = sigma)
}

#' @keywords internal
tridiagonal_gershgorin_bounds <- function(parts) {
  diag <- as.numeric(parts$diag)
  n <- length(diag)
  radius <- numeric(n)
  if (n > 1L) {
    offdiag <- abs(as.numeric(parts$upper))
    radius[seq_len(n - 1L)] <- radius[seq_len(n - 1L)] + offdiag
    radius[seq.int(2L, n)] <- radius[seq.int(2L, n)] + offdiag
  }
  lower <- min(diag - radius)
  upper <- max(diag + radius)
  list(lower = lower, upper = upper)
}

#' @keywords internal
tridiagonal_shift_pivot_ratio <- function(parts, sigma) {
  diag <- as.numeric(parts$diag) - as.numeric(sigma)
  lower <- as.numeric(parts$lower)
  upper <- as.numeric(parts$upper)
  n <- length(diag)
  denom <- numeric(n)
  cprime <- numeric(max(n - 1L, 0L))
  if (n < 1L || length(sigma) != 1L || !is.finite(sigma)) {
    return(NA_real_)
  }
  if (abs(diag[[1L]]) <= .Machine$double.eps) {
    return(0)
  }
  denom[[1L]] <- diag[[1L]]
  if (n > 1L) {
    cprime[[1L]] <- upper[[1L]] / denom[[1L]]
    for (i in seq.int(2L, n)) {
      denom[[i]] <- diag[[i]] - lower[[i - 1L]] * cprime[[i - 1L]]
      if (abs(denom[[i]]) <= .Machine$double.eps) {
        return(0)
      }
      if (i < n) {
        cprime[[i]] <- upper[[i]] / denom[[i]]
      }
    }
  }
  abs_denom <- abs(denom)
  max_abs <- max(abs_denom)
  if (!is.finite(max_abs) || max_abs <= 0) {
    return(NA_real_)
  }
  min(abs_denom) / max_abs
}

#' @keywords internal
tridiagonal_edge_shift_sigma <- function(parts, target_kind) {
  bounds <- tridiagonal_gershgorin_bounds(parts)
  diag <- as.numeric(parts$diag)
  offdiag <- abs(as.numeric(parts$upper))
  scale <- max(1, abs(bounds$lower), abs(bounds$upper), abs(diag), offdiag)
  span <- max(bounds$upper - bounds$lower, scale)
  margin <- max(1e-8 * span, 10 * sqrt(.Machine$double.eps) * scale)
  multipliers <- c(1, 10, 100, 1000, 10000)
  stable_enough <- function(sigma) {
    ratio <- tridiagonal_shift_pivot_ratio(parts, sigma)
    is.finite(ratio) && ratio > sqrt(.Machine$double.eps)
  }

  candidates <- if (identical(target_kind, "smallest")) {
    c(
      if (bounds$lower >= 0 && abs(bounds$lower) <= margin) 0 else numeric(),
      bounds$lower - margin * multipliers
    )
  } else if (identical(target_kind, "largest")) {
    c(
      if (bounds$upper <= 0 && abs(bounds$upper) <= margin) 0 else numeric(),
      bounds$upper + margin * multipliers
    )
  } else {
    numeric()
  }

  candidates <- unique(as.numeric(candidates[is.finite(candidates)]))
  for (sigma in candidates) {
    if (stable_enough(sigma)) {
      return(sigma)
    }
  }
  NULL
}

#' @export
plan_solver.eigencore_svd_problem <- function(
    problem, rank, method = auto(), tol = 1e-8,
    vectors = c("both", "left", "right", "none"), certify = TRUE,
    allow_dense_fallback = c("auto", "never", "always"), ...) {
  rank <- validate_solution_count(rank, min(problem$A$dim), "rank")
  # Eigen-only methods used to plan as "lanczos"/"lobpcg" and then fail with
  # "Invalid eigencore plan (dispatch_unavailable): planned_method." (oracle
  # sweep); name the supported SVD methods instead.
  if (inherits(method, "eigencore_method") &&
      method$kind %in% c("lanczos", "lobpcg", "shift_invert")) {
    stop(method$kind, "() is an eigensolver method and is not supported for ",
         "SVD problems; use auto(), golub_kahan() or randomized().",
         call. = FALSE)
  }
  method_descriptor <- method
  planner_policy <- planner_policy_snapshot()
  vectors <- match.arg(vectors)
  allow_dense_fallback <- match.arg(allow_dense_fallback)
  execution <- new_plan_execution(
    "svd",
    tol = tol,
    vectors = vectors,
    certify = certify,
    allow_dense_fallback = allow_dense_fallback
  )
  source_matrix <- source_or_null(problem$A)
  is_dense_source <- is.matrix(source_matrix) && is.double(source_matrix)
  is_complex_dense_source <- is.matrix(source_matrix) && is.complex(source_matrix)
  is_native_csc <- native_kernel_kind(problem$A) %in%
    c("csc", "centered_scaled_csc")
  is_native_matrix_free_gk <- native_matrix_free_golub_kahan_available(problem$A)
  is_smallest_svd_target <- svd_target_is_smallest(problem$target)
  is_interior_svd_target <- svd_target_is_interior(problem$target)
  # C51: matrix-free smallest/interior SVD used to require exact Frobenius
  # metadata, because a certificate without an exact norm could never pass.
  # Certificates now scale by a certified two-norm lower bound (see
  # certificate_norms.R), so a plain apply/apply_adjoint operator can certify.
  chosen <- if (inherits(method, "eigencore_method") && method$kind != "auto") {
    if (identical(method$kind, "golub_kahan")) {
      if (is_smallest_svd_target && is_native_csc) {
        native_smallest_golub_kahan_label()
      } else if (is_smallest_svd_target && is_native_matrix_free_gk) {
        native_matrix_free_smallest_golub_kahan_label()
      } else if (is_interior_svd_target && is_native_csc) {
        native_interior_golub_kahan_label()
      } else if (is_interior_svd_target && is_native_matrix_free_gk) {
        native_matrix_free_interior_golub_kahan_label()
      } else if (is_native_csc || is_dense_source) {
        "native prototype Golub-Kahan"
      } else if (is_native_matrix_free_gk) {
        native_matrix_free_golub_kahan_label()
      } else {
        "prototype Golub-Kahan"
      }
    } else if (identical(method$kind, "randomized")) {
      if (native_dense_randomized_svd_supported(problem, method)) {
        native_dense_randomized_svd_label()
      } else if (native_csc_randomized_svd_supported(problem, method)) {
        native_csc_randomized_svd_label()
      } else {
        "reference randomized SVD prototype"
      }
    } else {
      method_label(method)
    }
  } else if (should_use_native_gram_svd(problem, method, rank = rank)) {
    "native certified Gram SVD special case"
  } else if (should_use_native_implicit_gram_svd(problem, method, rank = rank)) {
    native_implicit_gram_svd_label()
  } else if (should_use_native_retained_golub_kahan(problem, method, rank = rank)) {
    native_retained_golub_kahan_diagnostic_label()
  } else if (is_smallest_svd_target && is_native_csc && !is.null(problem$A$apply_adjoint)) {
    native_smallest_golub_kahan_label()
  } else if (is_smallest_svd_target && is_native_matrix_free_gk) {
    native_matrix_free_smallest_golub_kahan_label()
  } else if (is_interior_svd_target && is_native_csc && !is.null(problem$A$apply_adjoint)) {
    native_interior_golub_kahan_label()
  } else if (is_interior_svd_target && is_native_matrix_free_gk) {
    native_matrix_free_interior_golub_kahan_label()
  } else if (is_native_csc && !is.null(problem$A$apply_adjoint)) {
    "native prototype Golub-Kahan"
  } else if (is_native_matrix_free_gk) {
    native_matrix_free_golub_kahan_label()
  } else if (is.null(source_or_null(problem$A)) && !is.null(problem$A$apply_adjoint)) {
    "prototype Golub-Kahan"
  } else if (is_complex_dense_source) {
    native_dense_complex_svd_label()
  } else if (is_dense_source) {
    "native dense LAPACK SVD fallback"
  } else {
    "dense LAPACK SVD oracle (prototype fallback)"
  }
  reasons <- c(
    paste0("target: ", target_label(problem$target)),
    "rectangular SVD problem",
    if (!is.null(problem$A$apply_adjoint)) "adjoint is available" else "adjoint is missing",
    if (identical(chosen, "native certified Gram SVD special case")) {
      "bounded smaller-side normal problem with exact original-coordinate certification; explicit Gram is the production default"
    } else if (identical(chosen, native_implicit_gram_svd_label())) {
      "smaller-side normal operator solved by native thick-restart Lanczos without materializing the Gram matrix; exact original-coordinate certification"
    } else if (identical(chosen, native_retained_golub_kahan_diagnostic_label())) {
      "sparse explicit operator uses diagnostic native retained block Golub-Kahan with thick restart; not production-promoted"
    } else if (identical(chosen, native_matrix_free_golub_kahan_label()) ||
        identical(chosen, native_matrix_free_smallest_golub_kahan_label()) ||
        identical(chosen, native_matrix_free_interior_golub_kahan_label())) {
      "matrix-free operator uses a native Golub-Kahan callback cycle with native Ritz extraction; sparse/matrix-free performance promotion remains gated"
    } else if (identical(chosen, native_smallest_golub_kahan_label())) {
      "smallest-SVD target uses a native Golub-Kahan cycle with exact two-sided certification"
    } else if (identical(chosen, native_interior_golub_kahan_label())) {
      "nearest-SVD target uses a native full-subspace Golub-Kahan cycle without densifying the original operator"
    } else if (identical(chosen, native_dense_randomized_svd_label())) {
      "dense randomized request uses the native QR range/subspace/projected-core controller with exact residual certification"
    } else {
      "default avoids normal equations"
    },
    operator_kernel_reason(problem$A)
  )
  fallback <- if (identical(chosen, "native certified Gram SVD special case")) {
    paste(
      "opt-in implicit candidate retries explicit Gram;",
      "native Golub-Kahan if Gram remains uncertified"
    )
  } else if (identical(chosen, native_implicit_gram_svd_label())) {
    "native Golub-Kahan if the implicit Gram result remains uncertified"
  } else if (identical(chosen, native_matrix_free_golub_kahan_label()) ||
      identical(chosen, native_matrix_free_smallest_golub_kahan_label()) ||
      identical(chosen, native_matrix_free_interior_golub_kahan_label())) {
    "dense oracle prototype if native callback boundary is unsupported"
  } else if (grepl("prototype Golub-Kahan", chosen, fixed = TRUE)) {
    "dense oracle prototype if unsupported"
  } else if (identical(chosen, native_retained_golub_kahan_diagnostic_label())) {
    "native prototype Golub-Kahan if retained restart is unsupported"
  } else if (identical(chosen, native_dense_randomized_svd_label())) {
    "reference randomized SVD prototype if dense native controller is unsupported"
  } else {
    "dense oracle prototype"
  }
  controls <- svd_plan_controls(problem, rank = rank, method = method, chosen = chosen)
  plan <- new_plan(
    problem,
    k = rank,
    method = chosen,
    method_descriptor = method_descriptor,
    reasons = reasons,
    fallback = fallback,
    controls = controls,
    execution = execution,
    planner_policy = planner_policy
  )
  validate_or_route_svd_target_plan(
    problem,
    plan = plan,
    rank = rank,
    method = method,
    allow_dense_fallback = allow_dense_fallback
  )
}

#' @keywords internal
arnoldi_plan_controls <- function(problem, k, chosen, method = NULL) {
  n <- as.integer(problem$A$dim[1L])
  k <- as.integer(k)
  native_path <- identical(chosen, native_arnoldi_label()) ||
    identical(chosen, native_refined_arnoldi_label()) ||
    identical(chosen, native_matrix_free_arnoldi_label())
  refined_native_path <- identical(chosen, native_refined_arnoldi_label())
  matrix_free_native_path <- identical(chosen, native_matrix_free_arnoldi_label())
  default_restarts <- if (native_path) 5L else 0L
  max_restarts <- getOption("eigencore.arnoldi_max_restarts", default_restarts)
  max_restarts <- as.integer(max_restarts)
  if (length(max_restarts) != 1L || is.na(max_restarts) || max_restarts < 0L) {
    max_restarts <- default_restarts
  }
  # Native paths (dense, sparse, matrix-free) all run the restarted
  # Krylov-Schur Arnoldi with the ARPACK-style ncv default; dense inputs no
  # longer build an n-dimensional basis.
  requested_subspace <- method_requested_max_subspace(method, problem)
  max_subspace <- if (!is.null(requested_subspace)) {
    min(n, requested_subspace)
  } else if (native_path) {
    native_krylov_schur_default_ncv(n, k)
  } else {
    min(n, max(k + 8L, 2L * k + 4L))
  }
  list(
    max_subspace = max_subspace,
    # Adaptive Krylov-Schur growth limit for the default subspace only; a
    # requested max_subspace is used as given.
    max_subspace_limit = if (native_path && is.null(requested_subspace)) {
      native_krylov_schur_default_subspace_limit(n, k, max_subspace)
    } else {
      NULL
    },
    max_restarts = max_restarts,
    krylov_schur_max_iterations = if (native_path) {
      native_krylov_schur_default_maxit()
    } else {
      NULL
    },
    restart = if (matrix_free_native_path) {
      "native matrix-free Arnoldi callback restart budget"
    } else if (native_path) {
      "native Arnoldi cycle restart budget"
    } else {
      "reference Arnoldi restart budget"
    },
    ritz_extraction_native = native_path,
    arnoldi_extraction = if (refined_native_path) "refined_ritz" else "projected_ritz",
    refined_extraction_native = refined_native_path,
    krylov_schur = native_path,
    krylov_schur_status = if (native_path) {
      native_krylov_schur_status()
    } else {
      "not requested"
    },
    v2_issue = if (refined_native_path) "bd-01KTF6H41S9XDN286TR3V184P4" else NULL,
    certification_policy = "right residual certificate on original nonsymmetric eigenproblem"
  )
}

#' @keywords internal
operator_kernel_reason <- function(op) {
  storage <- op$metadata$storage %||% NULL
  if (identical(storage, "dgCMatrix")) {
    "built-in sparse CSC operator has native block apply"
  } else if (identical(storage, "centered_scaled_dgCMatrix")) {
    paste(
      "centered-plus-column-scaled CSC operator has a fused native block apply",
      "and direct native Golub-Kahan cycle without an R callback boundary"
    )
  } else if (identical(storage, "ddiMatrix")) {
    "built-in diagonal operator has native block apply"
  } else if (identical(storage, "complex_dense_matrix")) {
    "base complex dense source has native dense LAPACK decomposition kernels and native zgemm block apply"
  } else if (identical(storage, "native_composite")) {
    paste(
      "lazy algebra over native operators has a native composed-operator",
      "kernel; matrix-free native solvers apply it without R callbacks"
    )
  } else if (isTRUE(op$metadata$native)) {
    "built-in dense operator has native block apply"
  } else {
    "operator uses R-level apply path in current prototype"
  }
}

#' @keywords internal
new_plan <- function(problem, k, method, reasons, fallback = "dense oracle prototype",
                     controls = list(), method_descriptor = auto(),
                     execution = NULL, planner_policy = NULL) {
  if (is.null(execution)) {
    execution <- new_plan_execution(problem$type %||% "svd")
  }
  if (is.null(planner_policy)) {
    planner_policy <- planner_policy_snapshot()
  }
  execution$dense_fallback_budget_bytes <-
    planner_policy[["eigencore.dense_fallback_mb"]] * 1e6
  identities <- if (inherits(problem, c("eigencore_eigen_problem", "eigencore_svd_problem"))) {
    operator_identity(problem)
  } else if (!is.null(problem$A)) {
    list(A = operator_identity(problem$A))
  } else {
    list()
  }
  controls <- deep_copy_record(controls)
  planner_policy <- deep_copy_record(planner_policy)
  execution <- deep_copy_record(execution)
  serialization <- new_plan_serialization(
    identities,
    method,
    method_descriptor = method_descriptor,
    controls = controls,
    execution = execution,
    planner_policy = planner_policy
  )
  plan <- list(
    schema_version = 1L,
    problem = problem,
    problem_type = problem$type,
    requested = as.integer(k),
    method_descriptor = method_descriptor,
    planned_method = method,
    method = method,
    target = target_label(problem$target),
    reasons = reasons,
    fallback = fallback,
    controls = controls,
    execution = execution,
    planner_policy = planner_policy,
    operator_identity = identities,
    serialization = serialization,
    memory = new_memory_record(
      list(
        problem = problem,
        controls = controls,
        policy = planner_policy,
        metadata = list(
          schema_version = 1L,
          method_descriptor = method_descriptor,
          execution = execution,
          serialization = serialization
        )
      )
    )
  )
  class(plan) <- "eigencore_plan"
  plan
}

#' @keywords internal
lanczos_plan_controls <- function(problem, k, method, chosen) {
  if (!grepl("Lanczos", chosen, fixed = TRUE)) {
    return(list())
  }
  is_lanczos_method <- inherits(method, "eigencore_method") &&
    identical(method$kind, "lanczos")
  requested_subspace <- method_requested_max_subspace(method, problem)
  promoted <- if (is_lanczos_method) NULL else promoted_block_lanczos_controls(problem, k)
  block <- if (is_lanczos_method) {
    method$block %||% 1L
  } else {
    promoted$block %||% 1L
  }
  block <- as.integer(block)
  n <- problem$A$dim[1L]
  is_shift_invert <- inherits(problem$transform, "eigencore_method") &&
    identical(problem$transform$kind, "shift_invert")
  max_restarts <- if (is_lanczos_method) method$max_restarts else NULL
  max_restarts <- as.integer(max_restarts %||% 100L)
  max_subspace <- if (is.null(requested_subspace)) {
    if (is_shift_invert) {
      default_shift_invert_max_subspace(n, k)
    } else if (!is.null(promoted$max_subspace)) {
      promoted$max_subspace
    } else if (block > 1L) {
      source <- source_or_null(problem$A)
      dense_full_n <- as.integer(getOption("eigencore.block_dense_full_subspace_max_n", 256L))
      if (length(dense_full_n) != 1L || is.na(dense_full_n) || dense_full_n < 1L) {
        dense_full_n <- 256L
      }
      if (is.matrix(source) && is.double(source) && n <= dense_full_n) {
        n
      } else {
        default_block_lanczos_max_subspace(k, block)
      }
    } else if (startsWith(chosen, "reference Hermitian Lanczos")) {
      # Unrestarted reference Lanczos: the subspace is the whole iteration.
      max(as.integer(k) + 1L, 3L * as.integer(k) + 20L)
    } else {
      default_lanczos_max_subspace(k, n, op = problem$A)
    }
  } else {
    as.integer(requested_subspace)
  }
  max_subspace <- min(n, max_subspace)
  reorthogonalize <- if (is_lanczos_method) {
    isTRUE(method$reorthogonalize)
  } else {
    TRUE
  }
  check_stride <- if (is_lanczos_method) {
    as.integer(method$check_stride %||% 0L)
  } else {
    0L
  }
  controls <- list(
    block = block,
    max_subspace = max_subspace,
    max_restarts = max_restarts,
    check_stride = check_stride,
    reorthogonalize = reorthogonalize
  )
  if (is_shift_invert) {
    controls <- c(controls, list(
      transform = "shift_invert",
      transformed_operator_target = "largest_magnitude",
      eigenvalue_recovery = "lambda = sigma + 1 / mu",
      certified_in_original_coordinates = TRUE,
      certification_policy = "residual certificate on original eigenproblem"
    ))
  }
  controls
}

#' @keywords internal
auto_scalar_lanczos_controls <- function(problem, k, controls, edge_trial = FALSE) {
  op <- problem$A
  n <- op$dim[1L]
  if (n < 512L || !problem$target$kind %in% c("largest", "smallest", "largest_magnitude")) {
    return(controls)
  }
  if (k == 1L && is.matrix(source_or_null(op)) && isTRUE(dense_exact_symmetric_flag(op))) {
    # The scalar edge trial needs one basis and a tridiagonal projection.
    # Keep the additional basis within 8 MiB. The ordinary thick-restart
    # route also respects this ceiling if the trial fails.
    trial <- isTRUE(edge_trial) && n <= 32768L
    # On large problems a late correction can otherwise repeat the
    # whole search in the ordinary solver. Keep the same byte budget.
    ceiling <- if (!trial) 96L else if (n < 2048L) 192L else 320L
    controls$max_subspace <- as.integer(min(ceiling, controls$max_subspace + floor(2^20 / n)))
    controls$check_stride <- if (trial) 4L else 10L
    controls$dense_edge <- TRUE
    if (trial) controls$edge_trial <- TRUE
  }
  if (k >= 6L && 3 * k + 20 < n && lanczos_cheap_sparse_apply(op, n) &&
      (isTRUE(op$metadata$symmetric_storage) ||
       is_square_symmetric(op$metadata$matrix, tol = 0))) {
    # Start at 3k + 20, shrink as pairs lock and grow only after a stall.
    # The two extra n-by-width arrays together cost at most 32 MiB above
    # the fixed-width plan. The native sweep always respects this ceiling.
    controls$max_subspace <- as.integer(min(n - 1, 6 * k + 20,
      controls$max_subspace + floor(2^21 / n)))
    controls$adaptive_sparse <- TRUE
  }
  controls
}

#' @keywords internal
#' Default active subspace for scalar thick-restart Lanczos. C43 benchmarked
#' the ARPACK `ncv = max(2k + 1, 20)` sizing against larger subspaces
#' (sparse n = 20000 LA/SA/LM at k = 10 and k = 30, dense n = 1500): the
#' native kernel's per-restart cost grows slowly with m, so 2k + 1 was the
#' slowest choice (up to 1.5x), m in 30..50 was within noise for k = 10, and
#' larger subspaces won at k = 30. `3k + 20` stays the default for dense
#' and other operators whose apply costs more than a reorthogonalisation pass.
#'
#' P24: this is the fixed-width baseline. Eligible automatic scalar plans
#' can increase this limit in auto_scalar_lanczos_controls(). Both decisions
#' use the same row-density threshold, so setting it to zero disables the
#' sparse adjustment on nonempty matrices.
#' For a sparse (CSC) operator with few nonzeros per row the apply is
#' cheap and the full reorthogonalisation against the m basis vectors (two
#' memory passes over an n x m block per step) dominates the cost, so the
#' ARPACK/RSpectra sizing `max(2k + 1, 20)` is faster: on random sparse
#' n = 20000 (5 nonzeros per row, single thread) it cut CPU time by about
#' 20% at k = 10 (fewer matvecs too), 30% at k = 20 and 40% at k = 40, and
#' about 35% at n = 40000, k = 10.
default_lanczos_max_subspace <- function(k, n, op = NULL) {
  k <- as.integer(k)
  if (lanczos_cheap_sparse_apply(op, n)) {
    return(min(as.integer(n), max(k + 1L, 2L * k + 1L, 20L)))
  }
  min(as.integer(n), max(k + 1L, 3L * k + 20L))
}

#' @keywords internal
#' TRUE for a CSC operator with at most
#' getOption("eigencore.lanczos_sparse_row_nnz", 64) nonzeros per row on
#' average (P24).
lanczos_cheap_sparse_apply <- function(op, n) {
  if (!inherits(op, "eigencore_operator") ||
      !identical(op$metadata$storage %||% NULL, "dgCMatrix")) {
    return(FALSE)
  }
  A <- op$metadata$matrix
  if (!inherits(A, "dgCMatrix") || !(n > 0)) {
    return(FALSE)
  }
  limit <- suppressWarnings(as.numeric(getOption("eigencore.lanczos_sparse_row_nnz", 64)))
  if (length(limit) != 1L || !is.finite(limit)) {
    limit <- 64
  }
  length(methods::slot(A, "x")) / n <= limit
}

#' @keywords internal
#' Default Krylov subspace for Hermitian shift-invert Lanczos.
default_shift_invert_max_subspace <- function(n, k) {
  min(as.integer(n), max(20L, 4L * as.integer(k) + 20L))
}

#' @keywords internal
#' The subspace size a method descriptor (or a shift-invert transform the
#' planner attached to the problem) requests, or NULL for the route default.
method_requested_max_subspace <- function(method, problem = NULL) {
  transform <- if (is.null(problem)) NULL else problem$transform
  if (is_transform_method(transform) && !is.null(transform$max_subspace)) {
    return(as.integer(transform$max_subspace))
  }
  if (inherits(method, "eigencore_method") &&
      method$kind %in% c("auto", "lanczos", "golub_kahan", "shift_invert") &&
      !is.null(method$max_subspace)) {
    return(as.integer(method$max_subspace))
  }
  NULL
}

#' @keywords internal
#' `maxit` is an iteration limit. A method descriptor that carries its own
#' iteration limit (`lanczos(max_restarts =)`, `lobpcg(maxit =)`) must agree
#' with it when both are supplied.
check_iteration_limit_conflict <- function(method, maxit) {
  if (is.null(maxit) || !inherits(method, "eigencore_method")) {
    return(invisible(NULL))
  }
  maxit <- as.integer(maxit)
  if (length(maxit) != 1L || is.na(maxit)) {
    return(invisible(NULL))
  }
  if (identical(method$kind, "lanczos") && !is.null(method$max_restarts) &&
      !identical(as.integer(method$max_restarts), maxit)) {
    stop(
      "maxit = ", maxit, " conflicts with lanczos(max_restarts = ",
      method$max_restarts, "); both set the thick-restart limit. ",
      "Supply only one (maxit is an iteration limit; the subspace size is ",
      "lanczos(max_subspace =)).",
      call. = FALSE
    )
  }
  if (identical(method$kind, "lobpcg") && !is.null(method$maxit) &&
      !identical(as.integer(method$maxit), maxit)) {
    stop(
      "maxit = ", maxit, " conflicts with lobpcg(maxit = ", method$maxit,
      "); supply only one.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' @keywords internal
#' Labels of Hermitian shift-invert routes that run one unrestarted Lanczos
#' cycle (native dense/tridiagonal kernels): `maxit` caps its Lanczos steps.
unrestarted_shift_invert_labels <- function() {
  c(
    native_dense_shift_invert_label(),
    native_dense_generalized_shift_invert_label(),
    native_tridiagonal_shift_invert_label(),
    native_tridiagonal_generalized_shift_invert_label()
  )
}

#' @keywords internal
#' Resolve the solve-level `maxit` (an iteration limit, never a subspace
#' size) into the chosen route's own limit and record what it means.
resolve_iteration_limit_controls <- function(controls, problem, chosen, maxit,
                                             method = NULL) {
  maxit <- if (is.null(maxit)) NULL else as.integer(maxit)
  is_shift_invert <- is_transform_method(problem$transform) &&
    identical(problem$transform$kind, "shift_invert")
  hermitian <- identical(problem$structure$kind, "hermitian")
  kind <- if (grepl("LOBPCG", chosen, fixed = TRUE)) {
    "lobpcg_iterations"
  } else if (chosen %in% shift_invert_arnoldi_labels() ||
             chosen %in% c(native_arnoldi_label(), native_refined_arnoldi_label(),
                           native_matrix_free_arnoldi_label(),
                           sparse_general_pencil_diagonal_arnoldi_label())) {
    "krylov_schur_restarts"
  } else if (identical(chosen, reference_arnoldi_label())) {
    "arnoldi_restart_cycles"
  } else if (is_shift_invert && hermitian &&
             chosen %in% unrestarted_shift_invert_labels()) {
    "lanczos_steps"
  } else if (is_shift_invert && hermitian && grepl("Lanczos", chosen, fixed = TRUE)) {
    "thick_restart_cycles"
  } else if (chosen %in% c(
    "native scalar thick-restart Hermitian Lanczos",
    "native block Hermitian Lanczos thick-restart candidate",
    "native block Hermitian Lanczos (thick restart, locking)",
    native_matrix_free_block_lanczos_label(),
    native_generalized_lanczos_label(),
    native_both_ends_lanczos_label()
  )) {
    "thick_restart_cycles"
  } else if (chosen %in% c(
    "reference Hermitian Lanczos (target unsupported by native path)",
    "reference Hermitian Lanczos (prototype/oracle fallback)",
    generalized_lanczos_label()
  )) {
    "lanczos_steps"
  } else {
    "not_applicable"
  }
  limit <- switch(
    kind,
    lobpcg_iterations = {
      controls$maxit <- as.integer(maxit %||% controls$maxit %||% 200L)
      controls$maxit
    },
    krylov_schur_restarts = {
      controls$krylov_schur_max_iterations <- as.integer(
        maxit %||% controls$krylov_schur_max_iterations %||%
          native_krylov_schur_default_maxit()
      )
      controls$krylov_schur_max_iterations
    },
    arnoldi_restart_cycles = {
      controls$max_restarts <- as.integer(maxit %||% controls$max_restarts %||% 0L)
      controls$max_restarts
    },
    thick_restart_cycles = {
      controls$max_restarts <- as.integer(maxit %||% controls$max_restarts %||% 100L)
      controls$max_restarts
    },
    lanczos_steps = {
      if (!is.null(maxit) && !is.null(controls$max_subspace)) {
        if (startsWith(chosen, "reference Hermitian Lanczos") &&
            is.null(method_requested_max_subspace(method, problem))) {
          # Unrestarted reference Lanczos: one iteration is one Lanczos step
          # and the subspace is the whole iteration, so without an explicit
          # max_subspace the step limit maxit sets the budget (it stops
          # early once converged). maxit used to only cap the 3k + 20
          # default, so raising it never bought more steps (F5).
          controls$max_subspace <- min(as.integer(problem$A$dim[1L]), maxit)
        } else {
          controls$max_subspace <- min(as.integer(controls$max_subspace), maxit)
        }
      }
      maxit %||% NA_integer_
    },
    NA_integer_
  )
  controls$iteration_limit <- as.integer(limit)
  controls$iteration_limit_kind <- kind
  controls
}

#' @keywords internal
lobpcg_plan_controls <- function(method, planner_policy = NULL) {
  is_lobpcg_method <- inherits(method, "eigencore_method") &&
    identical(method$kind, "lobpcg")
  default_maxit <- if (!is.null(planner_policy) &&
                       "eigencore.lobpcg_maxit" %in% names(planner_policy)) {
    planner_policy[["eigencore.lobpcg_maxit"]]
  } else {
    getOption("eigencore.lobpcg_maxit", 200L)
  }
  maxit <- if (is_lobpcg_method && !is.null(method$maxit)) {
    method$maxit
  } else {
    default_maxit
  }
  maxit <- as.integer(maxit)
  if (length(maxit) != 1L || is.na(maxit) || maxit < 1L) {
    maxit <- 200L
  }
  list(maxit = maxit)
}

#' @keywords internal
promoted_block_lanczos_controls <- function(problem, k) {
  if (is.null(k) || is.na(k) || length(k) != 1L) {
    return(NULL)
  }
  k <- as.integer(k)
  if (k < 16L || !is.null(problem$metric) ||
      !identical(problem$structure$kind, "hermitian") ||
      !native_lanczos_target_supported(problem$target)) {
    return(NULL)
  }

  n <- as.integer(problem$A$dim[1L])
  source <- source_or_null(problem$A)
  storage <- problem$A$metadata$storage %||% NULL
  dense_full_n <- as.integer(getOption("eigencore.block_dense_full_subspace_max_n", 256L))
  if (length(dense_full_n) != 1L || is.na(dense_full_n) || dense_full_n < 1L) {
    dense_full_n <- 256L
  }

  dense_max_fraction <- as.numeric(getOption("eigencore.dense_partial_lanczos_max_fraction", 0.25))
  if (length(dense_max_fraction) != 1L || is.na(dense_max_fraction) ||
      dense_max_fraction <= 0 || dense_max_fraction > 1) {
    dense_max_fraction <- 0.25
  }

  if (is.matrix(source) && is.double(source) && n <= dense_full_n &&
      (k / n) <= dense_max_fraction) {
    return(list(block = 2L, max_subspace = n))
  }
  # Sparse block auto-promotion is diagnostic-only until non-quick installed G1
  # gates are green. Explicit lanczos(block > 1) remains available.
  promote_sparse <- isTRUE(getOption("eigencore.promote_sparse_block_lanczos", FALSE))
  if (!promote_sparse) {
    return(NULL)
  }
  if (identical(storage, "dgCMatrix") && n >= 5000L) {
    block <- 4L
    return(list(
      block = block,
      max_subspace = min(n, max(default_block_lanczos_max_subspace(k, block), 16L * k))
    ))
  }
  if (identical(storage, "dgCMatrix") && n >= 500L) {
    block <- 2L
    return(list(
      block = block,
      max_subspace = min(n, default_block_lanczos_max_subspace(k, block))
    ))
  }
  NULL
}

#' @keywords internal
native_implicit_gram_svd_label <- function() {
  "native certified implicit Gram SVD (thick-restart Lanczos)"
}

#' @keywords internal
native_retained_golub_kahan_diagnostic_label <- function() {
  "diagnostic native retained Golub-Kahan SVD (thick restart; not production-promoted)"
}

#' @keywords internal
native_smallest_golub_kahan_label <- function() {
  "native certified smallest Golub-Kahan SVD"
}

#' @keywords internal
native_matrix_free_smallest_golub_kahan_label <- function() {
  "native certified smallest matrix-free Golub-Kahan callback SVD (exact-norm boundary)"
}

#' @keywords internal
native_interior_golub_kahan_label <- function() {
  "native full-subspace interior Golub-Kahan SVD"
}

#' @keywords internal
native_matrix_free_interior_golub_kahan_label <- function() {
  "native full-subspace interior matrix-free Golub-Kahan SVD (exact-norm boundary)"
}

#' @keywords internal
native_dense_randomized_svd_label <- function() {
  "native dense randomized SVD controller (QR, exact-certificate boundary)"
}

#' @keywords internal
native_csc_randomized_svd_label <- function() {
  "native sparse CSC randomized SVD controller (QR, exact-certificate boundary)"
}

#' @keywords internal
native_dense_randomized_svd_supported <- function(problem, method) {
  source_matrix <- source_or_null(problem$A)
  is_dense_source <- is.matrix(source_matrix) && is.double(source_matrix)
  kind <- svd_target_kind(problem$target)
  inherits(method, "eigencore_method") &&
    identical(method$kind, "randomized") &&
    is_dense_source &&
    identical(method$normalizer %||% "qr", "qr") &&
    kind %in% c("largest", "largest_magnitude")
}

#' @keywords internal
native_csc_randomized_svd_supported <- function(problem, method) {
  source_matrix <- source_or_null(problem$A) %||% problem$A$metadata$matrix
  is_csc_source <- inherits(source_matrix, "dgCMatrix")
  kind <- svd_target_kind(problem$target)
  inherits(method, "eigencore_method") &&
    identical(method$kind, "randomized") &&
    is_csc_source &&
    identical(method$normalizer %||% "qr", "qr") &&
    kind %in% c("largest", "largest_magnitude")
}

#' @keywords internal
svd_target_kind <- function(target) {
  if (inherits(target, "eigencore_target")) target$kind else "largest"
}

#' @keywords internal
svd_target_is_smallest <- function(target) {
  svd_target_kind(target) %in% c("smallest", "smallest_magnitude")
}

#' @keywords internal
svd_target_is_interior <- function(target) {
  identical(svd_target_kind(target), "nearest")
}

#' @keywords internal
svd_native_iterative_plan <- function(method_label) {
  method_label %in% c(
    "native prototype Golub-Kahan",
    native_smallest_golub_kahan_label(),
    native_interior_golub_kahan_label(),
    native_retained_golub_kahan_diagnostic_label(),
    native_matrix_free_golub_kahan_label(),
    native_matrix_free_smallest_golub_kahan_label(),
    native_matrix_free_interior_golub_kahan_label()
  )
}

#' @keywords internal
svd_target_plan_controls <- function(problem, chosen) {
  target <- problem$target %||% largest()
  kind <- svd_target_kind(target)
  family <- if (kind %in% c("largest", "largest_magnitude")) {
    "largest"
  } else if (kind %in% c("smallest", "smallest_magnitude")) {
    "smallest"
  } else if (identical(kind, "nearest")) {
    "interior"
  } else {
    "unsupported"
  }

  boundary <- if (identical(family, "interior") && grepl("dense", chosen, fixed = TRUE)) {
    "dense exact fallback"
  } else if (identical(chosen, "native certified Gram SVD special case") &&
      identical(family, "smallest")) {
    "native certified smallest SVD production boundary"
  } else if (identical(chosen, native_interior_golub_kahan_label()) ||
      identical(chosen, native_matrix_free_interior_golub_kahan_label())) {
    "native full-subspace interior SVD boundary"
  } else if (identical(family, "interior") && svd_native_iterative_plan(chosen)) {
    "unsupported native iterative interior SVD"
  } else if (identical(family, "interior")) {
    "reference/prototype interior selection"
  } else if (identical(family, "smallest") && grepl("dense", chosen, fixed = TRUE)) {
    "dense exact fallback"
  } else if (identical(chosen, native_smallest_golub_kahan_label()) ||
      identical(chosen, native_matrix_free_smallest_golub_kahan_label())) {
    "native certified smallest SVD production boundary"
  } else if (identical(family, "smallest")) {
    "exact-certificate iterative smallest SVD boundary"
  } else {
    "largest singular-value surface"
  }

  list(
    svd_target_kind = kind,
    svd_target_family = family,
    svd_target_boundary = boundary,
    svd_target_issue = if (family %in% c("smallest", "interior")) {
      "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
    } else {
      NULL
    },
    svd_target_closed_decision_issue = if (family %in% c("smallest", "interior")) {
      "bd-01KTEH6862GB19JJWX2M3FQP6T"
    } else {
      NULL
    },
    svd_target_certificate_policy = "exact two-sided residual certificate in original coordinates"
  )
}

#' @keywords internal
svd_plan_controls <- function(problem, rank, method, chosen) {
  dims <- as.integer(problem$A$dim)
  rank <- min(as.integer(rank), min(dims))
  target_controls <- svd_target_plan_controls(problem, chosen)
  if (inherits(method, "eigencore_method") && identical(method$kind, "randomized")) {
    oversample <- max(0L, as.integer(method$oversample %||% 10L))
    n_iter <- max(0L, as.integer(method$n_iter %||% 2L))
    normalizer <- method$normalizer %||% "qr"
    if (!normalizer %in% c("qr", "lu", "none")) {
      normalizer <- "qr"
    }
    sample_dimension <- min(min(dims), rank + oversample)
    return(c(target_controls, list(
      oversample = oversample,
      n_iter = n_iter,
      sample_dimension = sample_dimension,
      normalizer = normalizer,
      approximate = TRUE,
      auto_selected = FALSE,
      refine = isTRUE(method$refine),
      randomized_controller = if (identical(chosen, native_dense_randomized_svd_label())) {
        "native_dense_qr"
      } else if (identical(chosen, native_csc_randomized_svd_label())) {
        "native_csc_qr"
      } else {
        "reference_control"
      },
      randomized_controller_native = chosen %in% c(
        native_dense_randomized_svd_label(),
        native_csc_randomized_svd_label()
      ),
      randomized_controller_issue = "bd-01KTEPZ7TP4Q3J1WA83XZH6A05",
      randomized_controller_boundary = if (identical(chosen, native_dense_randomized_svd_label())) {
        "dense QR randomized native controller with R result construction"
      } else if (identical(chosen, native_csc_randomized_svd_label())) {
        "sparse CSC QR randomized native controller with R result construction"
      } else {
        "reference-control randomized SVD prototype"
      },
      certification_policy = if (isTRUE(method$refine)) {
        "residual certificate, with deterministic refinement when needed"
      } else {
        "residual certificate only; stochastic sketch is not sufficient to pass"
      },
      certification_refinement = "native Gram SVD when available and randomized certificate fails"
    )))
  }

  if (identical(chosen, "native certified Gram SVD special case")) {
    controls <- c(
      target_controls,
      gram_svd_plan_controls(dims, rank, problem$target)
    )
    if (identical(target_controls$svd_target_family, "smallest")) {
      controls$promotion_status <- "production_smallest_gram_certified"
      controls$promotion_gate <- "post_v1_svd_smallest_surface"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTEH6862GB19JJWX2M3FQP6T"
      controls$promotion_requires <- c(
        "small-side Gram dimension passes explicit materialization gate",
        "exact two-sided certificate passes",
        "original sparse operator is not densified"
      )
    }
    return(controls)
  }

  if (identical(chosen, native_implicit_gram_svd_label())) {
    requested_max_subspace <- method_requested_max_subspace(method)
    if (!is.null(requested_max_subspace)) {
      target_controls$max_subspace <- min(min(dims), requested_max_subspace)
    }
    return(target_controls)
  }

  if (grepl("Golub-Kahan", chosen, fixed = TRUE)) {
    is_gk <- inherits(method, "eigencore_method") && identical(method$kind, "golub_kahan")
    is_auto <- inherits(method, "eigencore_method") && identical(method$kind, "auto")
    native_kind <- native_kernel_kind(problem$A)
    is_native_csc <- native_kind %in% c("csc", "centered_scaled_csc")
    is_fused_centered_scaled_csc <- identical(native_kind, "centered_scaled_csc")
    is_native_matrix_free <- identical(chosen, native_matrix_free_golub_kahan_label()) ||
      identical(chosen, native_matrix_free_smallest_golub_kahan_label()) ||
      identical(chosen, native_matrix_free_interior_golub_kahan_label())
    requested_max_subspace <- method_requested_max_subspace(method)
    method_reorthogonalize <- if (is_gk) {
      isTRUE(method$reorthogonalize)
    } else if (is_auto && is_native_csc && identical(chosen, "native prototype Golub-Kahan")) {
      FALSE
    } else {
      TRUE
    }
    default_initial_subspace <- default_golub_kahan_initial_subspace(
      dims,
      rank,
      reorthogonalize = method_reorthogonalize
    )
    initial_max_subspace <- if (is.null(requested_max_subspace)) {
      default_initial_subspace
    } else {
      min(min(dims), as.integer(requested_max_subspace))
    }
    controls <- c(target_controls, list(
      adaptive_subspace = is.null(requested_max_subspace),
      initial_max_subspace = initial_max_subspace,
      reorthogonalize = method_reorthogonalize,
      requires_adjoint = TRUE,
      default_normal_equations = FALSE
    ))
    if (is_fused_centered_scaled_csc) {
      controls$fused_centered_scaled_csc <- TRUE
      controls$matrix_free_native <- FALSE
      controls$callback_boundary <- FALSE
      controls$operator_norm <- "exact centered-and-scaled CSC Frobenius metadata"
      controls$promotion_status <- "production_fused_centered_scaled_csc"
      controls$promotion_gate <- "v1.2_sparse_pca_fused_operator"
      controls$promotion_gate_issue <- "bd-01KXNNKHB7XJFFHE0BDYTDVQQ2"
      controls$promotion_requires <- c(
        "forward and adjoint block oracles pass for alpha and beta",
        "exact non-estimated norm certificate passes",
        "centered matrix is never materialized",
        "native Golub-Kahan hot loop has no R callback boundary"
      )
    }
    if (identical(chosen, native_retained_golub_kahan_diagnostic_label())) {
      controls$retained_restart <- TRUE
      controls$thick_restart <- TRUE
      controls$restart_policy <- "native Ritz-plus-random retained restart"
      controls$cached_av_retention <- FALSE
      controls$promotion_status <- "diagnostic_only"
      controls$promotion_gate <- "post_v1_svd_hard_surface"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTE8J9SF16Y1832D8HQQ9KEC"
      controls$promotion_requires <- c(
        "general sparse and matrix-free rows pass strict installed gates",
        "time-to-certified-answer beats certified RSpectra/irlba baselines",
        "memory is no worse than the best certified reference",
        "exact two-sided SVD certificates pass",
        "planner label remains diagnostic until gates pass"
      )
    }
    if (is_native_matrix_free) {
      controls$matrix_free_native <- TRUE
      controls$callback_boundary <- TRUE
      controls$promotion_status <- "callback_boundary_native"
      controls$promotion_gate <- "post_v1_operator_sidecars"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTE8J9SF16Y1832D8HQQ9KEC"
      controls$promotion_requires <- c(
        "operator-sidecar gate passes with native label and exact two-sided certificate",
        "general sparse and matrix-free rows still require strict installed time and memory gates",
        "do not reuse this callback-boundary label as a production sparse SVD promotion"
      )
    }
    if (identical(chosen, native_smallest_golub_kahan_label())) {
      controls$promotion_status <- "production_smallest_certified"
      controls$promotion_gate <- "post_v1_svd_smallest_surface"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTEH6862GB19JJWX2M3FQP6T"
      controls$promotion_requires <- c(
        "exact two-sided certificate passes",
        "no sparse densification is required",
        "nearest/interior SVD remains a separate future-scope boundary"
      )
    }
    if (identical(chosen, native_interior_golub_kahan_label())) {
      controls$promotion_status <- "production_interior_full_subspace"
      controls$promotion_gate <- "post_v1_svd_interior_surface"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTEH6862GB19JJWX2M3FQP6T"
      controls$full_subspace_interior <- TRUE
      controls$promotion_requires <- c(
        "exact two-sided certificate passes",
        "native Golub-Kahan reaches the full smaller subspace",
        "no sparse densification is required"
      )
    }
    if (identical(chosen, native_matrix_free_smallest_golub_kahan_label())) {
      controls$promotion_status <- "production_smallest_callback"
      controls$promotion_gate <- "post_v1_svd_smallest_surface"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTEH6862GB19JJWX2M3FQP6T"
      controls$requires_nonestimated_norm_scale <- FALSE
      controls$promotion_requires <- c(
        "exact two-sided certificate passes against a certified two-norm lower bound (scale_is_estimate = FALSE)",
        "nearest/interior SVD remains a separate future-scope boundary"
      )
    }
    if (identical(chosen, native_matrix_free_interior_golub_kahan_label())) {
      controls$promotion_status <- "production_interior_callback_full_subspace"
      controls$promotion_gate <- "post_v1_svd_interior_surface"
      controls$promotion_gate_issue <- "bd-01KTE8G6RYE4RD5F6CN7SNKKC6"
      controls$closed_decision_issue <- "bd-01KTEH6862GB19JJWX2M3FQP6T"
      controls$requires_nonestimated_norm_scale <- FALSE
      controls$full_subspace_interior <- TRUE
      controls$promotion_requires <- c(
        "native Golub-Kahan reaches the full smaller subspace",
        "exact two-sided certificate passes against a certified two-norm lower bound (scale_is_estimate = FALSE)"
      )
    }
    if (!is.null(requested_max_subspace)) {
      controls$max_subspace <- min(min(dims), as.integer(requested_max_subspace))
    }
    return(controls)
  }

  if (grepl("dense", chosen, fixed = TRUE)) {
    return(c(target_controls, list(
      dense_fallback_mb = getOption("eigencore.dense_fallback_mb", 256),
      certification = "original dense coordinates",
      svd_dense_fallback_exact = TRUE
    )))
  }

  target_controls
}

#' @keywords internal
default_golub_kahan_initial_subspace <- function(dims, rank, reorthogonalize = TRUE) {
  dims <- as.integer(dims)
  rank <- as.integer(rank)
  limit <- min(dims)
  base <- max(rank + 1L, 4L * rank + 20L)
  if (!isTRUE(reorthogonalize)) {
    base <- max(base, 9L * rank)
  } else if (dims[[2L]] > dims[[1L]]) {
    base <- max(base, 8L * rank + 20L)
  }
  min(limit, as.integer(base))
}

#' @export
print.eigencore_plan <- function(x, ...) {
  cat("eigencore solver plan\n")
  cat("  problem:", x$problem_type, "\n")
  cat("  requested:", x$requested, "\n")
  cat("  target:", x$target, "\n")
  cat("  method:", x$method, "\n")
  cat("  reasons:\n")
  for (reason in x$reasons) {
    cat("   -", reason, "\n")
  }
  if (length(x$controls)) {
    cat("  controls:\n")
    for (nm in names(x$controls)) {
      cat("   -", nm, ":", x$controls[[nm]], "\n")
    }
  }
  cat("  fallback:", x$fallback, "\n")
  invisible(x)
}

#' @keywords internal
validate_solution_count <- function(k, limit, name) {
  if (!is.numeric(k) || length(k) != 1L || is.na(k) || k != round(k)) {
    stop(name, " must be a single whole number.", call. = FALSE)
  }
  k <- as.integer(k)
  if (k < 1L || k > limit) {
    stop(name, " must be between 1 and ", limit, ", got ", k, ".",
         call. = FALSE)
  }
  k
}

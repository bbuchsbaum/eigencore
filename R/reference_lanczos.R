# Thick-restart Lanczos needs k + block subspace columns. When the operator
# dimension itself is too small (k = n, or k close to n with a block), the
# old "max_subspace must be at least k + 1" named an argument the caller
# never set (oracle sweep: k = n on sparse input with auto()).
#' @keywords internal
stop_lanczos_subspace_exhausted <- function(k, n, block, m_max) {
  k <- as.integer(k)
  need <- k + as.integer(block)
  if (m_max >= n) {
    stop("k = ", k, " needs a Krylov subspace of ", need, " columns",
         if (block > 1L) paste0(" (k + block, block = ", block, ")"),
         ", more than the operator dimension n = ", n, ". For (nearly) all ",
         "eigenpairs use eig_full(), a dense matrix with method = auto(), or ",
         "allow_dense_fallback = \"always\"",
         if (block > 1L) "; or a smaller block", ".", call. = FALSE)
  }
  if (block > 1L) {
    stop("max_subspace must be at least k + block for block thick-restart Lanczos.",
         call. = FALSE)
  }
  stop("max_subspace must be at least k + 1.", call. = FALSE)
}

#' @keywords internal
default_block_lanczos_max_subspace <- function(k, block) {
  k <- as.integer(k)
  block <- as.integer(block)
  k_term <- if (k >= 16L) {
    8L * k
  } else {
    6L * k + 10L
  }
  max(k_term, 6L * block + 20L)
}

#' @keywords internal
reference_lanczos_hermitian <- function(op, k, target = largest(), tol = 1e-8,
                                        maxit = NULL, vectors = TRUE,
                                        reorthogonalize = TRUE, start = NULL) {
  op <- as_operator(op)
  if (op$dim[1L] != op$dim[2L]) {
    stop("Hermitian Lanczos requires a square operator.", call. = FALSE)
  }
  if (!identical(op$structure$kind, "hermitian")) {
    stop("Hermitian Lanczos requires an operator with hermitian() structure.", call. = FALSE)
  }

  n <- op$dim[1L]
  controls <- reference_scalar_subspace_controls(
    requested = k,
    requested_name = "k",
    limit = n,
    maxit = maxit,
    default_maxit = function(k) max(20L, 4L * k + 20L)
  )
  k <- controls$requested
  maxit <- controls$maxit

  # Complex Hermitian operators run the same recurrence in complex
  # arithmetic: alpha_j = Re(q_j^H A q_j) and beta_j = ||z|| stay real, so the
  # projected matrix is the same real tridiagonal T; the basis Q is complex.
  complex_op <- identical(op$dtype %||% "double", "complex")
  Q <- matrix(if (complex_op) 0i else 0, n, maxit)
  alpha <- numeric(maxit)
  beta <- numeric(maxit)
  q_prev <- if (complex_op) complex(n) else numeric(n)
  q <- if (is.null(start)) {
    if (complex_op) {
      complex(real = stats::rnorm(n), imaginary = stats::rnorm(n))
    } else {
      stats::rnorm(n)
    }
  } else {
    start <- as.matrix(start)[, 1L]
    start <- if (complex_op) as.complex(start) else as.numeric(start)
    if (length(start) != n || !all(is.finite(start))) {
      stop("reference Hermitian Lanczos start vector must be length ", n,
           " and finite.", call. = FALSE)
    }
    start
  }
  q_norm <- sqrt(sum(Mod(q)^2))
  if (q_norm == 0) {
    q[1L] <- 1
    q_norm <- 1
  }
  q <- q / q_norm

  nops <- 0L
  certification_block_calls <- 0L
  certification_operator_columns <- 0L
  final <- NULL
  final_iteration <- NA_integer_
  iterations <- 0L
  reorth_workspace <- if (complex_op) NULL else basis_workspace(n, maxit, 1L)

  for (j in seq_len(maxit)) {
    iterations <- j
    Q[, j] <- q
    z <- apply_operator(op, matrix(q, n, 1L))[, 1L]
    nops <- nops + 1L

    if (j > 1L) {
      z <- z - beta[[j - 1L]] * q_prev
    }
    alpha[[j]] <- if (complex_op) Re(sum(Conj(q) * z)) else sum(q * z)
    z <- z - alpha[[j]] * q

    if (isTRUE(reorthogonalize)) {
      Qj <- Q[, seq_len(j), drop = FALSE]
      z <- if (complex_op) {
        # Two-pass classical Gram-Schmidt with the Hermitian inner product.
        for (pass in 1:2) {
          z <- z - as.vector(Qj %*% (Conj(t(Qj)) %*% z))
        }
        z
      } else {
        reorthogonalize_against(matrix(z, n, 1L), Qj, passes = 2L, workspace = reorth_workspace)[, 1L]
      }
    }

    beta[[j]] <- sqrt(sum(Mod(z)^2))
    if (j >= k) {
      # Convergence test from the Lanczos relation A Q_j = Q_j T_j +
      # beta_j q_{j+1} e_j': the Ritz pair (theta_i, Q_j s_i) has residual
      # norm beta_j |e_j' s_i| (exact up to the basis orthogonality, which
      # reorthogonalisation maintains). It costs no operator applies; the
      # explicit residual certificate (k applies) runs only once this
      # bound reports convergence, and again at the end.
      if (reference_lanczos_ritz_bound_converged(op, alpha[seq_len(j)],
                                                 beta[seq_len(j)], k,
                                                 target, tol)) {
        final <- reference_lanczos_ritz(op, Q[, seq_len(j), drop = FALSE],
                                        alpha[seq_len(j)], beta[seq_len(j)],
                                        k, target, tol)
        final_iteration <- j
        certification_block_calls <- certification_block_calls +
          final$certification_operator_block_calls
        certification_operator_columns <- certification_operator_columns +
          final$certification_operator_columns
        if (all(final$certificate$converged)) {
          break
        }
      }
    }
    if (beta[[j]] <= max(100 * .Machine$double.eps, tol * 1e-3)) {
      break
    }

    q_prev <- q
    q <- z / beta[[j]]
  }

  if (is.null(final) || !identical(final_iteration, iterations)) {
    final <- reference_lanczos_ritz(op, Q[, seq_len(iterations), drop = FALSE],
                                    alpha[seq_len(iterations)], beta[seq_len(iterations)],
                                    k, target, tol)
    certification_block_calls <- certification_block_calls +
      final$certification_operator_block_calls
    certification_operator_columns <- certification_operator_columns +
      final$certification_operator_columns
  }
  if (!isTRUE(vectors)) {
    final$vectors <- NULL
  }
  final$iterations <- iterations
  final$matvecs <- nops
  final$operator_block_calls <- nops + certification_block_calls
  final$operator_columns <- nops + certification_operator_columns
  final$certification_operator_columns <- certification_operator_columns
  final
}

#' @keywords internal
dense_lanczos_spread <- function(op, A) {
  if (nrow(A) < 512L || !isTRUE(dense_exact_symmetric_flag(op))) return(NULL)
  frob <- two_norm_upper_bound(op)
  if (!is.finite(frob) || frob <= .Machine$double.xmin / .Machine$double.eps) return(NULL)
  center <- mean(diag(A))
  # ||A - cI||_F^2 = ||A||_F^2 - n c^2, c = trace(A)/n. Evaluate in
  # units of ||A||_F and allow for cancellation when A is nearly scalar.
  n <- nrow(A)
  variance <- 1 - n * (center / frob)^2
  spread <- frob * sqrt(max(0, variance) + 64 * n * .Machine$double.eps)
  if (!is.finite(spread)) return(NULL)
  c(center, spread)
}

#' @keywords internal
native_lanczos_hermitian <- function(op, k, target = largest(), tol = 1e-8,
                                     maxit = NULL, max_restarts = NULL,
                                     vectors = TRUE, start = NULL,
                                     check_stride = 0L, adaptive_sparse = FALSE,
                                     dense_edge = FALSE) {
  op <- as_operator(op)
  if (op$dim[1L] != op$dim[2L]) {
    stop("Native Hermitian Lanczos requires a square operator.", call. = FALSE)
  }
  if (!identical(op$structure$kind, "hermitian")) {
    stop("Native Hermitian Lanczos requires an operator with hermitian() structure.", call. = FALSE)
  }

  n <- op$dim[1L]
  m_max <- if (is.null(maxit)) {
    # 3k+20 suits small k; from k ~ 10 upward a 5k subspace measurably cuts
    # both matvecs and total time (e.g. general sparse n=20000, k=30:
    # 735 -> 534 matvecs, ~20% faster) by amortizing restarts.
    min(n, max(as.integer(k) + 1L, 3L * as.integer(k) + 20L, 5L * as.integer(k)))
  } else {
    min(n, as.integer(maxit))
  }
  if (m_max < as.integer(k) + 1L) {
    stop_lanczos_subspace_exhausted(k, n, 1L, m_max)
  }
  if (is.null(max_restarts)) {
    max_restarts <- 100L
  } else {
    max_restarts <- as.integer(max_restarts)
    if (max_restarts < 0L) {
      stop("max_restarts must be non-negative.", call. = FALSE)
    }
  }

  out <- native_block_lanczos_hermitian(
    op,
    k = k,
    target = target,
    tol = tol,
    maxit = m_max,
    block = 1L,
    max_restarts = max_restarts,
    vectors = vectors,
    full_subspace = FALSE,
    certificate_fallback = FALSE,
    start = start,
    check_stride = check_stride,
    adaptive_sparse = adaptive_sparse,
    dense_edge = dense_edge
  )
  out$restart$kind <- "thick_restart"
  if (is.data.frame(out$convergence_history)) {
    out$convergence_history$iteration <- out$convergence_history$m_active
    out$convergence_history$n_locked <- out$convergence_history$locked_after
  }
  # Adaptive CSC and the dense scalar trial measured the final residual
  # using a fresh application of the original operator in native code.
  if (!isTRUE(adaptive_sparse) && !isTRUE(out$restart$edge_trial$accepted) &&
      isTRUE(vectors) && !is.null(out$vectors)) {
    source <- source_or_null(op)
    Av <- if (is.matrix(source) && is.double(source)) {
      source %*% out$vectors
    } else {
      apply_operator(op, out$vectors)
    }
    residuals <- col_norms(Av - sweep(out$vectors, 2L, out$values, `*`))
    cert <- certify_eigen_operator_residuals(op, out$values, out$vectors,
                                             residuals, tol = tol)
    out$residuals <- cert$residuals
    out$backward_error <- cert$backward_error
    out$orthogonality <- cert$orthogonality
    out$certificate <- cert
    out$operator_block_calls <- (out$operator_block_calls %||% out$matvecs) + 1L
    out$operator_columns <- (out$operator_columns %||% out$matvecs) +
      ncol(out$vectors)
    out$certification_operator_columns <-
      (out$certification_operator_columns %||% 0L) + ncol(out$vectors)
  }
  out
}

#' @keywords internal
native_block_lanczos_hermitian <- function(op, k, target = largest(), tol = 1e-8,
                                           maxit = NULL, block = 2L,
                                           max_restarts = 100L,
                                           vectors = TRUE,
                                           full_subspace = TRUE,
                                           certificate_fallback = TRUE,
                                           start = NULL,
                                           check_stride = 0L, adaptive_sparse = FALSE,
                                           dense_edge = FALSE) {
  op <- as_operator(op)
  if (op$dim[1L] != op$dim[2L]) {
    stop("Native block Hermitian Lanczos requires a square operator.", call. = FALSE)
  }
  if (!identical(op$structure$kind, "hermitian")) {
    stop("Native block Hermitian Lanczos requires an operator with hermitian() structure.", call. = FALSE)
  }

  n <- op$dim[1L]
  block <- as.integer(block)
  if (length(block) != 1L || is.na(block) || block < 1L) {
    stop("native block Hermitian Lanczos requires block >= 1.", call. = FALSE)
  }
  check_stride <- as.integer(check_stride)
  if (length(check_stride) != 1L || is.na(check_stride) || check_stride < 0L) {
    stop("native block Hermitian Lanczos requires check_stride >= 0.", call. = FALSE)
  }
  m_max <- if (is.null(maxit)) {
    min(n, default_block_lanczos_max_subspace(k, block))
  } else {
    min(n, as.integer(maxit))
  }
  if (m_max < as.integer(k) + block) {
    stop_lanczos_subspace_exhausted(k, n, block, m_max)
  }
  max_restarts <- as.integer(max_restarts)
  if (length(max_restarts) != 1L || is.na(max_restarts) || max_restarts < 0L) {
    stop("max_restarts must be a non-negative integer.", call. = FALSE)
  }

  norm_A <- operator_norm_for_certificate_info(op)$value
  storage <- op$metadata$storage %||% NULL
  source <- source_or_null(op)
  target_kind <- lanczos_target_kind(target)
  if (isTRUE(full_subspace) && is.matrix(source) && is.double(source) && m_max >= n) {
    return(native_block_full_subspace_hermitian(
      op,
      k = k,
      target = target,
      tol = tol,
      block = block,
      max_subspace = m_max,
      max_restarts = max_restarts,
      vectors = vectors
    ))
  }

  if (is.null(start)) {
    start <- matrix(stats::rnorm(n * block), nrow = n, ncol = block)
  } else {
    start <- as.matrix(start)
    storage.mode(start) <- "double"
    if (nrow(start) != n || ncol(start) != block) {
      stop("native block Hermitian Lanczos start block must be ", n, " x ", block,
           " but is ", nrow(start), " x ", ncol(start), ".", call. = FALSE)
    }
  }
  trial <- NULL
  search_tol <- tol
  if (isTRUE(dense_edge) && k == 1L && block == 1L && target_kind %in% 1:3 &&
      n >= 512L && n <= 32768L && m_max <= 192L && is.matrix(source) &&
      is.double(source) && isTRUE(dense_exact_symmetric_flag(op)) &&
      isTRUE(norm_A >= 1e-90 && norm_A <= 1e90)) {
    factor <- inertia_edge_factor_allowed(n, target_kind)
    # Without an eigenvalue count a converged vector can still contain
    # a mixture of two close roots. Resolve its residual more tightly
    # before asking an independent probe to confirm the requested end.
    # This also applies to a retry with the ordinary solver.
    if (!factor) search_tol <- min(tol, max(128 * .Machine$double.eps, tol / 64))
    trial <- .Call(eigencore_lanczos_dense_edge, source, start, as.integer(m_max),
                   as.integer(target_kind), search_tol, norm_A,
                   dense_lanczos_spread(op, source), factor)
  }
  edge <- attr(trial, "edge_trial", exact = TRUE)
  iter <- if (isTRUE(edge$accepted)) {
    trial
  } else if (identical(storage, "dgCMatrix")) {
    A <- op$metadata$matrix
    .Call(
      "eigencore_block_thick_restart_lanczos_csc",
      methods::slot(A, "i"),
      methods::slot(A, "p"),
      methods::slot(A, "x"),
      methods::slot(A, "Dim"),
      as.integer(k),
      as.integer(m_max),
      as.integer(block),
      as.integer(target_kind),
      as.numeric(tol),
      as.integer(max_restarts),
      as.numeric(norm_A),
      start,
      as.integer(check_stride),
      isTRUE(adaptive_sparse),
      PACKAGE = "eigencore"
    )
  } else if (is.matrix(source) && is.double(source)) {
    .Call(
      "eigencore_block_thick_restart_lanczos_dense",
      source,
      as.integer(k),
      as.integer(m_max),
      as.integer(block),
      as.integer(target_kind),
      as.numeric(search_tol),
      as.integer(max_restarts),
      as.numeric(norm_A),
      start,
      as.integer(check_stride),
      dense_exact_symmetric_flag(op),
      if (k == 1L && block == 1L && check_stride > 0L) dense_lanczos_spread(op, source),
      PACKAGE = "eigencore"
    )
  } else if (native_matrix_free_block_lanczos_available(op)) {
    # Matrix-free Hermitian operator: drive the same native block thick-restart
    # kernel through the R apply closure. The kernel only applies A (Hermitian),
    # so a single apply closure suffices; residual certification below runs the
    # standard matrix-free path unchanged.
    .Call(
      "eigencore_block_thick_restart_lanczos_r_operator",
      as.integer(op$dim),
      op$apply,
      as.integer(k),
      as.integer(m_max),
      as.integer(block),
      as.integer(target_kind),
      as.numeric(tol),
      as.integer(max_restarts),
      as.numeric(norm_A),
      start,
      as.integer(check_stride),
      PACKAGE = "eigencore"
    )
  } else {
    stop("Native block Hermitian Lanczos currently supports dense double matrices, dgCMatrix, and real matrix-free Hermitian operators only.", call. = FALSE)
  }

  if (!is.null(edge) && !edge$accepted) {
    # The trial returns no usable pair. Charge its work to the ordinary
    # solver, which used the same starting vector.
    for (field in c("matvecs", "operator_columns", "operator_block_calls",
                    "iterations", "restarts", "operator_allocations", "operator_bytes_allocated",
                    "stage_seconds")) {
      iter[[field]] <- iter[[field]] + trial[[field]]
    }
    iter$restart_history$restart <- iter$restart_history$restart + trial$restarts
  }
  # The kernel returns pairs in lock order (e.g. 9, 7, 9 when a repeated
  # value locks late); present them in target order (C44). Locked pairs are
  # the kernel's first n_locked columns, so track where they land.
  locked <- seq_len(iter$n_locked %||% 0L)
  if (length(iter$values) > 1L) {
    perm <- order_indices(iter$values, target)
    if (!identical(perm, seq_along(iter$values))) {
      iter$values <- iter$values[perm]
      if (!is.null(iter$vectors)) {
        iter$vectors <- iter$vectors[, perm, drop = FALSE]
      }
      if (length(iter$residuals) == length(perm)) {
        iter$residuals <- iter$residuals[perm]
      }
      if (length(iter$converged) == length(perm)) {
        iter$converged <- iter$converged[perm]
      }
      locked <- which(perm %in% locked)
    }
  }
  values <- iter$values
  vec_matrix <- iter$vectors
  cert <- certify_eigen_operator_residuals(op, values, vec_matrix, iter$residuals, tol = tol)
  if (!isTRUE(vectors)) {
    vec_matrix <- NULL
  }
  ortho_passes <- as.integer(iter$ortho_passes %||% NA_integer_)
  locking_events <- as.integer(iter$locking_events %||% 0L)
  restarts_used <- as.integer(iter$restarts %||% 0L)
  operator_allocations <- as.numeric(iter$operator_allocations %||% NA_real_)
  operator_bytes_allocated <- as.numeric(iter$operator_bytes_allocated %||% NA_real_)
  stage_seconds <- iter$stage_seconds %||% numeric()
  restart_history <- iter$restart_history %||% NULL
  restart_history <- if (is.list(restart_history) && length(restart_history)) {
    data.frame(
      restart = as.integer(restart_history$restart),
      m_active = as.integer(restart_history$m_active),
      selected_count = as.integer(restart_history$selected_count),
      locked_before = as.integer(restart_history$locked_before),
      locked_after = as.integer(restart_history$locked_after),
      nconv_wanted = as.integer(restart_history$nconv_wanted),
      max_residual = as.numeric(restart_history$max_residual),
      max_backward_error = as.numeric(restart_history$max_backward_error)
    )
  } else {
    data.frame(
      restart = restarts_used,
      m_active = iter$m_active_final %||% NA_integer_,
      selected_count = NA_integer_,
      locked_before = NA_integer_,
      locked_after = iter$n_locked %||% sum(iter$converged),
      nconv_wanted = sum(iter$converged),
      max_residual = max(cert$residuals),
      max_backward_error = cert$max_backward_error
    )
  }

  block_restart <- list(
    kind = "block_thick_restart_candidate",
    implemented = TRUE,
    locking = "in_native_loop",
    locked = locked,
    locked_count = iter$n_locked %||% sum(iter$converged),
    restarts_used = restarts_used,
    max_restarts = max_restarts,
    max_subspace = m_max,
    final_active_subspace = iter$m_active_final %||% NA_integer_,
    block = block,
    check_stride = check_stride,
    ortho_passes = ortho_passes,
    locking_events = locking_events,
    operator_block_calls = iter$operator_block_calls %||% iter$matvecs,
    operator_columns = iter$operator_columns %||% iter$matvecs,
    certification_operator_columns =
      iter$certification_operator_columns %||% 0L,
    operator_allocations = operator_allocations,
    operator_bytes_allocated = operator_bytes_allocated,
    stage_seconds = stage_seconds,
    history = restart_history
  )

  if (!is.null(edge)) block_restart$edge_trial <- edge
  certificate_failed_orthogonality <- is.finite(cert$max_orthogonality_loss) &&
    is.finite(cert$orthogonality_tolerance) &&
    cert$max_orthogonality_loss > cert$orthogonality_tolerance
  if (isTRUE(certificate_fallback) &&
      !isTRUE(cert$passed) && isTRUE(certificate_failed_orthogonality) &&
      ((is.matrix(source) && is.double(source)) || identical(storage, "dgCMatrix"))) {
    fallback <- if (is.matrix(source) && is.double(source)) {
      native_block_full_subspace_hermitian(
        op,
        k = k,
        target = target,
        tol = tol,
        block = block,
        max_subspace = n,
        max_restarts = max_restarts,
        vectors = vectors
      )
    } else {
      native_block_lanczos_hermitian(
        op,
        k = k,
        target = target,
        tol = tol,
        maxit = m_max,
        block = 1L,
        max_restarts = max_restarts,
        vectors = vectors,
        full_subspace = FALSE,
        certificate_fallback = FALSE
      )
    }
    fallback$restarts <- restarts_used
    fallback$ortho_passes <- ortho_passes
    fallback$locking_events <- locking_events
    fallback$operator_allocations <- operator_allocations
    fallback$operator_bytes_allocated <- operator_bytes_allocated
    fallback$stage_seconds <- stage_seconds
    fallback$convergence_history <- restart_history
    fallback$locked <- seq_len(sum(fallback$certificate$converged))
    fallback$restart$kind <- if (is.matrix(source) && is.double(source)) {
      "block_dense_lapack_certificate_fallback"
    } else {
      "block_scalar_lanczos_certificate_fallback"
    }
    fallback$restart$fallback_used <- TRUE
    fallback$restart$fallback_reason <- "native block Lanczos certificate failed"
    fallback$restart$failed_block_certificate <- cert
    fallback$restart$failed_block_restart <- block_restart
    fallback$restart$history <- restart_history
    fallback$operator_block_calls <-
      (iter$operator_block_calls %||% iter$matvecs %||% 0L) +
      (fallback$operator_block_calls %||% fallback$matvecs %||% 0L)
    fallback$operator_columns <-
      (iter$operator_columns %||% iter$matvecs %||% 0L) +
      (fallback$operator_columns %||% fallback$matvecs %||% 0L)
    fallback$certification_operator_columns <-
      (iter$certification_operator_columns %||% 0L) +
      (fallback$certification_operator_columns %||% 0L)
    return(fallback)
  }

  list(
    values = values,
    vectors = vec_matrix,
    residuals = cert$residuals,
    backward_error = cert$backward_error,
    orthogonality = cert$orthogonality,
    certificate = cert,
    iterations = iter$iterations,
    matvecs = iter$matvecs,
    operator_block_calls = iter$operator_block_calls %||% iter$matvecs,
    operator_columns = iter$operator_columns %||% iter$matvecs,
    certification_operator_columns =
      iter$certification_operator_columns %||% 0L,
    restarts = restarts_used,
    ortho_passes = ortho_passes,
    locking_events = locking_events,
    block = block,
    operator_allocations = operator_allocations,
    operator_bytes_allocated = operator_bytes_allocated,
    stage_seconds = stage_seconds,
    convergence_history = restart_history,
    locked = locked,
    restart = block_restart
  )
}

#' @keywords internal
native_block_full_subspace_hermitian <- function(op, k, target, tol, block,
                                                 max_subspace, max_restarts,
                                                 vectors = TRUE) {
  op <- as_operator(op)
  source <- source_or_null(op)
  if (!(is.matrix(source) && is.double(source))) {
    stop("Full-subspace block Hermitian fallback requires a dense double source.", call. = FALSE)
  }
  target_kind <- lanczos_target_kind(target)
  eig <- if (target_kind %in% c(1L, 2L)) {
    tryCatch(
      native_dense_symmetric_eigen_selected(source, k, target),
      error = function(e) native_dense_symmetric_eigen(source)
    )
  } else {
    native_dense_symmetric_eigen(source)
  }
  eig_values <- eig[[1L]]
  eig_vectors <- eig[[2L]]
  if (length(eig_values) > as.integer(k)) {
    idx <- order_indices(eig_values, target)
    idx <- idx[seq_len(min(as.integer(k), length(idx)))]
    values <- eig_values[idx]
    vec_matrix <- eig_vectors[, idx, drop = FALSE]
  } else {
    values <- eig_values
    vec_matrix <- eig_vectors
  }
  cert <- certify_eigen_operator(op, values, vec_matrix, tol = tol)
  if (!isTRUE(vectors)) {
    vec_matrix <- NULL
  }
  nconv <- sum(cert$converged)
  list(
    values = values,
    vectors = vec_matrix,
    residuals = cert$residuals,
    backward_error = cert$backward_error,
    orthogonality = cert$orthogonality,
    certificate = cert,
    iterations = 1L,
    matvecs = 0L,
    operator_block_calls = 1L,
    operator_columns = as.integer(k),
    certification_operator_columns = as.integer(k),
    restarts = 0L,
    ortho_passes = 0L,
    locking_events = 0L,
    block = as.integer(block),
    restart = list(
      kind = "block_full_subspace_dense_lapack",
      locking = "not_required_full_subspace",
      locked_count = nconv,
      max_subspace = max_subspace,
      final_active_subspace = nrow(source),
      block = as.integer(block)
    )
  )
}

#' @keywords internal
lanczos_target_kind <- function(target) {
  kind <- if (inherits(target, "eigencore_target")) target$kind else "largest"
  switch(
    kind,
    largest = 1L,
    smallest = 2L,
    # Hermitian spectra are real: the real-part targets are the algebraic ones.
    largest_real = 1L,
    smallest_real = 2L,
    largest_magnitude = 3L,
    smallest_magnitude = 4L,
    stop(
      "Native Hermitian Lanczos does not support target ", target_label(target),
      "; use a dense oracle fallback or shift_invert() when that path is implemented.",
      call. = FALSE
    )
  )
}

#' @keywords internal
native_lanczos_target_supported <- function(target) {
  kind <- if (inherits(target, "eigencore_target")) target$kind else "largest"
  kind %in% c(
    "largest", "smallest", "largest_magnitude", "smallest_magnitude",
    "largest_real", "smallest_real"
  )
}

# Whether a matrix-free operator can drive the native block thick-restart
# Hermitian Lanczos kernel through its R apply closure: a real, square,
# Hermitian-structured operator with no dense or dgCMatrix source (a genuinely
# matrix-free callback). Opt-in entry, selected only when lanczos() sets
# block > 1L.
#' @noRd
native_matrix_free_block_lanczos_available <- function(op) {
  op <- as_operator(op)
  identical(op$structure$kind, "hermitian") &&
    is.null(source_or_null(op)) &&
    is.null(op$metadata$matrix) &&
    is.function(op$apply) &&
    identical(op$dtype, "double") &&
    op$dim[[1L]] == op$dim[[2L]]
}

#' @keywords internal
native_matrix_free_block_lanczos_label <- function() {
  "native block Hermitian Lanczos (matrix-free callback, thick restart, locking)"
}

#' @keywords internal
reference_lanczos_ritz_bound_converged <- function(op, alpha, beta, k, target, tol) {
  j <- length(alpha)
  if (j < k) {
    return(FALSE)
  }
  eig <- native_tridiagonal_eigen(alpha, beta)
  idx <- order_indices(eig$values, target)
  idx <- idx[seq_len(min(k, length(idx)))]
  if (length(idx) < k) {
    return(FALSE)
  }
  theta <- eig$values[idx]
  bound <- abs(beta[[j]] * eig$vectors[j, idx])
  # Same backward-error form as certify_eigen_operator() for unit vectors,
  # with a spectral-norm LOWER bound: the structural bound (no applies) or
  # max |theta| over all Ritz values of T = Q'AQ, whichever is larger. The
  # scale never exceeds ||A||_2 (C12); if the certificate's own bound for the
  # returned vectors ends up smaller, it refines it before failing a pair.
  norm_A <- max(operator_norm_for_certificate_info(op)$value,
                max(abs(eig$values)))
  scale <- pmax(norm_A + abs(theta), .Machine$double.eps)
  all(is.finite(bound)) && all(bound / scale <= tol)
}

#' @keywords internal
reference_lanczos_ritz <- function(op, Q, alpha, beta, k, target, tol) {
  eig <- native_tridiagonal_eigen(alpha, beta)
  idx <- order_indices(eig$values, target)
  idx <- idx[seq_len(min(k, length(idx)))]
  values <- eig$values[idx]
  vectors <- Q %*% eig$vectors[, idx, drop = FALSE]
  cert <- certify_eigen_operator(op, values, vectors, tol = tol)

  list(
    values = values,
    vectors = vectors,
    residuals = cert$residuals,
    backward_error = cert$backward_error,
    orthogonality = cert$orthogonality,
    certificate = cert,
    certification_operator_block_calls = 1L,
    certification_operator_columns = ncol(vectors)
  )
}

#' @keywords internal
native_tridiagonal_eigen <- function(alpha, beta) {
  out <- .Call(
    "eigencore_tridiagonal_eigen",
    as.numeric(alpha),
    as.numeric(beta),
    PACKAGE = "eigencore"
  )
  if (is.null(names(out)) && length(out) == 2L) {
    names(out) <- c("values", "vectors")
  }
  out
}

#' @keywords internal
native_tridiagonal_eigen_selected <- function(alpha, beta, k, target) {
  out <- .Call(
    "eigencore_tridiagonal_eigen_selected",
    as.numeric(alpha),
    as.numeric(beta),
    as.integer(k),
    as.integer(lanczos_target_kind(target)),
    PACKAGE = "eigencore"
  )
  if (is.null(names(out)) && length(out) == 2L) {
    names(out) <- c("values", "vectors")
  }
  out
}

#' @keywords internal
tridiagonal_matrix <- function(alpha, beta) {
  m <- length(alpha)
  tridiagonal <- diag(alpha, m)
  if (m > 1L) {
    off <- beta[seq_len(m - 1L)]
    tridiagonal[cbind(seq_len(m - 1L), 2:m)] <- off
    tridiagonal[cbind(2:m, seq_len(m - 1L))] <- off
  }
  tridiagonal
}

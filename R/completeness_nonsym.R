# Target-completeness probe for nonsymmetric (general real) eigensolvers.
#
# A right-residual certificate proves that each returned pair (lambda_j, x_j)
# is an eigenpair of A + E_j with small ||E_j||. It does not prove that the
# returned SET is the requested one: a restarted Arnoldi (Krylov-Schur) run
# can converge k wanted Ritz values while a more-preferred eigenvalue never
# emerged in its subspace (C60: random sparse n = 20000, largest_magnitude
# k = 6, the largest-modulus conjugate pair is missed by eigencore and by
# RSpectra alike, and every returned pair certifies).
#
# Theory. Let Q (n x d) be an orthonormal real basis of the span of the
# returned vectors (real and imaginary parts, so conjugate partners are
# included), T = Q' A Q and R = A Q - Q T. In the basis [Q, Q_perp]
#
#     A  =  [ T   G ]  +  [ 0  0 ]        E = Q_perp' A Q,  ||E|| <= ||R||,
#           [ 0   C ]     [ E  0 ]        C = Q_perp' A Q_perp,
#
# so when R = 0 (an exactly invariant subspace) spec(A) = spec(T) U spec(C):
# the eigenvalues missing from the returned set are exactly the eigenvalues
# of the compression C = (I - QQ') A (I - QQ') on the complement. With
# R != 0 the spectrum of A is the spectrum of the block-triangular matrix
# perturbed by ||E|| <= ||R||. For a normal A (more generally, for
# well-conditioned eigenvalues) the perturbation moves eigenvalues by
# O(||R||); for a non-normal A it is bounded only by the ||R||-pseudospectrum
# of the block-triangular matrix, which can be far larger than ||R|| (an
# eigenvalue with condition number kappa moves by up to about kappa * ||R||,
# a Jordan block of size m by ||R||^(1/m)). The probe's margin covers the
# normal/well-conditioned case only (see nonsym_completeness_margin()); it
# does not claim to resolve pseudospectral effects.
#
# The probe runs the native Krylov-Schur kernel (src/arnoldi.cpp) on C, i.e.
# Arnoldi with every operator product projected against Q, from a fixed-seed
# start that never touches the caller's RNG stream, and ranks its Ritz values
# with the request's own target. A complement Ritz value theta with Ritz
# residual r (for C) that is more preferred than the least-preferred returned
# value by more than margin + r indicates an intruder:
#   * converged theta (r below the solve tolerance): for normal A, C has an
#     eigenvalue within r of theta, so A has an eigenvalue more preferred than
#     the returned edge -- proof up to the normal-case perturbation bound;
#   * unconverged theta: a suspect only (Ritz values of a non-normal C can lie
#     anywhere in its field of values, outside its spectrum).
# Either way the result is repaired by a Schur-Rayleigh-Ritz merge: the
# Rayleigh-Ritz problem of A on span(Q, V_c), with V_c the probe's
# (deflated Krylov-Schur) complement basis, selected by the target, then
# re-certified from scratch and probed again, up to a small round budget. A
# merge that does not certify, or does not improve the returned set, leaves
# the result unchanged and reports "failed" (converged intruder) or
# "inconclusive" (suspect only).
#
# A clean probe -- the deflated Krylov-Schur run converged its wanted values
# (or exhausted the complement) and none is beyond the edge -- reports
# "probed". It is evidence, not proof: a short Krylov run on C can miss an
# eigenvalue exactly as the original solve did, and for non-normal A the
# margin does not cover pseudospectral shifts. When the complement is small
# enough the probe spans all of it ("exhausted"): its Ritz values are then the
# complete spectrum of C (computed by a backward-stable Schur decomposition),
# and only the R != 0 perturbation above stands between the probe and a
# proof. A probe that neither converges nor finds a suspect reports
# "inconclusive"; neither "inconclusive" nor "failed" passes.
#
# Shift-invert routes probe the transformed operator M = (A - sigma I)^-1 with
# the largest-magnitude target (nearest sigma in A's spectrum). The sparse
# general-pencil route probes B^-1 A, the operator its Arnoldi run used.

# Check the current names at both planning and execution. Reading the
# documented pairlist avoids sorting or copying unrelated option values.
nonsym_probe_overridden <- function() {
  !is.null(getOption("eigencore.completeness_max_rounds")) ||
    any(startsWith(names(base::.Options), "eigencore.nonsym_probe_"))
}

#' @keywords internal
nonsym_completeness_controls <- function(n = Inf, k = 0L, kind = NULL, dense = FALSE) {
  # Keep the full search on small complements. A k-vector solution spans
  # at most 2k real directions. At moderate n, a narrower first probe
  # reduces the cost of the projected Schur form. A crowded boundary
  # still triggers wider independent searches.
  # Imaginary-part targets can leave a tie among all real eigenvalues.
  # They need the wider space even when the requested pairs are isolated.
  narrow <- n - 2 * k > 160L && n <= 2048L &&
    !is.null(kind) && kind %in% c("largest_real", "smallest_real", "largest_magnitude")
  width <- if (narrow) 56L else 80L
  as_count <- function(value, default, lo) {
    if (is.null(value)) return(default)
    value <- suppressWarnings(as.integer(value))
    if (length(value) != 1L || is.na(value) || value < lo) default else value
  }
  list(
    # Wanted Ritz values of the complement probe and its Krylov-Schur
    # subspace; complements no larger than `exhaust` are spanned completely.
    wanted = as_count(getOption("eigencore.nonsym_probe_wanted"), 6L, 1L),
    subspace = as_count(getOption("eigencore.nonsym_probe_subspace"), width, 3L),
    exhaust = as_count(getOption("eigencore.nonsym_probe_exhaust"), 64L, 0L),
    restarts = as_count(getOption("eigencore.nonsym_probe_restarts"), 1000L, 1L),
    # Screening tolerance of the first (clean-verdict) probe pass.
    screen_tol = {
      value <- suppressWarnings(as.numeric(
        getOption("eigencore.nonsym_probe_screen_tol", 1e-4)))
      if (length(value) != 1L || !is.finite(value) || value <= 0) 1e-4 else value
    },
    max_rounds = as_count(getOption("eigencore.completeness_max_rounds"), 3L, 0L),
    # Boundary resolution (P27): a clean probe whose best converged
    # complement value lies within this relative gap of the returned edge is
    # "crowded" and must be confirmed by an independent probe that converges
    # the same top complement values; disagreement doubles the probe's wanted
    # count and subspace, up to `escalations` times, and an unresolved
    # boundary is "inconclusive".
    crowded_gap = {
      value <- suppressWarnings(as.numeric(
        getOption("eigencore.nonsym_probe_crowded_gap", 2e-3)))
      if (length(value) != 1L || !is.finite(value) || value < 0) 2e-3 else value
    },
    escalations = as_count(getOption("eigencore.nonsym_probe_escalations"), 2L, 0L),
    # Complements up to this dimension are spanned completely when the
    # boundary stays unresolved. On a materialized dense matrix up to
    # 1024 rows each full basis costs at most 8 MiB plus the residual.
    exhaust_limit = as_count(getOption("eigencore.nonsym_probe_exhaust_limit"),
                             if (dense && n <= 1024L) 1024L else 400L, 0L),
    # Relative resolution for one key. Distinguishing two independently
    # estimated keys requires separation by more than two such radii.
    resolution = {
      value <- suppressWarnings(as.numeric(
        getOption("eigencore.nonsym_probe_resolution", 1e-4)))
      if (length(value) != 1L || !is.finite(value) || value < 0) 1e-4 else value
    }
  )
}

# Largest probe subspace the boundary-resolution escalation may use: the
# complement dimension, and a basis budget of 1 GiB (as the main solve's
# adaptive growth, native_krylov_schur_default_subspace_limit()).
#' @keywords internal
nonsym_probe_subspace_cap <- function(n, nc) {
  budget <- floor(2^30 / (32 * max(as.integer(n), 1L))) - 1L
  as.integer(max(1L, min(nc, budget)))
}

# Median relative spacing of the distinct keys at the edge: the returned
# keys and the converged complement keys, keys closer than `collapse`
# merged (conjugate partners share a modulus or real part), the `take` most
# preferred kept. NA when fewer than two distinct keys remain.
#' @keywords internal
nonsym_edge_spacing <- function(keys, take, collapse, scale) {
  keys <- sort(keys[is.finite(keys)], decreasing = TRUE)
  if (length(keys) < 2L) {
    return(NA_real_)
  }
  distinct <- keys[[1L]]
  for (key in keys[-1L]) {
    if (distinct[[length(distinct)]] - key > collapse) {
      distinct <- c(distinct, key)
    }
  }
  distinct <- utils::head(distinct, take)
  if (length(distinct) < 2L) {
    return(NA_real_)
  }
  stats::median(-diff(distinct)) / scale
}

# Do two independent clean probes resolve the boundary? Each must have
# converged the requested window of complement values, and the preferred
# roots must agree up to conjugation within the probes' resolution (the
# larger of their summed Ritz residuals and `resolution`, the probe
# tolerance times the spectrum scale) plus the
# margin. Krylov-Schur on a crowded edge (a dense ring, or the edge of a
# random matrix's disk) converges eigenvalues in an order set by their
# angular isolation rather than by the small key differences the target
# ranks by, so independent starts then settle on different values there.
#' @keywords internal
nonsym_probe_agree <- function(a, b, resolution, margin, wanted = 1L) {
  top <- function(v) {
    keep <- which(v$converged_values)
    if (length(keep) < wanted) return(integer())
    keep[order(v$key[keep], decreasing = TRUE)[seq_len(wanted)]]
  }
  idx <- top(a)
  free <- top(b)
  if (!length(idx) || !length(free)) return(FALSE)
  # Closeness in modulus (or real part) alone can mask disagreement on
  # different parts of a ring. Match each occurrence only once.
  for (i in idx) {
    bound <- pmax(resolution, a$res[i] + b$res[free]) + margin
    distance <- pmin(Mod(a$theta[i] - b$theta[free]),
                     Mod(a$theta[i] - Conj(b$theta[free])))
    eligible <- which(abs(a$key[i] - b$key[free]) <= bound & distance <= bound)
    if (!length(eligible)) return(FALSE)
    free <- free[-eligible[which.min(distance[eligible])]]
  }
  TRUE
}

# Two probes can resolve exactly the same group of roots in different
# orders when the requested check ends inside a modulus tie. Compare more
# roots in that case, including every occurrence at the cutoff. Require
# a separated lower root in each retained space, tight residuals even on a
# loose probe, and the same number of roots in the expanded windows.
nonsym_tied_probe_agree <- function(a, b, wanted, resolution, margin) {
  scale <- max(Mod(a$theta), Mod(b$theta), 0)
  if (!is.finite(scale) || scale <= 0 || !is.finite(margin) || margin <= 0 ||
      !is.finite(resolution)) return(FALSE)
  tie <- min(margin, 256 * .Machine$double.eps * scale)
  tight <- min(margin, sqrt(.Machine$double.eps) * scale)
  window <- function(v) {
    if (length(v$key) <= wanted || any(!is.finite(v$res))) return(0L)
    ordered <- order(v$key, decreasing = TRUE)
    cut <- v$key[ordered[wanted]]
    group <- v$key >= cut - tie
    if (sum(group) <= wanted || all(group) ||
        !all(v$converged_values[group]) || any(v$res[group] > tight) ||
        any(v$key[!group] + v$res[!group] >= cut - max(resolution, margin))) return(0L)
    sum(group)
  }
  count <- window(a)
  count > wanted && count == window(b) &&
    nonsym_probe_agree(a, b, resolution = 0, margin = tight, wanted = count)
}

# Targets the probe can rank (the native Krylov-Schur target codes).
#' @keywords internal
nonsym_completeness_target_kind <- function(target) {
  kind <- if (inherits(target, "eigencore_target")) target$kind else NA_character_
  switch(
    kind,
    largest = ,
    largest_real = "largest_real",
    smallest = ,
    smallest_real = "smallest_real",
    largest_magnitude = "largest_magnitude",
    smallest_magnitude = "smallest_magnitude",
    largest_imaginary = "largest_imaginary",
    smallest_imaginary = "smallest_imaginary",
    NULL
  )
}

# Preference key (larger = more preferred). Each key is 1-Lipschitz in the
# eigenvalue, so a margin in eigenvalue units is a margin in key units.
#' @keywords internal
nonsym_completeness_key <- function(z, kind) {
  switch(
    kind,
    largest_real = Re(z),
    smallest_real = -Re(z),
    largest_magnitude = Mod(z),
    smallest_magnitude = -Mod(z),
    largest_imaginary = Im(z),
    smallest_imaginary = -Im(z)
  )
}

#' @keywords internal
nonsym_completeness_target <- function(kind) {
  switch(
    kind,
    largest_real = largest_real(),
    smallest_real = smallest_real(),
    largest_magnitude = largest_magnitude(),
    smallest_magnitude = smallest_magnitude(),
    largest_imaginary = largest_imaginary(),
    smallest_imaginary = smallest_imaginary()
  )
}

# Margin in eigenvalue units: the solve tolerance relative to the spectrum
# scale, twice the invariance defect ||A Q - Q T||_F (the normal-case
# eigenvalue perturbation of the deflation), and a rounding floor.
#' @keywords internal
nonsym_completeness_margin <- function(values, theta, tol, coupling,
                                       norm_scale = NULL) {
  finite_abs <- function(x) {
    if (!is.numeric(x) && !is.complex(x)) {
      return(numeric())
    }
    x <- Mod(as.vector(x))
    x[is.finite(x)]
  }
  scale <- max(c(finite_abs(values), finite_abs(theta), finite_abs(norm_scale), 0))
  max(tol * scale, 2 * coupling, 64 * .Machine$double.eps * scale)
}

# Two-pass Gram-Schmidt orthonormalisation with a relative drop floor.
#' @keywords internal
nonsym_orthonormalize <- function(X, B = NULL) {
  X <- as.matrix(X)
  if (!is.double(X) && !is.complex(X)) storage.mode(X) <- "double"
  .Call(eigencore_arnoldi_real_basis, X, B)
}

# Expected real dimension of span(Re X, Im X): one per real value, two per
# conjugate pair (a pair returned with both members, or one member alone).
#' @keywords internal
nonsym_expected_dimension <- function(values, scale) {
  values <- as.complex(values)
  real <- abs(Im(values)) <= 100 * .Machine$double.eps * max(scale, Mod(values))
  cplx <- values[!real]
  used <- rep(FALSE, length(cplx))
  dim <- sum(real)
  for (i in seq_along(cplx)) {
    if (used[[i]]) next
    used[[i]] <- TRUE
    partner <- which(!used & Mod(cplx - Conj(cplx[[i]])) <=
                       1e-8 * Mod(cplx[[i]]))
    if (length(partner)) used[[partner[[1L]]]] <- TRUE
    dim <- dim + 2L
  }
  as.integer(dim)
}

#' @keywords internal
nonsym_apply <- function(op, X) {
  out <- as.matrix(apply_operator(op, X))
  if (is.complex(out)) {
    if (max(abs(Im(out))) > 0) {
      stop("nonsymmetric completeness probe requires a real operator.", call. = FALSE)
    }
    out <- Re(out)
  }
  if (!is.double(out)) storage.mode(out) <- "double"
  out
}

# Orthonormal real basis Q of the returned (approximately invariant)
# subspace, T = Q' A Q and the invariance defect ||A Q - Q T||_F. `ok` is
# FALSE when the vectors do not span a subspace of the expected dimension
# whose Rayleigh quotient reproduces the returned values.
#' @keywords internal
nonsym_returned_basis <- function(op, values, vectors, tol) {
  scale <- max(c(Mod(values), 0), na.rm = TRUE)
  Q <- nonsym_orthonormalize(vectors)
  expected <- nonsym_expected_dimension(values, scale)
  out <- list(Q = Q, ok = FALSE, columns = 0L, reason = NULL)
  if (ncol(Q) != expected) {
    out$reason <- sprintf(
      "returned vectors span %d dimensions, %d expected (linearly dependent or ill-conditioned eigenvector basis)",
      ncol(Q), expected)
    return(out)
  }
  AQ <- nonsym_apply(op, Q)
  out$columns <- ncol(Q)
  T <- crossprod(Q, AQ)
  R <- AQ - Q %*% T
  coupling <- residual_norm(R)
  # The compression of a real general operator need not be symmetric.
  # Automatic symmetry detection can discard small imaginary parts.
  ev <- eigen(T, symmetric = FALSE, only.values = TRUE)$values
  match_tol <- max(sqrt(max(tol, .Machine$double.eps)) * max(scale, 1e-300),
                   10 * coupling)
  # Multiset match: each returned value claims a distinct eigenvalue of T.
  free <- rep(TRUE, length(ev))
  dist <- numeric(length(values))
  for (j in seq_along(values)) {
    gap <- Mod(ev - as.complex(values[[j]]))
    gap[!free] <- Inf
    best <- which.min(gap)
    dist[[j]] <- gap[[best]]
    free[[best]] <- FALSE
  }
  if (any(!is.finite(dist)) || any(dist > match_tol)) {
    out$reason <- "the Rayleigh quotient of the returned basis does not reproduce the returned values"
    return(out)
  }
  out$ok <- TRUE
  out$coupling <- coupling
  out$unmatched <- ev[free]
  out
}

# Native kernel spec for the deflated Krylov-Schur entry point.
#' @keywords internal
nonsym_probe_kernel <- function(op) {
  kernel <- tryCatch(native_arnoldi_kernel(op), error = function(e) NULL)
  if (identical(kernel$kind, "dense") && is.double(kernel$matrix)) {
    return(list("dense", kernel$matrix))
  }
  if (identical(kernel$kind, "csc")) {
    source <- tryCatch(native_arnoldi_kernel_transpose(kernel),
                       error = function(e) NULL)
    if (inherits(source, "dgCMatrix")) {
      return(list("csc", source@i, source@p, source@x, source@Dim, TRUE))
    }
  }
  closure <- function(X, alpha = 1, beta = 0, Y = NULL) {
    out <- alpha * nonsym_apply(op, X)
    if (is.null(Y) || beta == 0) out else out + beta * Y
  }
  list("r", as.integer(op$dim), closure)
}

# A small Arnoldi residual row can coexist with a nearly singular basis.
# Check all retained directions before using any root, including a suspect
# from a stalled search. Exclude the last, possibly zero, residual column.
nonsym_probe_basis <- function(cycle, Q) {
  X <- cycle$V[, seq_len(cycle$iterations), drop = FALSE]
  loss <- max(abs(crossprod(X) - diag(ncol(X))), abs(crossprod(Q, X)))
  if (is.finite(loss) && loss <= 1e-10) X
}

# Use only the span from the rounded search. Rebuild the Ritz problem
# for C = (I - QQ') A on Q's complement, and measure C X y - theta X y
# for its eigenvectors y. A clean screen needs the entire wanted window
# to agree and lie well inside the cutoff. Otherwise run ordinary Arnoldi.
nonsym_check_screen <- function(A, Q, cycle, kind, wanted, tol, edge, gap,
                                X = nonsym_probe_basis(cycle, Q)) {
  if (is.null(X)) return(NULL)
  AX <- dense_block_apply(A, X)
  AX <- AX - Q %*% crossprod(Q, AX)
  H <- crossprod(X, AX)
  eig <- eigen(H, symmetric = FALSE)
  Y <- eig$vectors
  YL <- t(t(Y) * eig$values)
  res <- sqrt(colSums((AX %*% Re(Y) - X %*% Re(YL))^2 +
                        (AX %*% Im(Y) - X %*% Im(YL))^2))
  key <- nonsym_completeness_key(eig$values, kind)
  raw <- cycle$schur_values
  raw_key <- nonsym_completeness_key(raw, kind)
  scale <- max(abs(edge), Mod(raw), Mod(eig$values))
  if (!is.finite(scale) || scale <= 0 ||
      any(!is.finite(res)) || any(key >= edge - gap * scale) ||
      any(raw_key >= edge - gap * scale)) return(NULL)
  ord <- order(key, Mod(eig$values), decreasing = TRUE)
  top <- ord[seq_len(wanted)]
  before <- list(theta = raw, key = raw_key, res = cycle$residual_estimates,
                 converged_values = cycle$residual_estimates <= tol * Mod(raw))
  after <- list(theta = eig$values, key = key, res = res,
                converged_values = res <= tol * Mod(eig$values))
  if (!all(after$converged_values[top])) return(NULL)
  if (!nonsym_probe_agree(before, after, tol * scale, 0, wanted)) return(NULL)
  list(values = eig$values, residuals = res)
}

# For a normal compression C, a unit vector cannot grow faster under C^p
# than rho(C)^p. Excess growth can mean a missing root or nonnormality.
# Use this only to withhold a verdict. A small value cannot prove completeness.
#' @keywords internal
nonsym_power_consistent <- function(start, verdict, edge) {
  if (is.null(start) || !is.finite(start$growth) || start$growth <= 0) return(FALSE)
  # The native start stops as soon as it leaves the safe scaling range.
  if (start$growth <= 1e-5) return(TRUE)
  if (start$columns != start$steps || !isTRUE(start$used)) return(FALSE)
  best <- max(c(0, verdict$key[verdict$converged_values]))
  start$growth <= min(1, (best + verdict$margin) / edge)^start$steps
}

# Deflated Krylov-Schur run on the compression of A to the complement of Q.
# Returns the complement Ritz values (most preferred first), their Ritz
# residuals for C, the Krylov-Schur basis of the kept complement subspace and
# whether the run converged / spanned the whole complement.
#' @keywords internal
nonsym_deflated_probe <- function(op, Q, kind, tol, controls, stream = 0L) {
  n <- as.integer(op$dim[[1L]])
  nc <- n - ncol(Q)
  exhausted <- nc <= controls$exhaust
  m <- if (exhausted) nc else min(nc, max(controls$subspace, 2L * controls$wanted + 1L))
  exhausted <- exhausted || m >= nc
  wanted <- min(controls$wanted, m)
  state <- saved_random_seed()
  on.exit(restore_random_seed(state), add = TRUE)
  set.seed(20261010L + as.integer(stream), kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  start <- stats::rnorm(n)
  if (ncol(Q)) {
    for (pass in 1:2) start <- start - drop(Q %*% crossprod(Q, start))
  }
  kernel <- nonsym_probe_kernel(op)
  if (!exhausted && kernel[[1L]] %in% c("dense", "csc") &&
      (isTRUE(controls$panel_probe) || !is.null(controls$start_steps))) {
    kernel[[length(kernel) + 1L]] <- isTRUE(controls$panel_probe)
    if (!is.null(controls$start_steps)) {
      kernel[[length(kernel) + 1L]] <- c(controls$start_edge, controls$start_steps)
    }
  }
  power_record <- function(run) {
    if (!is.null(run$start_columns)) {
      list(steps = controls$start_steps, columns = run$start_columns,
           used = run$start_used, growth = run$start_growth)
    }
  }
  search <- function(kernel) .Call(
    eigencore_arnoldi_ks_deflated, kernel, as.numeric(start),
    as.integer(wanted), as.integer(m),
    arnoldi_target_code(nonsym_completeness_target(kind)),
    as.numeric(max(tol, 100 * .Machine$double.eps)),
    as.integer(if (exhausted) 1L else c(controls$restarts, controls$growth_limit)),
    Q
  )
  cycle <- screen <- NULL
  extra <- blocks <- restarts <- 0L
  if (!is.null(controls$screen_edge) && !exhausted && identical(kernel[[1L]], "dense")) {
    rounded <- kernel
    rounded[[1L]] <- "dense_screen"
    trial <- search(rounded)
    if (!is.null(trial)) {
      checked <- X <- NULL
      if (isTRUE(trial$converged) && trial$iterations >= wanted) {
        X <- nonsym_probe_basis(trial, Q)
        if (!is.null(X)) {
          extra <- trial$iterations
          blocks <- 1L
          checked <- tryCatch(nonsym_check_screen(
            kernel[[2L]], Q, trial, kind, wanted, tol, controls$screen_edge,
            controls$crowded_gap, X), error = function(e) NULL)
        }
      }
      screen <- list(accepted = !is.null(checked), search_columns = trial$matvecs,
                     projection_columns = extra)
      if (!is.null(controls$start_steps)) {
        # A rounded search may raise a warning but never decide that a
        # root is missing. Do not forget the warning on a double retry.
        screen$stalled <- is.null(X)
        screen$suspect <- !is.null(X) && any(
          Mod(trial$schur_values) > controls$screen_edge * (1 + 2^-23) +
            trial$residual_estimates
        )
        if (!screen$accepted) screen$discarded_start <- power_record(trial)
      }
      if (isTRUE(screen$accepted)) {
        cycle <- trial
        cycle$schur_values <- checked$values
        cycle$residual_estimates <- checked$residuals
      } else {
        extra <- extra + trial$matvecs
        blocks <- blocks + trial$matvecs
        restarts <- trial$krylov_schur_restarts
      }
    }
  }
  if (is.null(cycle)) {
    cycle <- search(kernel)
    X <- nonsym_probe_basis(cycle, Q)
    if (!is.null(screen) && !is.null(trial$panel_columns)) {
      cycle$panel_columns <- cycle$panel_columns + trial$panel_columns
      cycle$discarded_columns <- cycle$discarded_columns + trial$discarded_columns
    }
  }
  # The native Schur step already computed |b' y| / ||y|| for every
  # retained root. Keep the previous modulus ordering on tied target keys.
  theta <- cycle$schur_values
  res <- cycle$residual_estimates
  if (is.null(X)) {
    # A failed basis check must not prove an omission or completeness.
    # Keep all work counters, including those of an exhaustive search.
    exhausted <- FALSE
    theta <- complex()
    res <- numeric()
  } else if (exhausted) {
    res[] <- 0
  }
  key <- nonsym_completeness_key(theta, kind)
  ord <- order(key, Mod(theta), decreasing = TRUE)
  list(
    theta = theta[ord],
    residuals = res[ord],
    basis = if (is.null(X)) matrix(0, n, 0L) else X,
    basis_rejected = is.null(X),
    converged = !is.null(X) && (isTRUE(cycle$converged) || exhausted),
    exhausted = exhausted,
    matvecs = as.integer(cycle$matvecs + extra),
    block_calls = as.integer(cycle$matvecs + blocks),
    restarts = as.integer(cycle$krylov_schur_restarts + restarts),
    screen = screen,
    power_start = power_record(cycle),
    panel_columns = cycle$panel_columns,
    discarded_columns = cycle$discarded_columns,
    subspace = cycle$max_subspace
  )
}

# Schur-Rayleigh-Ritz merge: Rayleigh-Ritz of A on span(Q, V_c), the k most
# preferred Ritz pairs by `target`, re-certified by `certify_fn`.
#' @keywords internal
nonsym_completeness_merge <- function(op, Q, Vc, k, target, tol, certify_fn) {
  Z <- cbind(Q, nonsym_orthonormalize(Vc, Q))
  AZ <- nonsym_apply(op, Z)
  H <- crossprod(Z, AZ)
  eig <- eigen(H, symmetric = FALSE)
  idx <- utils::head(order_indices(eig$values, target), k)
  values <- eig$values[idx]
  vectors <- Z %*% eig$vectors[, idx, drop = FALSE]
  norms <- sqrt(colSums(Mod(vectors)^2))
  vectors <- sweep(vectors, 2L, pmax(norms, .Machine$double.eps), `/`)
  if (all(arnoldi_real_values(values, arnoldi_projected_scale(H)))) {
    values <- Re(values)
    vectors <- arnoldi_realify_vectors(vectors)
  }
  list(values = values, vectors = vectors,
       certificate = certify_fn(values, vectors),
       columns = ncol(Z))
}

# Probe (and if needed repair) a nonsymmetric partial eigensolution of `op`.
# `values`/`vectors` are eigenpairs of `op` (the probed operator); `target`
# ranks them; `certify_fn(values, vectors)` re-certifies a merged set in the
# caller's coordinates. Returns the verdict, the record, and the possibly
# repaired values, vectors and certificate.
#' @keywords internal
nonsym_completeness_check <- function(op, values, vectors, target, tol,
                                      certify_fn, norm_scale = NULL,
                                      controls = NULL, screen_width = NULL,
                                      guard_gap = NULL, start_steps = NULL,
                                      allow_full_retry = FALSE) {
  kind <- nonsym_completeness_target_kind(target)
  started <- work_clock()
  k <- length(values)
  n <- op$dim[[1L]]
  # The recovery is also needed when ordinary Arnoldi supplies the pairs.
  # Respect caller-selected probe controls and bound the extra work.
  defaults <- is.null(controls)
  magnitude <- defaults && identical(kind, "largest_magnitude") &&
    n >= 512L && n <= 2048L && k <= 12L
  dense_magnitude <- magnitude && identical(native_kernel_kind(op), "dense")
  sparse_magnitude <- magnitude && identical(native_kernel_kind(op), "csc") &&
    inherits(op$metadata$matrix, "dgCMatrix") && length(op$metadata$matrix@x) <= 12 * n
  if (defaults) {
    controls <- nonsym_completeness_controls(
      op$dim[[1L]], k, kind, dense = is.matrix(source_or_null(op)))
  }
  late_real <- isTRUE(allow_full_retry) && k <= 3L &&
    kind %in% c("largest_real", "smallest_real")
  # The rounded search cannot certify a crowded boundary. If the main
  # Schur form already suggests one, start in double precision. Only the
  # independent complement searches below decide which roots are present.
  if ((!is.null(screen_width) || sparse_magnitude || dense_magnitude || late_real) &&
      nonsym_probe_overridden()) {
    screen_width <- NULL
    late_real <- FALSE
    dense_magnitude <- FALSE
    sparse_magnitude <- FALSE
  }
  # Grouping consecutive powers also works for an unrounded search.
  automatic_panel <- !is.null(screen_width) &&
    kind %in% c("largest_magnitude", "largest_real", "smallest_real")
  automatic_magnitude <- automatic_panel && kind == "largest_magnitude"
  # A full search after a stalled tight retry is a separate decision
  # from exhausting a small crowded boundary. Keep the latter limit
  # unchanged. Explicit probe controls disable this automatic expansion.
  late_dense <- defaults && n > 1024L && n <= 2048L && k <= 12L &&
    (dense_magnitude || ((automatic_panel || late_real) &&
                         identical(native_kernel_kind(op), "dense")))
  if (isTRUE(guard_gap <= controls$crowded_gap)) screen_width <- NULL
  record <- list(
    method = "deflated_krylov_schur_probe",
    wanted = controls$wanted,
    subspace = NA_integer_,
    restarts = 0L,
    operator_columns = 0L,
    operator_block_calls = 0L,
    merge_certifications = 0L,
    rounds = 0L,
    edge = NA_real_,
    most_preferred_complement = NA_complex_,
    margin = NA_real_,
    invariance_defect = NA_real_,
    intruder_found = FALSE,
    probe_converged = NA,
    exhausted = FALSE,
    evidence = "probe",
    non_normal_caveat = paste(
      "margin covers eigenvalue shifts of the invariance defect for normal or",
      "well-conditioned eigenvalues only; non-normal pseudospectral shifts are not bounded"
    )
  )
  certificate <- NULL
  repaired <- FALSE
  status <- "inconclusive"
  round <- 0L
  repeat {
    basis <- nonsym_returned_basis(op, values, vectors, tol)
    record$operator_columns <- record$operator_columns + basis$columns
    record$operator_block_calls <- record$operator_block_calls + (basis$columns > 0L)
    if (!isTRUE(basis$ok)) {
      record$reason <- basis$reason
      status <- if (repaired) "failed" else "inconclusive"
      break
    }
    Q <- basis$Q
    nc <- op$dim[[1L]] - ncol(Q)
    can_exhaust <- nc <= controls$exhaust_limit &&
      nc <= nonsym_probe_subspace_cap(op$dim[[1L]], nc)
    record$invariance_defect <- basis$coupling
    edge <- min(nonsym_completeness_key(values, kind))
    record$edge <- edge
    # Candidates: the complement Ritz values, and the eigenvalues of T that no
    # returned value claimed (conjugate partners of returned complex values,
    # deflated with them; for imaginary-part targets a partner can be more
    # preferred than the returned edge). A suspect must lie beyond the edge by
    # the margin plus its own Ritz residual.
    assess <- function(probe) {
      theta <- c(as.complex(basis$unmatched), as.complex(probe$theta))
      theta_res <- c(rep(0, length(basis$unmatched)), probe$residuals)
      margin <- nonsym_completeness_margin(values, theta, tol, basis$coupling,
                                           norm_scale)
      key <- nonsym_completeness_key(theta, kind)
      suspect <- key > edge + margin + theta_res
      theta_scale <- pmax(Mod(theta), .Machine$double.eps^(1 / 3) *
                            max(c(Mod(theta), 1e-300)))
      converged <- theta_res <= max(tol, 100 * .Machine$double.eps) * theta_scale
      # Complement Ritz values converged at the probe's own tolerance.
      n_unmatched <- length(basis$unmatched)
      own <- c(rep(FALSE, n_unmatched),
               probe$residuals <= max(probe$tolerance %||% tol,
                                      100 * .Machine$double.eps) *
                 theta_scale[n_unmatched + seq_along(probe$residuals)])
      # Ambiguous (P27): converged at the screening tolerance, not beyond
      # the edge, but within its own residual of it and not converged at
      # the solve tolerance, so the screen cannot tell which side of the
      # edge that eigenvalue lies on (a screening residual of 1e-4 does not
      # resolve a dense ring whose moduli differ by 1e-6).
      # A loose modulus estimate inside the margin can still be on
      # either side of the edge. Resolve the residual before calling it a tie.
      # Imaginary-part targets are exempt: on a real operator every real
      # eigenvalue ties at key 0, and the solve-tolerance re-run stagnates
      # on such ties (see below).
      ambiguous <- own & !suspect & !converged &
        (kind == "largest_magnitude" | abs(key - edge) > margin) &
        key + theta_res >= edge - margin &
        !(kind %in% c("largest_imaginary", "smallest_imaginary"))
      list(theta = theta, margin = margin, key = key, suspect = suspect,
           confirmed = suspect & converged, ambiguous = ambiguous,
           res = theta_res, converged_values = own)
    }
    run_probe <- function(probe_tol, restarts = controls$restarts,
                          wanted = controls$wanted, subspace = controls$subspace,
                          stream = round, screen = FALSE, power = NULL,
                          growth_limit = NULL, deflate = Q, start_edge = edge) {
      probe_controls <- controls
      probe_controls$restarts <- restarts
      probe_controls$wanted <- wanted
      probe_controls$subspace <- subspace
      probe_controls$growth_limit <- growth_limit
      probe_controls$panel_probe <- automatic_panel && probe_tol > tol && probe_tol >= 1e-4
      if (screen) probe_controls$screen_edge <- edge
      if (!is.null(power)) probe_controls$start_edge <- start_edge
      probe_controls$start_steps <- power
      probe <- if (ncol(deflate) >= op$dim[[1L]]) {
        # The returned subspace is the whole space: the complement is empty.
        list(theta = complex(), residuals = numeric(),
             basis = matrix(0, op$dim[[1L]], 0L), converged = TRUE,
             exhausted = TRUE, matvecs = 0L, restarts = 0L, subspace = 0L)
      } else {
        nonsym_deflated_probe(op, deflate, kind, probe_tol, probe_controls, stream = stream)
      }
      probe$tolerance <- probe_tol
      record$subspace <<- probe$subspace
      record$restarts <<- record$restarts + probe$restarts
      record$operator_columns <<- record$operator_columns + probe$matvecs
      record$operator_block_calls <<- record$operator_block_calls +
        (probe$block_calls %||% probe$matvecs)
      if (!is.null(probe$screen)) record$mixed_screen <<- probe$screen
      if (!is.null(probe$screen$discarded_start)) {
        record$power_starts <<- c(record$power_starts, list(probe$screen$discarded_start))
      }
      if (!is.null(probe$power_start) && kind %in% c("largest_real", "smallest_real")) {
        record$taylor_start <<- c(list(degree = 16L, argument = 12), probe$power_start)
      } else if (!is.null(probe$power_start)) {
        record$power_starts <<- c(record$power_starts, list(probe$power_start))
      }
      if (!is.null(probe$panel_columns)) {
        record$panel_columns <<- (record$panel_columns %||% 0L) + probe$panel_columns
        record$discarded_columns <<- (record$discarded_columns %||% 0L) + probe$discarded_columns
      }
      record$probe_converged <<- probe$converged
      record$exhausted <<- probe$exhausted
      probe
    }
    # A strict retry can spend hundreds of restarts on the same cluster.
    # After 100 unsuccessful restarts span the complement in one pass
    # where allowed. Each large basis is at most 32 MiB plus the residual.
    tight_probe <- function(wanted, subspace, stream) {
      full_retry <- subspace < nc && (
        (automatic_magnitude && can_exhaust && is.matrix(source_or_null(op))) ||
        (late_dense && nc <= nonsym_probe_subspace_cap(n, nc))
      )
      limit <- if (full_retry) min(controls$restarts, 100L) else controls$restarts
      probe <- run_probe(tol, restarts = limit, wanted = wanted,
                         subspace = subspace, stream = stream)
      if (full_retry && !isTRUE(probe$converged) && !isTRUE(probe$exhausted)) {
        record$stalled_exhaustions <<- (record$stalled_exhaustions %||% 0L) + 1L
        probe <- run_probe(tol, wanted = wanted, subspace = nc, stream = stream)
      }
      probe
    }
    # Screen at a loose tolerance with a short restart budget (a clean
    # verdict only needs the complement values resolved to within the gap);
    # re-run at the solve tolerance when the screen finds a suspect (so a
    # repair merges accurate complement vectors) or does not converge (the
    # Krylov-Schur restart selection can stagnate at a loose tolerance on
    # heavily tied keys, e.g. imaginary-part targets over a real complement).
    loose_tol <- max(tol, min(sqrt(tol), controls$screen_tol))
    # One probe pass (wanted, subspace, stream): the screen, then the
    # solve-tolerance re-run when needed.
    probe_pass <- function(wanted, subspace, stream, confirm_steps = NULL, tight = FALSE) {
      screened <- !tight && loose_tol > tol
      first <- !is.null(screen_width) && stream == 0L && screened && loose_tol >= 1e-4
      if (first) subspace <- screen_width
      guard <- ((sparse_magnitude && stream == round) ||
                (dense_magnitude && stream == 0L)) && screened &&
        is.finite(edge) && edge > 0 && ncol(Q) > 0L && ncol(Q) <= 24L
      # Real-part retries and boundary checks retain ordinary starts.
      taylor <- first && !is.null(start_steps) && kind %in% c("largest_real", "smallest_real") &&
        n >= 512L && n <= 2048L && ncol(Q) > 0L && ncol(Q) <= 24L &&
        is.finite(edge) && edge >= 1e-100 && edge <= 1e100
      # A late convergence after a long power start can indicate a
      # missed angular sector. Escalate sooner to the fresh tight probe.
      long_start <- guard && first && sparse_magnitude && k >= 7L &&
        isTRUE(start_steps > sparse_magnitude_start_steps(n, k, quick = TRUE))
      limit <- if (long_start) 4L else if (guard) 8L else if (screened) 100L else controls$restarts
      # Keep the double start biased even if a crowded edge rules out
      # rounding, or the rounded search fails to resolve the cutoff.
      power <- if (guard && dense_magnitude) {
        if (n <= 1024L) 192L else 256L
      } else if (first && (guard || taylor)) start_steps else confirm_steps
      if (tight) limit <- 32L
      # Give the automatic dense search one wider final cycle. A crowded
      # main spectrum may already have selected double precision here.
      # A warning still triggers the independent search below.
      screen_limit <- if (guard && dense_magnitude && automatic_magnitude &&
                          n > 1024L && !repaired && loose_tol >= 1e-4 &&
                          subspace == 56L) 96L
      probe <- run_probe(if (tight) tol else loose_tol, min(controls$restarts, limit),
                         wanted = wanted, subspace = subspace, stream = stream,
                         screen = first, power = power, growth_limit = screen_limit)
      verdict <- assess(probe)
      reason <- NULL
      # P23: when a suspect of the screen already converged at the solve
      # tolerance (Krylov-Schur resolves the dominant complement values far
      # below the screening tolerance), the screen's basis carries an accurate
      # intruder vector: try the merge with it first, and re-run the probe at
      # the solve tolerance only if that merge does not certify and improve.
      # The merged set is re-certified from scratch and probed again by the
      # next round, which re-examines any suspect the merge left out.
      screen_merge <- screened && !isTRUE(probe$exhausted) &&
        isTRUE(probe$converged) && any(verdict$suspect) &&
        any(verdict$confirmed)
      # A stalled search or one confined to a single half-plane can
      # converge a whole sector while missing a larger pair elsewhere.
      one_side <- guard && (all(Re(probe$theta) >= 0) || all(Re(probe$theta) <= 0))
      prior_suspect <- any(verdict$suspect) || isTRUE(probe$screen$suspect)
      stalled <- !isTRUE(probe$converged) || isTRUE(probe$screen$stalled)
      # A full-width search already used one complete expansion. If its
      # basis was rejected, repeating it at a tighter tolerance with the
      # same start would give exactly the same basis.
      if (screened && !screen_merge && probe$subspace < nc &&
          (prior_suspect || any(verdict$ambiguous) || one_side || stalled)) {
        if (guard && (dense_magnitude || !can_exhaust)) {
          # Recheck with an independent start and a wider basis on C itself.
          cap <- nonsym_probe_subspace_cap(op$dim[[1L]], nc)
          subspace <- min(cap, max(subspace, if (dense_magnitude) 80L else 72L))
          # A second sparse stall can recycle the retained decomposition.
          growth <- if (sparse_magnitude && stalled) min(cap, 96L)
          cycles <- if (dense_magnitude) 48L else 64L
          steps <- if (sparse_magnitude) 4096L else if (can_exhaust) 768L else 2048L
          stream <- stream + 911L
          probe <- run_probe(tol, min(controls$restarts, cycles), wanted, subspace,
                             stream, power = steps, growth_limit = growth)
          subspace <- probe$subspace
          verdict <- assess(probe)
          if (!any(verdict$suspect) && isTRUE(probe$converged)) {
            if (prior_suspect) {
              reason <- "independent probe lost an earlier suspected intruder"
            } else if (!nonsym_power_consistent(probe$power_start, verdict, edge)) {
              reason <- "observed complement growth is inconsistent with the resolved roots"
            }
          }
          if (can_exhaust && (!isTRUE(probe$converged) || !is.null(reason))) {
            # A full search can resolve conflicting evidence on a small
            # dense operator. Never clear the warning with a partial basis.
            subspace <- nc
            probe <- run_probe(tol, wanted = wanted, subspace = nc, stream = stream)
            verdict <- assess(probe)
            if (isTRUE(probe$exhausted)) reason <- NULL
          }
        } else {
          # A stalled screen on a small complement can be settled in full.
          if (!isTRUE(probe$converged) && can_exhaust) subspace <- nc
          probe <- tight_probe(wanted, subspace, stream)
          verdict <- assess(probe)
          if (prior_suspect && !any(verdict$suspect) && !isTRUE(probe$exhausted)) {
            if (taylor) reason <- "ordinary probe lost a suspected real-part intruder"
            if (!is.null(confirm_steps)) {
              reason <- "ordinary probe lost a suspected magnitude intruder"
            }
          }
        }
        screened <- FALSE
      }
      # Escalate a crowded boundary from the actual width reached.
      if (!is.null(screen_limit)) subspace <- probe$subspace
      list(probe = probe, verdict = verdict, screened = screened,
           screen_merge = screen_merge, wanted = wanted, subspace = subspace,
           stream = stream, reason = reason)
    }
    # After finding a missed root on a small dense matrix, look for all
    # remaining intruders together. Successive narrow repairs can otherwise
    # consume the round budget one conjugate pair at a time.
    pass <- if (repaired && can_exhaust && is.matrix(source_or_null(op))) {
      probe_pass(min(nc, max(k, controls$wanted)), nc, stream = round)
    } else {
      probe_pass(controls$wanted, controls$subspace, stream = round)
    }
    # P27: boundary resolution. A clean, converged, non-exhaustive probe
    # whose best converged complement value is within crowded_gap (relative)
    # of the edge is confirmed by an independent probe (fresh start stream);
    # the two must converge the same most-preferred complement values.
    # Disagreement escalates both the wanted count and the subspace; an
    # intruder found on the way goes to the repair below; a boundary still
    # unresolved when the escalation budget runs out is inconclusive.
    clean_pass <- function(ps) {
      is.null(ps$reason) && !any(ps$verdict$suspect) && isTRUE(ps$probe$converged)
    }
    recovered <- sparse_magnitude && !pass$screened && !is.null(pass$probe$power_start)
    unresolved <- !is.null(pass$reason)
    if (clean_pass(pass) && !isTRUE(pass$probe$exhausted)) {
      v <- pass$verdict
      scale <- max(c(Mod(values), Mod(v$theta), 1e-300))
      # Relative gap from the edge to the best converged complement value
      # that does not tie with it (a tie within the margin and residual is
      # an eigenvalue of equal preference, e.g. a multiplet cut by k).
      edge_gap <- function(v) {
        cv <- v$converged_values & v$key < edge - v$margin - v$res
        if (any(cv)) (edge - max(v$key[cv])) / scale else Inf
      }
      gap <- edge_gap(v)
      record$crowding_gap <- gap
      if (gap < controls$crowded_gap) {
        cap <- nonsym_probe_subspace_cap(op$dim[[1L]], nc)
        level <- 0L
        passes <- 1L
        prev <- pass
        repeat {
          if (level >= controls$escalations || prev$subspace >= cap) {
            unresolved <- TRUE
            break
          }
          level <- level + 1L
          # Accelerate only the first independent confirmation of a
          # clean automatic sparse screen. Start from a fresh Gaussian
          # draw. Subsequent boundary searches after a warning,
          # disagreement or repair keep their ordinary starts.
          confirm_steps <- if (level == 1L && !repaired && prev$screened &&
                               sparse_magnitude && automatic_magnitude &&
                               isTRUE(prev$probe$power_start$used)) {
            as.integer(4 * ceiling(n / 12))
          }
          # A direct ranking inside a larger block needs a tight second
          # window. Only try this for a closed returned set. A split
          # conjugate pair or an unresolved warning rules it out. A
          # repaired set has already passed its new original residual
          # check and must first get a clean ordinary screen of its own.
          # A dense complement too large for the ordinary full check
          # can use the same outer window. Require a clean initial power
          # start whose growth agrees with the roots it found.
          dense_window <- dense_magnitude && automatic_magnitude && !can_exhaust &&
            !repaired && level == 1L && prev$screened &&
            isTRUE(prev$probe$power_start$used) &&
            nonsym_power_consistent(prev$probe$power_start, prev$verdict, edge)
          eligible <- dense_window || !is.null(confirm_steps) ||
            (repaired && level == 1L && prev$screened && sparse_magnitude &&
               automatic_magnitude && !is.null(start_steps))
          expand <- eligible && gap < controls$resolution && ncol(Q) == k &&
            !length(basis$unmatched) && tol <= 1e-8
          if (expand) confirm_steps <- as.integer(4 * ceiling(n / 8))
          nxt <- probe_pass(min(2L * prev$wanted, cap - 1L),
                            min(as.integer(ceiling(1.5 * prev$subspace)), cap),
                            stream = round + 1009L * passes, confirm_steps = confirm_steps,
                            tight = expand)
          passes <- passes + 1L
          if (!clean_pass(nxt)) {
            if (any(nxt$verdict$suspect)) {
              pass <- nxt
            } else {
              if (!is.null(nxt$reason)) pass <- nxt
              unresolved <- TRUE
            }
            break
          }
          resolution <- max(prev$probe$tolerance, nxt$probe$tolerance) * scale
          allowance <- max(prev$verdict$margin, nxt$verdict$margin)
          if (isTRUE(nxt$probe$exhausted) ||
              nonsym_probe_agree(prev$verdict, nxt$verdict, resolution, allowance,
                                 wanted = prev$wanted) ||
              (automatic_magnitude && nonsym_tied_probe_agree(
                prev$verdict, nxt$verdict, prev$wanted, resolution, allowance))) {
            pass <- nxt
            break
          }
          prev <- nxt
        }
        # A crowd too dense for Krylov-Schur to order by the target key:
        # converged values near the edge closer (median, relative) than the
        # resolution. On such a ring the order in which eigenvalues converge
        # is set by their angular isolation, and two independent probes can
        # agree while missing the same eigenvalue just beyond the edge.
        if (!unresolved && clean_pass(pass) && !isTRUE(pass$probe$exhausted)) {
          v <- pass$verdict
          # Only collapse ties at the solve's margin. A single loosely
          # converged probe root must not merge well-resolved distinct
          # roots throughout the window and inflate their median spacing.
          spacing <- nonsym_edge_spacing(
            c(nonsym_completeness_key(values, kind), v$key[v$converged_values]),
            take = k + pass$wanted,
            collapse = v$margin,
            scale = scale)
          record$edge_spacing <- spacing
          record$crowding_gap <- min(record$crowding_gap, edge_gap(v))
          if (recovered) {
            # Well separated returned roots can inflate the median when
            # only the complement is crowded.
            below <- nonsym_edge_spacing(v$key[v$converged_values],
                                         take = controls$wanted, collapse = v$margin,
                                         scale = scale)
            record$complement_spacing <- below
            if (is.finite(below) && below < 2 * controls$resolution) unresolved <- TRUE
          }
          if (is.finite(spacing) && spacing < 2 * controls$resolution) unresolved <- TRUE
          # Agreement allows for Ritz error. If the two gaps straddle
          # the resolution threshold the wider estimate cannot waive
          # the independent check of the enlarged window.
          if (record$crowding_gap < controls$resolution) {
            if (expand && !unresolved && is.finite(spacing) && level == 1L) {
              project <- function(X) {
                record$operator_columns <<- record$operator_columns + ncol(X)
                record$operator_block_calls <<- record$operator_block_calls + 1L
                nonsym_apply(op, X)
              }
              outside <- function(W, cutoff) {
                run_probe(tol, min(32L, controls$restarts), controls$wanted,
                          pass$subspace, stream = round + 4093L, power = confirm_steps,
                          deflate = W, start_edge = cutoff)
              }
              window <- nonsym_boundary_window(Q, values, pass, controls$wanted,
                                                scale, controls$resolution, tol,
                                                project, outside)
              record$boundary_window <- window
              if (window$outside_checked) passes <- passes + 1L
              unresolved <- !window$resolved
            } else {
              unresolved <- TRUE
            }
          }
        }
        # An unresolved boundary on a small complement: span all of it (the
        # complement Ritz values are then its whole spectrum, from a
        # backward-stable Schur form), which settles the edge either way.
        if (unresolved && can_exhaust) {
          full <- probe_pass(min(pass$wanted, nc), nc,
                             stream = round + 1009L * passes)
          passes <- passes + 1L
          if (isTRUE(full$probe$exhausted) &&
              (clean_pass(full) || any(full$verdict$suspect))) {
            pass <- full
            unresolved <- FALSE
          }
        }
        record$boundary_passes <- passes
        record$boundary_escalations <- level
        record$boundary_resolved <- !unresolved
      }
    }
    probe <- pass$probe
    verdict <- pass$verdict
    screened <- pass$screened
    screen_merge <- pass$screen_merge
    theta <- verdict$theta
    margin <- verdict$margin
    suspect <- verdict$suspect
    confirmed <- verdict$confirmed
    if (isTRUE(probe$exhausted)) {
      # Measure the gap below the edge. An intruder above the edge is
      # recorded separately and must not give a negative spacing.
      below <- verdict$key[verdict$key < edge - margin - verdict$res]
      scale <- max(c(Mod(values), Mod(theta), 1e-300))
      gap <- if (length(below)) (edge - max(below)) / scale else Inf
      record$crowding_gap <- min(record$crowding_gap %||% Inf, gap)
      record$boundary_resolved <- TRUE
    }
    record$margin <- margin
    record$probe_tolerance <- if (screened) loose_tol else tol
    record$most_preferred_complement <- if (length(theta)) {
      theta[[which.max(verdict$key)]]
    } else {
      NA_complex_
    }
    if (!any(suspect)) {
      status <- if (!probe$converged || unresolved) {
        "inconclusive"
      } else if (repaired) "repaired" else "probed"
      if (isTRUE(probe$basis_rejected)) {
        record$reason <- "complement probe lost orthogonality"
      } else if (!probe$converged) {
        record$reason <- "complement probe did not converge within its restart budget"
      } else if (!is.null(pass$reason)) {
        record$reason <- pass$reason
      } else if (unresolved) {
        record$reason <- paste(
          "boundary unresolved: the spectrum near the returned edge is too",
          "dense for the probe to order by the target (independent probes",
          "disagree, or eigenvalue spacing below the probe resolution)")
      }
      break
    }
    record$intruder_found <- TRUE
    record$intruder_confirmed <- any(confirmed)
    if (round >= controls$max_rounds) {
      status <- if (any(confirmed)) "failed" else "inconclusive"
      record$reason <- "intruder still present after the repair round budget"
      break
    }
    round <- round + 1L
    # Accept a merge when its sorted preference keys dominate the old ones
    # and at least one improves by more than the margin (the edge itself may
    # stay, e.g. when k cuts a conjugate pair).
    try_merge <- function(probe, margin) {
      merged <- nonsym_completeness_merge(op, Q, probe$basis, k,
                                          nonsym_completeness_target(kind), tol,
                                          certify_fn)
      record$operator_columns <<- record$operator_columns + merged$columns + k
      record$operator_block_calls <<- record$operator_block_calls + 2L
      record$merge_certifications <<- record$merge_certifications + 1L
      merged$improved <- length(merged$values) == k && {
        old_keys <- sort(nonsym_completeness_key(values, kind), decreasing = TRUE)
        new_keys <- sort(nonsym_completeness_key(merged$values, kind), decreasing = TRUE)
        all(new_keys >= old_keys - margin) && any(new_keys > old_keys + margin)
      }
      merged
    }
    merged <- try_merge(probe, margin)
    if ((!isTRUE(merged$certificate$passed) || !isTRUE(merged$improved)) &&
        screen_merge) {
      # The screen-basis merge fell short: fall back to the solve-tolerance
      # probe and its merge, as without the shortcut.
      probe <- tight_probe(pass$wanted, pass$subspace, round)
      verdict <- assess(probe)
      margin <- verdict$margin
      confirmed <- verdict$confirmed
      record$margin <- margin
      record$probe_tolerance <- tol
      if (length(verdict$theta)) {
        record$most_preferred_complement <- verdict$theta[[which.max(verdict$key)]]
      }
      if (!any(verdict$suspect)) {
        if ((dense_magnitude || sparse_magnitude || !is.null(record$taylor_start)) &&
            isTRUE(record$intruder_confirmed)) {
          status <- "inconclusive"
          record$reason <- "tight probe lost a previously resolved intruder"
          break
        }
        # The screen's suspect did not survive the solve tolerance. The
        # boundary was not confirmed by an independent probe on this path,
        # so a clean verdict needs the next round (same set, fresh streams).
        record$intruder_found <- FALSE
        record$intruder_confirmed <- NULL
        if (!probe$converged) {
          round <- round - 1L
          status <- "inconclusive"
          record$reason <- "complement probe did not converge within its restart budget"
          break
        }
        next
      }
      record$intruder_confirmed <- any(confirmed)
      merged <- try_merge(probe, margin)
    }
    improved <- isTRUE(merged$improved)
    if (!isTRUE(merged$certificate$passed) || !improved) {
      status <- if (any(confirmed)) "failed" else "inconclusive"
      record$reason <- if (!isTRUE(merged$certificate$passed)) {
        "the Schur-Rayleigh-Ritz merge with the complement basis did not certify"
      } else {
        "the Schur-Rayleigh-Ritz merge did not improve the returned set"
      }
      break
    }
    values <- merged$values
    vectors <- merged$vectors
    certificate <- merged$certificate
    repaired <- TRUE
  }
  record$rounds <- round
  record$seconds <- work_clock() - started
  list(status = status, record = record, repaired = repaired,
       values = values, vectors = vectors, certificate = certificate)
}

# Attach the verdict to a certificate (residual_passed keeps the residual
# meaning; passed is withheld for failed / inconclusive).
#' @keywords internal
nonsym_certificate_with_completeness <- function(cert, status, record) {
  if (is.null(cert)) {
    return(cert)
  }
  cert$residual_passed <- cert$residual_passed %||% isTRUE(cert$passed)
  cert$target_completeness <- status
  cert$target_passed <- switch(status, probed = TRUE, repaired = TRUE,
                               failed = FALSE, NA)
  cert$completeness <- record
  note <- switch(
    status,
    failed = "nonsymmetric completeness probe found a more-preferred eigenvalue outside the returned set that could not be resolved",
    inconclusive = paste0("nonsymmetric completeness probe inconclusive: ",
                          record$reason %||% "no verdict"),
    repaired = "nonsymmetric completeness probe found a more-preferred eigenvalue outside the returned set; the set was repaired by a Schur-Rayleigh-Ritz merge with the deflated complement",
    NULL
  )
  if (status %in% c("failed", "inconclusive")) {
    cert$passed <- FALSE
  }
  if (!is.null(note)) {
    cert$notes <- unique(c(cert$notes, note))
  }
  cert
}

# Is the nonsymmetric probe applicable to this problem / result?
#' @keywords internal
nonsym_completeness_eligible <- function(op, values, vectors, k, target, certify,
                                         certificate) {
  mode <- tryCatch(target_completeness_mode(NULL), error = function(e) "auto")
  isTRUE(certify) && !identical(mode, "none") &&
    !is.null(nonsym_completeness_target_kind(target)) &&
    isTRUE(certificate$passed) && is.null(certificate$target_completeness) &&
    !is.null(vectors) && length(values) == k &&
    identical(op$dtype %||% "double", "double")
}

#' @keywords internal
nonsym_completeness_mode_allows <- function(plan) {
  mode <- tryCatch(target_completeness_mode(plan$method_descriptor),
                   error = function(e) "auto")
  !identical(mode, "none")
}

# Probe a nonsymmetric result of the probed operator `op` (eigenvalues
# `values` of `op`, ranked by `target`) and return the possibly repaired
# values, vectors and certificate with the verdict attached. `certify_fn`
# re-certifies a merged set in the caller's coordinates. Results that are
# not eligible (certification off, completeness mode "none", residual
# certificate not passed, unsupported target, complex operator) are returned
# unchanged and stay "not_checked".
#' @keywords internal
nonsym_completeness_apply <- function(op, values, vectors, certificate, k,
                                      target, tol, certify, plan, certify_fn,
                                      norm_scale = certificate$scale, guard_gap = NULL) {
  out <- list(values = values, vectors = vectors, certificate = certificate,
              repaired = FALSE, columns = 0L)
  if (!nonsym_completeness_mode_allows(plan) ||
      !nonsym_completeness_eligible(op, values, vectors, k, target, certify,
                                    certificate)) {
    return(out)
  }
  check <- tryCatch(
    nonsym_completeness_check(op, values, vectors, target, tol,
                              certify_fn = certify_fn,
                              norm_scale = norm_scale,
                              screen_width = plan$controls$complement_screen,
                              allow_full_retry = plan$controls$complement_full_retry,
                              start_steps = plan$controls$complement_power %||%
                                plan$controls$complement_taylor,
                              guard_gap = guard_gap),
    error = function(e) list(
      status = "inconclusive", repaired = FALSE,
      record = list(method = "deflated_krylov_schur_probe",
                    reason = paste0("probe error: ", conditionMessage(e)))
    )
  )
  if (isTRUE(check$repaired) && !is.null(check$certificate)) {
    out$values <- check$values
    out$vectors <- check$vectors
    out$certificate <- check$certificate
    out$repaired <- TRUE
  }
  out$certificate <- nonsym_certificate_with_completeness(
    out$certificate, check$status, check$record)
  out$columns <- as.integer(check$record$operator_columns %||% 0L)
  out
}

# Hook for solve_eigen_arnoldi(): probe the native / reference Arnoldi result
# on the operator it solved. `iter` must carry vectors.
#' @keywords internal
nonsym_completeness_after_arnoldi <- function(op, iter, k, target, tol, certify,
                                              plan) {
  cert_op <- arnoldi_certificate_operator(op)
  probed <- nonsym_completeness_apply(
    op, iter$values, iter$vectors, iter$certificate, k, target, tol, certify,
    plan, guard_gap = iter$guard_gap,
    certify_fn = function(values, vectors) {
      certify_general_eigen_operator(cert_op, values, vectors, tol = tol)
    }
  )
  iter$values <- probed$values
  iter$vectors <- probed$vectors
  iter$certificate <- probed$certificate
  iter$matvecs <- as.integer((iter$matvecs %||% 0L) + probed$columns)
  # A complement projection is a block application. Preserve the older
  # column count in matvecs, and report the two costs separately.
  probe <- probed$certificate$completeness
  merges <- probe$merge_certifications %||% 0L
  if (!is.null(probe$mixed_screen) || !is.null(probe$boundary_window) || merges > 0L) {
    # A merge already includes its residual block in the legacy column
    # total. Separate that block from solve work without adding it twice.
    attempts <- nrow(iter$restart$attempt_history)
    iter$certification_operator_columns <- (attempts + merges) * k
    iter$certification_operator_block_calls <- attempts + merges
    iter$operator_columns <- iter$matvecs + attempts * k
    iter$operator_block_calls <- iter$matvecs - probed$columns +
      probed$certificate$completeness$operator_block_calls + attempts
  }
  iter
}

# Deterministic target-completeness certificate by inertia counting
# (tranche 5; the exact answer to C50).
#
# A residual certificate proves each returned pair is an eigenpair; it does
# not prove the returned SET is the requested one. For a Hermitian problem
# with an explicit matrix (and SPD B) the set can be proved complete by
# counting eigenvalues with Sylvester's law of inertia:
#
# 1. Kahan's theorem: for Hermitian C, any full-rank X and diagonal Theta,
#    there are k DISTINCT eigenvalues lambda_{j_i} of C with
#    |theta_i - lambda_{j_i}| <= ||C X - X Theta||_2 / sigma_min(X).
#    With the certificate's residual norms r_i, ||R||_2 <= ||R||_F and
#    sigma_min(X)^2 >= 1 - k * omega (omega = max |X'X - I|), so every
#    returned value has its own eigenvalue within
#        rho = ||r||_2 / sqrt(beta (1 - k omega)) + rounding,
#    where beta = 1 for B = I and beta <= lambda_min(B) otherwise (the pencil
#    is C = B^{-1/2} A B^{-1/2} with Y = B^{1/2} X).
# 2. Write the target as "the k eigenvalues with the smallest preference
#    distance f": f(l) = l (smallest), -l (largest), -|l| (largest
#    magnitude), |l - c| (nearest c). f is 1-Lipschitz, so the matched
#    eigenvalues have f <= E + rho, E = max_i f(theta_i).
# 3. Count N(t) = #{l : f(l) < t} by inertia (one or two LDL'
#    factorisations). With a margin m exceeding the factorisation's
#    backward error:
#      N(E + rho + m) == k  =>  the k matched eigenvalues are exactly the k
#                               most preferred ones: "inertia_verified";
#      N(E - rho - m) >= k  =>  k eigenvalues are strictly more preferred
#                               than the edge's matched eigenvalue: a value
#                               is missing ("inertia_failed");
#      also failed when N(E - rho - m) exceeds the number of returned values
#      that could match below that threshold;
#      otherwise the k-th and (k+1)-th eigenvalues are not separated by more
#      than the residual uncertainty (a cluster straddles the target edge):
#      "inertia_inconclusive" (no claim either way).
# Every count must come from a reliable factorisation; an unreliable count
# makes the verdict inconclusive, never verified.

#' @keywords internal
completeness_modes <- function() {
  c("auto", "inertia", "probe", "none")
}

#' @keywords internal
inertia_completeness_controls <- function() {
  num <- function(value, default) {
    value <- suppressWarnings(as.numeric(value %||% default))
    if (length(value) != 1L || !is.finite(value) || value < 0) default else value
  }
  list(
    # Wall-clock budget (seconds) below which auto mode always runs the
    # inertia certificate ...
    seconds = num(getOption("eigencore.completeness_inertia_seconds"), 0.5),
    # ... or, above it, the allowed ratio of predicted factorisation time to
    # the solve's own time.
    ratio = num(getOption("eigencore.completeness_inertia_ratio"), 1),
    # Assumed factorisation rates (flop/s) for the cost prediction.
    dense_rate = num(getOption("eigencore.completeness_dense_flop_rate"), 1e10),
    sparse_rate = num(getOption("eigencore.completeness_sparse_flop_rate"), 1.5e9)
  )
}

# Solve time for the completeness cost gates (C62). The gates allow a
# factorisation predicted to take up to `ratio` times the solve's own time;
# on an oversubscribed machine the elapsed time of the solve is inflated by
# the CPU it did not get (formerly 10-80x with spinning OpenMP threads), so
# the gates would admit a count costing minutes. The gates therefore use the
# smaller of the elapsed time and the CPU time the process received (all
# threads): unloaded, a serial solve has CPU ~ elapsed and a parallel one
# CPU > elapsed, so the elapsed time is used as before; under load the CPU
# time approximates what the solve costs on an idle core, which is also what
# the flop-rate prediction of the factorisation assumes.
#' @keywords internal
completeness_clock <- function() {
  pt <- proc.time()
  c(elapsed = pt[["elapsed"]], cpu = pt[["user.self"]] + pt[["sys.self"]])
}

#' @keywords internal
completeness_seconds_since <- function(started) {
  spent <- completeness_clock() - started
  cpu <- spent[["cpu"]]
  if (!is.finite(cpu) || cpu <= 0) {
    return(spent[["elapsed"]])
  }
  min(spent[["elapsed"]], cpu)
}

# Preference distance used by the counting argument.
#' @keywords internal
inertia_completeness_kind <- function(target) {
  kind <- if (inherits(target, "eigencore_target")) target$kind else NA_character_
  switch(
    kind,
    largest = ,
    largest_real = "largest",
    smallest = ,
    smallest_real = "smallest",
    largest_magnitude = "largest_magnitude",
    nearest = if (is.numeric(target$value) && length(target$value) == 1L &&
                  is.finite(target$value)) "nearest" else NULL,
    NULL
  )
}

#' @keywords internal
inertia_preference <- function(values, kind, center = 0) {
  switch(
    kind,
    smallest = values,
    largest = -values,
    largest_magnitude = -abs(values),
    nearest = abs(values - center)
  )
}

# Number of eigenvalues with preference distance f < t. `outward = TRUE`
# nudges unreliable boundaries so the counted region grows (t' >= t);
# `outward = FALSE` shrinks it (t' <= t). Returns list(count, t, reliable,
# factorizations, attempts).
#' @keywords internal
inertia_region_count <- function(ctx, kind, t, center = 0, outward = TRUE) {
  out <- function(count, reliable, parts, t_eff) {
    list(
      count = if (isTRUE(reliable)) count else NA_real_,
      t = t_eff,
      reliable = isTRUE(reliable),
      dense_fallback = any(vapply(parts, function(p) isTRUE(p$dense_fallback), logical(1L))),
      factorizations = sum(vapply(parts, function(p) NROW(p$attempts), numeric(1L))),
      backward_bound = max(vapply(parts, function(p) {
        b <- p$tally$backward_bound %||% NA_real_
        if (is.finite(b)) b else 0
      }, numeric(1L)))
    )
  }
  dir <- if (outward) 1 else -1
  switch(
    kind,
    smallest = {
      r <- inertia_count_nudged(ctx, t, direction = dir)
      out(r$below, r$reliable, list(r), r$s)
    },
    largest = {
      r <- inertia_count_nudged(ctx, -t, direction = -dir)
      out(r$above, r$reliable, list(r), -r$s)
    },
    largest_magnitude = {
      a <- -t
      if (!(a > 0)) {
        return(list(count = NA_real_, t = t, reliable = FALSE,
                    dense_fallback = FALSE, factorizations = 0, backward_bound = 0))
      }
      up <- inertia_count_nudged(ctx, a, direction = -dir)
      lo <- inertia_count_nudged(ctx, -a, direction = dir)
      a_eff <- min(up$s, -lo$s)
      out(up$above + lo$below, up$reliable && lo$reliable, list(up, lo),
          if (outward) -a_eff else -max(up$s, -lo$s))
    },
    nearest = {
      if (!(t > 0)) {
        return(list(count = 0, t = t, reliable = TRUE,
                    dense_fallback = FALSE, factorizations = 0, backward_bound = 0))
      }
      hi <- inertia_count_nudged(ctx, center + t, direction = dir)
      lo <- inertia_count_nudged(ctx, center - t, direction = -dir)
      t_eff <- if (outward) max(hi$s - center, center - lo$s) else
        min(hi$s - center, center - lo$s)
      out(hi$below - lo$below - lo$zero, hi$reliable && lo$reliable,
          list(hi, lo), t_eff)
    }
  )
}

# Lower bound of lambda_min(B) for SPD B by inertia: the largest
# t = d_min * 2^-j (d_min = min diag(B) >= lambda_min) with no eigenvalue of
# B below t.
#' @keywords internal
inertia_metric_lower_bound <- function(Bop) {
  bctx <- tryCatch(inertia_context(Bop), error = function(e) NULL)
  if (is.null(bctx)) {
    return(NA_real_)
  }
  if (identical(bctx$kind, "diagonal")) {
    return(min(bctx$d))
  }
  dmin <- switch(
    bctx$kind,
    tridiagonal = min(bctx$d),
    dense = min(Re(diag(bctx$A))),
    sparse = min(Matrix::diag(bctx$A))
  )
  if (!is.finite(dmin) || dmin <= 0) {
    return(NA_real_)
  }
  t <- dmin
  for (j in 0:12) {
    r <- inertia_count_nudged(bctx, t, direction = -1)
    if (isTRUE(r$reliable) && r$below == 0) {
      return(r$s)
    }
    t <- t / 4
  }
  NA_real_
}

# Run the counting argument on a certified result. `residuals` and
# `orthogonality` come from the residual certificate (absolute residual
# norms ||A x - theta B x|| and max |X'BX - I|).
#' @keywords internal
inertia_completeness_check <- function(Aop, values, residuals, orthogonality,
                                       target, Bop = NULL, ctx = NULL,
                                       vectors = NULL, edge_trial = NULL) {
  started <- proc.time()[["elapsed"]]
  kind <- inertia_completeness_kind(target)
  center <- if (identical(kind, "nearest")) as.numeric(target$value) else 0
  values <- as.numeric(values)
  k <- length(values)
  eps <- .Machine$double.eps
  record <- list(
    method = "inertia_count",
    kind = kind,
    k = k,
    edge = NA_real_,
    rho = NA_real_,
    margin = NA_real_,
    threshold_upper = NA_real_,
    count_upper = NA_real_,
    threshold_lower = NA_real_,
    count_lower = NA_real_,
    factorizations = 0,
    inertia_method = NA_character_,
    metric_lower_bound = NA_real_,
    reason = NA_character_,
    seconds = NA_real_
  )
  finish <- function(status, reason = NA_character_) {
    record$reason <- reason
    record$seconds <- proc.time()[["elapsed"]] - started
    list(status = status, record = record)
  }
  if (is.null(kind) || !k || any(!is.finite(values))) {
    return(finish("inertia_inconclusive", "target or values not supported"))
  }
  if (is.null(ctx)) {
    ctx <- tryCatch(inertia_context(Aop, Bop), error = function(e) e)
    if (inherits(ctx, "error")) {
      return(finish("inertia_inconclusive", conditionMessage(ctx)))
    }
  }
  record$inertia_method <- ctx$method
  n <- ctx$n
  if (k >= n) {
    return(finish("inertia_verified", "full spectrum returned"))
  }
  omega <- suppressWarnings(max(abs(as.numeric(orthogonality)), 0, na.rm = TRUE))
  gram_floor <- 1 - k * omega
  if (!is.finite(gram_floor) || gram_floor < 0.5) {
    return(finish("inertia_inconclusive",
                  "returned vectors are too far from orthonormal for the residual bound"))
  }
  beta <- 1
  if (!is.null(Bop)) {
    beta <- inertia_metric_lower_bound(Bop)
    record$metric_lower_bound <- beta
    if (!is.finite(beta) || beta <= 0) {
      return(finish("inertia_inconclusive", "no positive lower bound of lambda_min(B)"))
    }
  }
  residuals <- abs(as.numeric(residuals))
  if (length(residuals) != k || any(!is.finite(residuals))) {
    return(finish("inertia_inconclusive", "certificate residuals unavailable"))
  }
  vmax <- max(abs(values))
  xnorm <- sqrt((1 + omega) / beta)
  rounding <- sqrt(k) * 32 * eps * (ctx$normA + vmax * ctx$normB) * xnorm
  rho <- (residual_norm(residuals) + rounding) / sqrt(beta * gram_floor)
  f <- inertia_preference(values, kind, center)
  E <- max(f)
  record$edge <- E
  record$rho <- rho
  scale <- ctx$normA + (abs(center) + vmax) * ctx$normB
  # A relative floor of 1e-10 covers the typical factorisation backward
  # error, so the widening recount below is rarely needed; gaps smaller than
  # that are inside any practical residual bound anyway.
  margin <- max(rho, 1e-10 * scale, 64 * eps * scale)
  # P19: a shift-invert solve already factored A - sigma I next to the
  # thresholds; its backward bound predicts theirs (the same symbolic
  # pattern, comparable growth). Starting from twice that prediction avoids
  # the widening recount below in the common case, which for nearest()
  # costs two extra factorisations. The check below still widens when the
  # actual bound exceeds the margin.
  seed_bound <- ctx$seed_tally$backward_bound %||% NA_real_
  if (is.numeric(seed_bound) && length(seed_bound) == 1L && is.finite(seed_bound) &&
      seed_bound > 0) {
    margin <- max(margin, 4 * seed_bound)
  }
  # P25: prove the dense extremal count with one Cholesky factorisation
  # per spectral edge. On any inconclusive edge, run the usual count.
  chol <- inertia_deflated_cholesky_check(ctx, kind, values, vectors, E, rho,
                                          margin, f, edge_trial)
  if (!is.null(chol)) {
    record$factorizations <- record$factorizations + chol$factorizations
    if (isTRUE(chol$verified)) {
      record$proof <- "deflated_cholesky"
      record$inertia_method <- "dense_deflated_cholesky"
      record$margin <- chol$margin
      record$threshold_upper <- chol$threshold
      record$count_upper <- k
      record$cholesky_delta <- chol$delta
      if (isTRUE(chol$reused)) record$reused_cholesky <- TRUE
      if (isTRUE(chol$guarded > 0L)) {
        record$guarded_factors <- chol$guarded
        record$diagonal_guard <- edge_trial$diagonal_guard
        record$rounded_factor_bound <- edge_trial$rounded_factor_bound
        record$update_delta <- chol$update_delta
      }
      return(finish("inertia_verified"))
    }
    record$cholesky_fallback <- chol$reason
  }
  # The count is exact for A - t B + E with ||E|| <= backward_bound; the
  # matched eigenvalues sit at least `margin` from the threshold, so the
  # margin must exceed that bound (widen once if it does not).
  upper <- inertia_region_count(ctx, kind, E + rho + margin, center, outward = TRUE)
  record$factorizations <- record$factorizations + upper$factorizations
  if (isTRUE(upper$reliable) && is.finite(upper$backward_bound) &&
      upper$backward_bound >= margin) {
    margin <- 2 * upper$backward_bound
    upper <- inertia_region_count(ctx, kind, E + rho + margin, center, outward = TRUE)
    record$factorizations <- record$factorizations + upper$factorizations
  }
  record$margin <- margin
  record$threshold_upper <- upper$t
  record$count_upper <- upper$count
  if (!isTRUE(upper$reliable)) {
    return(finish("inertia_inconclusive", "inertia count above the edge was not reliable"))
  }
  if (upper$count == k) {
    return(finish("inertia_verified"))
  }
  if (upper$count < k) {
    # Contradicts Kahan's bound: the residual certificate or the count is
    # wrong. Make no claim.
    return(finish("inertia_inconclusive",
                  "fewer eigenvalues than returned values inside the residual bound"))
  }
  lower <- inertia_region_count(ctx, kind, E - rho - margin, center, outward = FALSE)
  record$factorizations <- record$factorizations + lower$factorizations
  record$threshold_lower <- lower$t
  record$count_lower <- lower$count
  if (!isTRUE(lower$reliable)) {
    return(finish("inertia_inconclusive", "inertia count below the edge was not reliable"))
  }
  if (lower$count >= k) {
    return(finish("inertia_failed",
                  "at least k eigenvalues are strictly more preferred than the returned edge"))
  }
  could_match <- sum(f - rho < lower$t)
  if (lower$count > could_match) {
    return(finish("inertia_failed",
                  "an eigenvalue among the k most preferred has no returned value within the residual bound"))
  }
  finish("inertia_inconclusive",
         "the k-th and (k+1)-th eigenvalues are not separated by more than the residual bound")
}

# For one real symmetric eigenpair, the residual encloses an eigenvalue
# within rho of theta. If there were another beyond the threshold, the
# sum of their squared distances from trace(A)/n would exceed that sum for
# the entire spectrum. Thus the corresponding inertia count is exactly 1.
# For magnitude, the reverse triangle inequality covers the opposite sign.
#' @keywords internal
inertia_dense_separation <- function(op, target, theta, cert, edge_trial = NULL) {
  A <- source_or_null(op)
  if (!is.matrix(A) || !is.double(A) || !isTRUE(dense_exact_symmetric_flag(op)) ||
      length(cert$residuals) != 1L || !is.finite(cert$residuals) ||
      !isTRUE(cert$max_orthogonality_loss < 0.5)) return(NULL)
  spread <- dense_lanczos_spread(op, A)
  if (is.null(spread)) return(NULL)
  center <- spread[[1L]]
  radius <- spread[[2L]]
  # The certified vector has norm above 1/2. Include rounding of the
  # matrix-vector product and choose a threshold strictly outside rho.
  rounding <- 64 * nrow(A) * .Machine$double.eps * two_norm_upper_bound(op)
  rho <- 2 * abs(cert$residuals) + rounding
  margin <- max(rho, 64 * .Machine$double.eps * abs(theta))
  kind <- inertia_completeness_kind(target)
  edge <- inertia_preference(theta, kind)
  threshold <- edge + rho + margin
  first <- abs(theta - center) - rho
  other <- switch(kind, largest = -threshold - center, smallest = center - threshold,
                  largest_magnitude = -threshold - abs(center), NA_real_)
  if (!all(is.finite(c(first, other, threshold))) || min(first, other) <= 0) return(NULL)
  interior <- NULL
  if (residual_norm(c(first, other)) <= 1.01 * radius) {
    # The auxiliary residuals must enclose distinct roots, all outside
    # the requested tail. No ordering or orthogonality assumption about
    # these additional vectors is necessary.
    values <- edge_trial$interior_values
    res <- edge_trial$interior_residuals
    if (!isTRUE(edge_trial$accepted) || isTRUE(edge_trial$factored) ||
        !length(values) || length(values) != length(res) ||
        any(!is.finite(values)) || any(!is.finite(res)) || any(res < 0)) return(NULL)
    err <- 2 * res + rounding
    lower <- abs(values - center) - err
    ord <- order(values)
    lo <- (values - err)[ord]
    hi <- (values + err)[ord]
    if (any(!is.finite(lower)) || any(lower <= 0) ||
        any(inertia_preference(values, kind) - err <= threshold) ||
        any(hi[-length(hi)] >= lo[-1L]) ||
        residual_norm(c(first, other, lower)) <= 1.01 * radius) return(NULL)
    interior <- list(values = values, rho = err, distance = lower)
  }
  out <- list(
    method = "inertia_count", kind = kind, k = 1L, edge = edge, rho = rho,
    margin = margin, threshold_upper = threshold, count_upper = 1L,
    threshold_lower = NA_real_, count_lower = NA_real_, factorizations = 0L,
    inertia_method = "dense_frobenius_bound", proof = "frobenius_separation",
    center = center, centered_norm_bound = radius, repaired = FALSE,
    reason = "the centered Frobenius norm excludes a second eigenvalue"
  )
  if (!is.null(interior)) {
    out$interior <- interior
    out$reason <- "the centered Frobenius norm and disjoint interior intervals exclude a second extreme"
  }
  out
}

inertia_cholesky_min_n <- function() {
  value <- suppressWarnings(as.numeric(
    getOption("eigencore.completeness_cholesky_min_n", 400)))
  if (length(value) == 1L && !is.na(value)) value else 400
}

# The solver cannot predict its final running time. Use only the fixed
# part of the auto budget for an early factorization. The regular gate
# still has to pass before the certificate can use it.
inertia_edge_factor_allowed <- function(n, target_kind) {
  if (n > 4096L || n < inertia_cholesky_min_n()) return(FALSE)
  controls <- inertia_completeness_controls()
  cost <- inertia_factor_cost(list(kind = "dense", n = n))
  predicted <- (if (target_kind == 3L) 2 else 1) * cost$flops / controls$dense_rate
  is.finite(predicted) && predicted <= controls$seconds
}

# P25: deflated Cholesky proof of the verified dense extremal case.
#
# For the k smallest of M = sign * A (sign = 1 for smallest, -1 for
# largest; f = sign * lambda is the preference distance) with threshold
# s = E + rho + m (E = max f(theta), the count's upper threshold), factor
#   H = M - s I + gamma X X',   gamma = 2 (s - min f(theta)) > 0,
# with dpotrf. Let F be the rounding of forming H and Delta the Cholesky
# backward error (R'R = H_computed + Delta, |Delta| <= gamma_{n+1} |R'||R|,
# Higham, Thm 10.3, any evaluation order). For v in null(X') (dimension
# >= n - k): v'(M - sI)v = v'R'Rv - v'(Delta + F)v > -delta ||v||^2 with
#   delta = 2 (gamma_{n+1} ||R||_F^2 + gamma_{k+2} (gamma ||X||_F^2 + ||A||_1 + |s|))
# (the factor 2 is slack), since R is nonsingular. By Courant-Fischer M has
# at least n - k eigenvalues above s - delta, i.e. at most k with
# f < s - delta. Kahan gives k distinct eigenvalues with f <= E + rho =
# s - m < s - delta (when m > delta): they are exactly the k most preferred
# ones and every other eigenvalue has f > s - delta. This is the verdict
# N(s - delta) = k of the inertia count, a proof, so the status stays
# "inertia_verified". A failed factorisation (an eigenvalue near or beyond
# the threshold, or a wrong set) or delta >= m proves nothing; the caller
# then runs the ordinary count, which also distinguishes failed from
# inconclusive.
#
# For largest magnitude take f = -abs(lambda), s < 0. Apply the same
# argument to -A with the positive Ritz vectors and A with the negative
# ones, using the same s and gamma for both. This bounds the two disjoint
# tails by k+ and k-, including a zero bound on an empty tail. With the
# larger delta the bounds hold simultaneously, and k+ + k- = k. No sign
# assumption about the unseen spectrum is needed.
#
# Cost rule: used for real dense standard problems (no B) with an extremal
# target, the returned vectors available, and
# n >= getOption("eigencore.completeness_cholesky_min_n", 400) (Inf turns
# it off). Below that size both factorisations take a few milliseconds and
# the count is kept for its richer diagnostics. Returns NULL when not
# applicable, otherwise list(verified, ...).
#' @keywords internal
inertia_deflated_cholesky_check <- function(ctx, kind, values, vectors, E, rho,
                                            margin, f, edge_trial = NULL) {
  min_n <- inertia_cholesky_min_n()
  k <- length(values)
  if (is.null(vectors) || !kind %in% c("largest", "smallest", "largest_magnitude") ||
      !identical(ctx$kind, "dense") || isTRUE(ctx$generalized) ||
      isTRUE(ctx$complex) || !is.null(ctx$B) || ctx$n < min_n ||
      !is.matrix(vectors) || !is.double(vectors) || nrow(vectors) != ctx$n ||
      ncol(vectors) != k || k < 1L || k >= ctx$n || any(!is.finite(vectors))) {
    return(NULL)
  }
  n <- ctx$n
  eps <- .Machine$double.eps
  g <- function(m) m * eps / (1 - m * eps)
  both <- identical(kind, "largest_magnitude")
  signs <- switch(kind, largest = -1, smallest = 1, largest_magnitude = c(-1, 1))
  xf2 <- sum(vectors^2)
  delta_for <- function(s, gamma, frob2, deflator2 = xf2) {
    2 * (g(n + 1) * frob2 + g(k + 2) * (gamma * deflator2 + ctx$normA + abs(s)))
  }
  # The rank-one update can use ANY vector. The trial used a preliminary
  # Ritz vector to form H and improved the pair using the same factor.
  # Use that deflator's norm for formation error, and the final pair's
  # E and rho for the lower count. For LM, the opposite tail was bounded
  # with an unmodified triangle. factor_norm2 is the larger of the two.
  a <- edge_trial
  guarded <- a$guarded_factors %||% 0L
  attempted <- a$guarded_attempts %||% 0L
  if (k == 1L && isTRUE(a$accepted) && isTRUE(a$factored) &&
      isTRUE(guarded >= 0L && guarded <= attempted && attempted <= length(signs)) &&
      isTRUE(a$factorizations == length(signs) + attempted - guarded) &&
      isTRUE(a$sign %in% signs) && isTRUE(a$sign * values == E) &&
      isTRUE(!both || a$shift < 0) && isTRUE(a$bump > 0) &&
      isTRUE(a$deflator_norm2 > 0) && isTRUE(a$factor_norm2 > 0)) {
    m <- a$shift - E - rho
    delta <- delta_for(a$shift, a$bump, a$factor_norm2, a$deflator_norm2)
    update_delta <- 0
    if (guarded > 0L) {
      # A fully rounded triangle must cover the measured factor error
      # with its initial diagonal subtraction. The mixed update instead
      # subtracts a row allowance at every block. Both leave only double
      # errors to charge. Allow two double subtractions per update and
      # bound the sum of panel product norms by twice ||L||_F^2.
      if (!isTRUE(is.finite(a$diagonal_guard) && a$diagonal_guard > 0) ||
          !isTRUE(is.finite(a$update_width) && a$update_width > 0)) return(NULL)
      bound <- a$rounded_factor_bound
      if (!is.null(bound) &&
          !isTRUE(is.finite(bound) && bound > 0 && bound <= a$diagonal_guard)) return(NULL)
      terms <- sqrt(n) * (ctx$normA + abs(a$shift) + a$diagonal_guard) +
        a$bump * a$deflator_norm2 + 2 * a$factor_norm2
      update_delta <- 2 * g(2 * ceiling(n / a$update_width)) * terms
      delta <- delta + update_delta
    }
    if (is.finite(m) && is.finite(delta) && m > delta) {
      return(list(verified = TRUE, reused = TRUE, factorizations = a$factorizations,
                  guarded = guarded, update_delta = update_delta,
                  margin = m, delta = delta, threshold = a$shift - delta))
    }
  }
  trA <- max(signs * sum(diag(ctx$A)))
  # ||R||_F^2 = trace(R'R) ~ trace(H): widen the margin up front when the
  # predicted delta would not fit (large n), as the count widens for its own
  # backward bound.
  m <- margin
  for (pass in 1:2) {
    s <- E + rho + m
    gamma <- 2 * (s - min(f))
    if (!is.finite(gamma) || !is.finite(s) || (both && s >= 0)) return(NULL)
    pred <- delta_for(s, gamma, max(trA - n * s + gamma * xf2, 0) * 1.01)
    if (!is.finite(pred)) return(NULL)
    if (pred < m || pass == 2L) break
    m <- 2 * pred
  }
  delta <- 0
  for (i in seq_along(signs)) {
    sign <- signs[[i]]
    X <- if (both) vectors[, sign * values < 0, drop = FALSE] else vectors
    out <- tryCatch(
      .Call("eigencore_dense_deflated_cholesky", ctx$A, X, sign, s, gamma,
            PACKAGE = "eigencore"),
      error = function(e) NULL
    )
    if (is.null(out)) {
      return(list(verified = FALSE, factorizations = i, reason = "factorisation error"))
    }
    if (out[[1L]] != 0) {
      return(list(verified = FALSE, factorizations = i,
                  reason = "H = sign A - s I + gamma X X' is not positive definite"))
    }
    delta <- max(delta, delta_for(s, gamma, out[[2L]]))
    if (!is.finite(delta) || delta >= m) {
      return(list(verified = FALSE, factorizations = i,
                  reason = "rounding bound exceeds the margin"))
    }
  }
  list(verified = TRUE, factorizations = length(signs),
       margin = m, delta = delta, threshold = s - delta)
}

# Item 2 (tranche 5 phase 2): a shift-invert solve already factored
# A - sigma I. Its simplicial LDL' factor seeds the context (later shifts run
# Matrix::update on it, reusing the symbolic analysis) and its tally answers
# a count at sigma itself without refactoring. A positive definite shift's
# factor converted from a relaxed supernodal LL' no longer carries the
# amalgamation zeros (C63: the bridge drops them), so it seeds the symbolic
# analysis too.
#' @keywords internal
inertia_seed_context <- function(ctx, seed) {
  if (is.null(seed) || !identical(ctx$kind, "sparse") || !is.null(ctx$B) ||
      !methods::is(seed$factor, "CHMsimpl") ||
      !identical(as.integer(methods::slot(seed$factor, "Dim")), c(ctx$n, ctx$n))) {
    return(invisible(ctx))
  }
  if (is.null(ctx$factor)) {
    ctx$factor <- seed$factor
    ctx$seeded_symbolic <- TRUE
  }
  tally <- seed$tally
  if (is.list(tally) && isTRUE(tally$ok)) {
    tally$sigma <- seed$sigma
    tally$factor_nnz <- sum(as.numeric(methods::slot(seed$factor, "nz")))
    tally$max_pivot <- tally$max_pivot %||% NA_real_
    ctx$seed_tally <- tally
  }
  invisible(ctx)
}

# Should this solve use the inertia certificate? Returns list(use, reason,
# predicted_seconds, ctx).
#' @keywords internal
inertia_completeness_gate <- function(problem, mode, k, solve_seconds = NA_real_,
                                      controls = inertia_completeness_controls(),
                                      seed = NULL) {
  no <- function(reason) list(use = FALSE, reason = reason, ctx = NULL,
                              predicted_seconds = NA_real_)
  if (!mode %in% c("auto", "inertia")) {
    return(no("mode"))
  }
  op <- problem$A
  if (!inherits(op, "eigencore_operator") ||
      !identical(op$structure$kind, "hermitian")) {
    return(no("not Hermitian"))
  }
  kind <- inertia_completeness_kind(problem$target)
  if (is.null(kind)) {
    return(no("target"))
  }
  # nearest targets (two factorisations per threshold) are counted in auto
  # mode too when the cost gate below passes; an unreliable count is
  # inconclusive, never verified.
  source <- inertia_matrix_of(op)
  if (is.null(source) ||
      (!is.null(problem$metric) && is.null(inertia_matrix_of(problem$metric)))) {
    return(no("no explicit matrix source"))
  }
  per_threshold <- if (kind %in% c("largest_magnitude", "nearest")) 2 else 1
  budget <- max(controls$seconds,
                controls$ratio * (if (is.finite(solve_seconds)) solve_seconds else 0))
  # For real dense standard problems the cost depends only on n. When
  # the count exceeds the budget, avoid the full matrix norm scan needed
  # to initialise its context. Use the same cost model as the count.
  if (identical(mode, "auto") && is.null(problem$metric) &&
      is.matrix(source) && is.double(source) && !is.complex(source)) {
    cost <- inertia_factor_cost(list(kind = "dense", n = nrow(source)))
    predicted <- per_threshold * cost$flops / controls$dense_rate
    if (is.finite(predicted) && predicted > budget) {
      return(list(use = FALSE, reason = "predicted factorisation cost exceeds the gate",
                  ctx = NULL, predicted_seconds = predicted))
    }
  }
  ctx <- tryCatch(inertia_context(op, problem$metric), error = function(e) e)
  if (inherits(ctx, "error")) {
    return(no(paste0("inertia context: ", conditionMessage(ctx))))
  }
  inertia_seed_context(ctx, seed)
  cost <- if (is.null(problem$metric) && is.null(ctx$factor)) {
    operator_memoised_value(op, "inertia_factor_cost", inertia_factor_cost(ctx))
  } else {
    inertia_factor_cost(ctx)
  }
  rate <- if (identical(ctx$kind, "sparse")) controls$sparse_rate else controls$dense_rate
  predicted <- per_threshold * cost$flops / rate
  if (identical(mode, "inertia")) {
    return(list(use = TRUE, reason = "requested", ctx = ctx,
                predicted_seconds = predicted))
  }
  if (!is.finite(predicted)) {
    return(list(use = FALSE, reason = "factorisation cost unknown", ctx = NULL,
                predicted_seconds = predicted))
  }
  if (predicted <= budget) {
    list(use = TRUE, reason = "cost gate passed", ctx = ctx,
         predicted_seconds = predicted)
  } else {
    list(use = FALSE, reason = "predicted factorisation cost exceeds the gate",
         ctx = NULL, predicted_seconds = predicted)
  }
}

# Inertia certificate with repair for a standard Hermitian result: on
# inertia_failed, the deflated-complement probe/repair runs (and, when the
# probe sees no intruder, a deflated complement solve from a deterministic
# start), then the count is repeated. Returns a check object for
# result_with_completeness().
#' @keywords internal
inertia_completeness_run <- function(problem, values, vectors, cert, tol, ctx,
                                     gate = NULL,
                                     controls = target_completeness_controls()) {
  started <- proc.time()[["elapsed"]]
  target <- problem$target
  op <- problem$A
  check <- inertia_completeness_check(
    op, values, cert$residuals, cert$orthogonality, target,
    Bop = problem$metric, ctx = ctx, vectors = vectors
  )
  record <- check$record
  record$repaired <- FALSE
  record$rounds <- 0L
  record$operator_columns <- 0L
  record$operator_block_calls <- 0L
  record$gate <- gate$reason %||% NA_character_
  record$predicted_seconds <- gate$predicted_seconds %||% NA_real_
  record$reused_symbolic <- isTRUE(ctx$seeded_symbolic)
  status <- check$status
  V <- vectors
  repairable <- identical(status, "inertia_failed") && is.null(problem$metric) &&
    !is.null(V) && !is.null(completeness_target_kind(target))
  if (repairable) {
    kind <- completeness_target_kind(target)
    residuals <- cert$residuals
    round <- 0L
    while (identical(status, "inertia_failed") && round < controls$max_rounds) {
      round <- round + 1L
      margin <- completeness_margin(values, residuals, numeric(), tol, cert$scale)
      probe <- completeness_probe(op, values, V, kind, margin,
                                  block = controls$block, steps = controls$steps,
                                  stream = round)
      record$operator_columns <- record$operator_columns + probe$columns
      record$operator_block_calls <- record$operator_block_calls + probe$block_calls
      if (!length(probe$theta) ||
          !any(completeness_beyond(probe$theta, completeness_edge(values, kind),
                                   margin, kind))) {
        # The count proves a value is missing but the short probe did not
        # see it: solve the deflated complement from a deterministic start.
        probe <- list(theta = numeric(), Y = matrix(0, nrow(V), 0L), exhausted = FALSE)
      }
      fixed <- completeness_repair_round(op, values, V, target, kind, tol, probe, margin)
      record$operator_columns <- record$operator_columns + fixed$columns
      record$operator_block_calls <- record$operator_block_calls + fixed$block_calls
      values <- fixed$values
      V <- fixed$vectors
      AV <- as.matrix(apply_operator(op, V))
      residuals <- col_norms(AV - sweep(V, 2L, values, `*`))
      record$operator_columns <- record$operator_columns + ncol(V)
      record$operator_block_calls <- record$operator_block_calls + 1L
      orth <- max(abs(crossprod(V) - diag(length(values))))
      again <- inertia_completeness_check(op, values, residuals, orth, target, ctx = ctx,
                                          vectors = V)
      record$factorizations <- record$factorizations + again$record$factorizations
      keep <- c("edge", "rho", "margin", "threshold_upper", "count_upper",
                "threshold_lower", "count_lower", "reason")
      record[keep] <- again$record[keep]
      status <- again$status
      record$repaired <- TRUE
    }
    record$rounds <- round
  }
  record$reused_counts <- as.integer(ctx$seed_hits %||% 0L)
  record$seconds <- proc.time()[["elapsed"]] - started
  list(
    status = status,
    record = record,
    repaired = isTRUE(record$repaired),
    values = values,
    vectors = V
  )
}

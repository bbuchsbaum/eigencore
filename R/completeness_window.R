# A probe cannot rank a sub-resolution gap. Instead include a whole
# group of neighbours in a small invariant subspace, rank *all* its
# roots directly and check the new outer boundary independently.
# Only used after two agreeing clean searches with no unpaired roots.
#' @keywords internal
nonsym_boundary_window <- function(Q, values, pass, m, scale, resolution,
                                    tol, apply, outside) {
  k <- length(values)
  v <- pass$verdict
  p <- pass$probe
  result <- list(resolved = FALSE, added = m, outside_checked = FALSE)
  # The fully converged second window supplies m neighbours and a
  # prediction for the next m roots. Never split a tie at the new edge.
  prefix <- seq_len(2L * m)
  separation <- 2 * resolution * scale
  if (ncol(Q) != k || !isTRUE(p$power_start$used) ||
      !nonsym_power_consistent(p$power_start, v, min(Mod(values))) ||
      length(v$key) < 2L * m || !all(v$converged_values[prefix]) ||
      min(v$key[seq_len(m)] - v$res[seq_len(m)]) -
        max(v$key[m + seq_len(m)] + v$res[m + seq_len(m)]) <=
        separation + 2 * v$margin) return(result)
  spacing <- nonsym_edge_spacing(v$key[prefix], m, v$margin, scale)
  if (!is.finite(spacing) || spacing < 2 * resolution) return(result)

  # The retained Schur basis need not be in preference order. Extract
  # the wanted directions from its compression on the original matrix.
  X <- p$basis
  projected <- eigen(crossprod(X, apply(X)), symmetric = FALSE)
  Y <- projected$vectors[, seq_len(m), drop = FALSE]
  U <- nonsym_orthonormalize(X %*% Y, Q)
  if (ncol(U) != m) return(result)
  W <- cbind(Q, U)
  if (max(abs(crossprod(W) - diag(k + m))) > 1e-10) return(result)
  AW <- apply(W)
  H <- crossprod(W, AW)
  defect <- residual_norm(AW - W %*% H)
  result$invariance_defect <- defect
  if (!is.finite(defect) || defect > sqrt(k + m) * tol * scale) return(result)

  # eigen(..., symmetric = FALSE) sorts by decreasing modulus. Match
  # each occurrence separately, including the signs of conjugate pairs.
  block <- eigen(H, symmetric = FALSE)
  keys <- Mod(block$values)
  gap <- keys[k] - keys[k + 1L]
  margin <- max(v$margin, 2 * defect, 256 * .Machine$double.eps * scale)
  # Measure conditioning of the small eigenvector matrix. The real
  # representation has the same singular values, each repeated twice.
  B <- block$vectors
  if (is.complex(B)) {
    B <- rbind(cbind(Re(B), -Im(B)), cbind(Im(B), Re(B)))
  }
  singular <- svd(B, nu = 0L, nv = 0L)$d
  condition <- max(singular) / min(singular)
  result$condition <- condition
  result$inner_gap <- gap / scale
  if (!is.finite(condition) || gap <= 8 * condition * margin) return(result)
  matches <- function(roots, remaining) {
    for (root in roots) {
      distances <- Mod(remaining - root)
      best <- which.min(distances)
      if (distances[best] > margin) return(FALSE)
      remaining <- remaining[-best]
    }
    TRUE
  }
  if (!matches(values, block$values[seq_len(k)]) ||
      !matches(v$theta[seq_len(m)], block$values[k + seq_len(m)])) return(result)

  # Exclude the entire enlarged space. A third independent start must
  # reproduce the other half of the second window, at the solve
  # tolerance, with the original resolution applied at the outer edge.
  edge <- min(keys)
  result$outside_checked <- TRUE
  check <- outside(W, edge)
  if (!isTRUE(check$converged) || !isTRUE(check$power_start$used) ||
      length(check$theta) < m || all(Re(check$theta) >= 0) ||
      all(Re(check$theta) <= 0)) return(result)
  tail <- list(theta = check$theta, key = Mod(check$theta),
               res = check$residuals, margin = margin)
  tail$converged_values <- tail$res <= tol * tail$key
  result$outer_gap <- (edge - max(tail$key)) / scale
  v$converged_values[seq_len(m)] <- FALSE
  result$resolved <- all(tail$converged_values[seq_len(m)]) &&
    edge - max(tail$key[seq_len(m)] + tail$res[seq_len(m)]) > separation + 2 * margin &&
    nonsym_power_consistent(check$power_start, tail, edge) &&
    nonsym_probe_agree(v, tail, tol * scale, margin, wanted = m)
  result
}

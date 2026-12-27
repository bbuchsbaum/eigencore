# Shared tests of real operators with known conjugate pairs.
# Each front end supplies a spectrum, ranks, seeds and target directions.
blocks <- function(z) {
  j <- 2L * seq_along(z)
  sparseMatrix(i = c(j - 1L, j, j - 1L, j), j = c(j - 1L, j - 1L, j, j),
               x = c(Re(z), Im(z), -Im(z), Re(z)))
}

exercise_sparse_set <- function(d, spectrum, study, route, powered) {
  ns <- asNamespace("eigencore")
  check <- ns$nonsym_completeness_check
  tol <- 1e-8
  real_edge <- !is.null(d$dir)
  set.seed(d$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  n <- d$n
  k <- d$k
  h <- (k + 1L) %/% 2L
  z <- spectrum(d$style, n / 2L, h)
  if (real_edge) z <- d$dir * z
  target <- if (!real_edge) largest_magnitude() else if (d$dir == 1L) largest_real() else smallest_real()
  perm <- sample.int(n)
  U <- blocks(exp(1i * runif(n / 2, .15, 1.4)))[, perm]
  D <- Diagonal(x = exp(runif(n, -log(d$cond) / 2, log(d$cond) / 2)))
  L <- D %*% U
  A <- L %*% blocks(z) %*% t(U) %*% Diagonal(x = 1 / diag(D))
  if (route == "dense") A <- as.matrix(A)
  if (study == "reflect" || (study == "window" && route == "dense")) {
    # H = I - 2uu'. Form H A H and H L without assembling H.
    u <- rnorm(n)
    u <- u / sqrt(sum(u^2))
    reflect <- function(X) X - 2 * tcrossprod(u, drop(crossprod(u, X)))
    A <- t(reflect(t(reflect(A))))
    L <- reflect(as.matrix(L))
    stopifnot(sum(A == 0) < n)
  }
  s <- 2^d$power
  op <- as_operator(A * s)
  # At low rank use the actual automatic real-part plan. In particular,
  # the option to span a stalled complement must not enable rounding.
  retry <- FALSE
  if (real_edge && route == "dense" && k < 4L) {
    plan <- plan_solver(eigen_problem(op, target = target), k = k, left_vectors = "none")
    retry <- isTRUE(plan$controls$complement_full_retry)
    stopifnot(is.null(plan$controls$complement_screen), retry == (n > 1024L && n <= 2048L))
  }
  certificate_op <- ns$arnoldi_certificate_operator(op)
  certify <- function(values, vectors) {
    ns$certify_general_eigen_operator(certificate_op, values, vectors, tol = tol)
  }
  # Use the known similarity for vectors, and rank the full original
  # spectrum independently. For odd k either sign of the last pair works.
  pair <- function(index) {
    j <- 2L * index
    V <- as.matrix(L[, j - 1L]) - 1i * as.matrix(L[, j])
    V <- sweep(V, 2, sqrt(colSums(Mod(V)^2)), "/")
    ix <- seq_len(k)
    list(values = c(z[index], Conj(z[index]))[ix] * s,
         vectors = cbind(V, Conj(V))[, ix, drop = FALSE])
  }
  key <- if (real_edge) d$dir * Re(z) else Mod(z)
  wanted <- order(key, decreasing = TRUE)[seq_len(h)]
  stopifnot(max(wanted) == h + 1L, !h %in% wanted)
  correct <- pair(wanted)
  wrong <- pair(seq_len(h))
  value_error <- function(v) {
    if (length(v) != k || any(!is.finite(v))) return(Inf)
    v <- v / s
    distance <- numeric(k)
    for (i in seq_len(k)) {
      root <- correct$values[i] / s
      diff <- Mod(v - root)
      if (k %% 2L && i == h) diff <- pmin(diff, Mod(v - Conj(root)))
      j <- which.min(diff)
      distance[i] <- diff[j]
      v <- v[-j]
    }
    max(distance) / max(Mod(z))
  }
  residual <- function(v, X) {
    AX <- as.matrix(A %*% Re(X)) + 1i * as.matrix(A %*% Im(X))
    max(sqrt(colSums(Mod(AX - sweep(X, 2L, v / s, "*"))^2)) /
          (sqrt(colSums(Mod(X)^2)) * (norm(A, "I") + Mod(v / s))))
  }
  stopifnot(value_error(wrong$values) > tol, value_error(correct$values) < tol,
            residual(wrong$values, wrong$vectors) < 1e-12,
            residual(correct$values, correct$vectors) < 1e-12)
  one <- function(task) {
    supplied <- if (task == "valid") correct else wrong
    verify <- if (task == "repair") certify else function(...) list(passed = FALSE)
    params <- c(list(op = op), supplied, list(target = target, tol = tol, certify_fn = verify))
    if (route == "dense") {
      # The dense real-part plan uses 48 columns from rank four.
      # The few study checks ranks 1 to 3 without a wider first screen.
      if (real_edge && k >= 4L) params$screen_width <- 48L
      if (retry) params$allow_full_retry <- TRUE
      if (!real_edge && study != "few") params$screen_width <- 56L
    } else if (route != "ordinary") {
      params$screen_width <- if (real_edge) 40L else 36L
      if (powered && route == "screen") {
        params$start_steps <- if (real_edge) {
          256L
        } else if (exists("sparse_magnitude_start_steps", ns, inherits = FALSE)) {
          ns$sparse_magnitude_start_steps(n, k)
        } else if (n <= 1024L) 144L else 384L
      }
    }
    state <- .Random.seed
    result <- do.call(check, params)
    stopifnot(identical(.Random.seed, state))
    r <- result$record
    starts <- r$power_starts
    if (real_edge && !is.null(r$taylor_start)) {
      stopifnot(r$taylor_start$degree == 16L, r$taylor_start$argument == 12,
                r$taylor_start$steps == 256L, r$taylor_start$columns %% 16L == 0L)
      starts <- list(r$taylor_start)
    }
    charged <- sum(vapply(starts, function(a) a$columns, integer(1)))
    used <- sum(vapply(starts, function(a) if (a$used) a$columns else 0L, integer(1)))
    stopifnot(charged >= used, charged <= r$operator_columns, charged <= r$operator_block_calls)
    if (powered && route == "screen") stopifnot(charged > 0L)
    if (!real_edge && route == "dense") {
      stopifnot(charged > 0L, starts[[1L]]$steps == if (n <= 1024L) 192L else 256L)
      if (!is.null(r$mixed_screen$discarded_start)) {
        stopifnot(identical(starts[[1L]], r$mixed_screen$discarded_start),
                  starts[[2L]]$steps == starts[[1L]]$steps)
      }
    }
    if (real_edge && route != "screen") stopifnot(charged == 0L)
    err <- value_error(result$values)
    res <- residual(result$values, result$vectors)
    passed <- result$status %in% c("probed", "repaired")
    if (result$status == "repaired") stopifnot(task == "repair", result$certificate$passed)
    row <- data.frame(d, study, route, task, powered, status = result$status,
               passed, err, res, miss = passed && (err > tol || res > tol),
               charged, used, columns = r$operator_columns, restarts = r$restarts,
               stalled_exhaustions = if (is.null(r$stalled_exhaustions)) 0L else r$stalled_exhaustions,
               reason = if (is.null(r$reason)) "" else r$reason)
    if (study == "window") {
      window <- r$boundary_window
      row$expanded <- !is.null(window)
      row$checked_outside <- isTRUE(window$outside_checked)
      row$resolved <- isTRUE(window$resolved)
      row$inner_gap <- if (is.null(window$inner_gap)) NA_real_ else window$inner_gap
      row$outer_gap <- if (is.null(window$outer_gap)) NA_real_ else window$outer_gap
      if (row$resolved) {
        stopifnot(row$checked_outside, passed, r$boundary_passes == 3L,
                  r$boundary_resolved, r$crowding_gap < 1e-4,
                  window$outer_gap > 2e-4, window$condition >= 1,
                  is.finite(window$invariance_defect))
      }
    }
    row
  }
  do.call(rbind, lapply(c("omit", "repair", "valid"), one))
}

run_set_checks <- function(cases, spectrum, study, route, out) {
  check <- asNamespace("eigencore")$nonsym_completeness_check
  powered <- "start_steps" %in% names(formals(check))
  if (!is.null(cases$dir) && route == "screen") stopifnot(powered)
  cat(find.package("eigencore"), sessionInfo()$BLAS, study, route, "start support", powered, "\n")
  stopifnot(!anyDuplicated(cases$seed))
  for (i in seq_len(nrow(cases))) {
    rows <- exercise_sparse_set(cases[i, ], spectrum, study, route, powered)
    write.table(rows, out, row.names = FALSE, sep = ",", col.names = i == 1L, append = i > 1L)
    if (i %% 32L == 0L) cat(i, "of", nrow(cases), "\n")
  }
  x <- read.csv(out)
  print(with(x, table(task, status)))
  print(subset(x, miss))
  print(subset(x, task == "valid" & status == "failed"))
  stopifnot(nrow(x) == 3L * nrow(cases), !any(x$miss), !any(x$passed[x$task == "omit"]),
            !any(x$status[x$task == "valid"] == "failed"),
            any(x$passed[x$task == "valid"]), any(x$passed[x$task == "repair"]))
}

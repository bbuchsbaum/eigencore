#ifndef EIGENCORE_LANCZOS_EDGE_H
#define EIGENCORE_LANCZOS_EDGE_H

// Included after the dense operator and the thick-restart result packer.
// Only the automatic, exactly symmetric, one-pair route uses this trial.
// Loss of Lanczos orthogonality can give misleading projected gaps and
// residuals. Both serve as scheduling hints only. Reapply A, then require
// the ordinary certificate and target completeness checks in R.
namespace lanczos_edge {

struct Projection {
  std::vector<double> z, diag, off, values, vectors, work;
  std::vector<int> iwork;
  double theta = 0, gap = 0, estimate = 0;
  explicit Projection(int m)
      : z(m), diag(m), off(m), values(m), vectors(2 * m), work(20 * m), iwork(10 * m) {}

  // Two adjacent Ritz values at the selected end estimate how early
  // we can hand off to inverse iteration. Magnitude needs both ends.
  bool update(int kind, int m, const double* d, const double* e) {
    const char job = 'V', range = 'I';
    double lo = 0, hi = 0, abstol = 0;
    int lw = 20 * m, liw = 10 * m, support[4], found = 0, info = 0;
    for (int upper = kind == 1; upper <= (kind != 2); ++upper) {
      std::copy_n(d, m, diag.data());
      std::copy_n(e, m, off.data());
      int il = upper ? m - 1 : 1, iu = il + 1;
      F77_CALL(dstevr)(&job, &range, &m, diag.data(), off.data(), &lo, &hi, &il, &iu,
                       &abstol, &found, values.data(), vectors.data(), &m, support,
                       work.data(), &lw, iwork.data(), &liw, &info FCONE FCONE);
      if (info || found != 2 || !R_FINITE(values[0]) || !R_FINITE(values[1]))
        return false;
      if (kind == 3 && upper && std::abs(values[1]) <= std::abs(theta)) continue;
      theta = values[upper];
      gap = values[1] - values[0];
      std::copy_n(vectors.data() + upper * m, m, z.data());
      estimate = std::abs(e[m - 1] * z[m - 1]);
    }
    return R_FINITE(estimate);
  }
};

// Solve L L' x = b for one right-hand side. Update each trailing panel
// using GEMV; only the small triangular diagonal blocks are sequential.
inline void substitute(int n, const double* L, int ld, double* x) {
  const int panel = 128, inc = 1;
  const char nt = 'N', trans = 'T';
  const double minus = -1, plus = 1;
  for (int j = 0; j < n; j += panel) {
    const int w = std::min(n - j, panel), h = n - j - w;
    const double* M = L + static_cast<size_t>(j) * ld + j;
    for (int k = 0; k < w; ++k) {
      const double* col = M + k * ld;
      const double alpha = x[j + k] / col[k];
      x[j + k] = alpha;
      for (int i = k + 1; i < w; ++i) x[j + i] -= alpha * col[i];
    }
    if (h)
      F77_CALL(dgemv)(&nt, &h, &w, &minus, M + w, &ld, x + j, &inc, &plus, x + j + w,
                      &inc FCONE);
  }
  for (int last = n; last > 0; last -= panel) {
    const int w = std::min(last, panel), j = last - w, h = n - last;
    const double* M = L + static_cast<size_t>(j) * ld + j;
    if (h)
      F77_CALL(dgemv)(&trans, &h, &w, &minus, M + w, &ld, x + last, &inc, &plus, x + j,
                      &inc FCONE);
    for (int k = w - 1; k >= 0; --k) {
      const double* col = M + k * ld;
      double sum = 0;
      for (int i = k + 1; i < w; ++i) sum += col[i] * x[j + i];
      x[j + k] = (x[j + k] - sum) / col[k];
    }
  }
}

inline bool normalize(int n, double* x, double norm) {
  if (!(norm > DBL_MIN) || !R_FINITE(norm)) return false;
  const double inv = 1 / norm;
  for (int i = 0; i < n; ++i) x[i] *= inv;
  return true;
}

struct Search {
  DenseSymmetricOperator op;
  int n, kind;
  double tol, norm_a;
  DenseSpread spread;
  EigencoreWorkspace workspace{};
  NativeBlockStageSeconds stage;
  std::vector<double> x, ax;
  int steps = 0, checks = 0, probe = 0, factors = 0, solves = 0;
  double theta = 0, residual = R_PosInf;
  double sign = 0, shift = 0, bump = 0, x2 = 0, frob2 = 0;
  double factor_seconds = 0, solve_seconds = 0;
  bool factored = false;

  Search(double* A, int n, int kind, double tol, double norm_a, DenseSpread spread)
      : op{{n, n, A}, nullptr, 12},
        n(n),
        kind(kind),
        tol(tol),
        norm_a(norm_a),
        spread(spread),
        x(n),
        ax(n) {}

  void apply(const double* v, double* y) {
    const auto t = native_timer_now();
    dense_symmetric_apply(&op, EIGENCORE_TRANSPOSE_NONE, 1, v, n, 1., 0., y, n,
                          &workspace);
    stage.apply += native_timer_elapsed(t);
  }

  bool accurate(const double* v) {
    ++checks;
    apply(v, ax.data());
    theta = krylov::dot(n, v, ax.data());
    for (int i = 0; i < n; ++i) ax[i] -= theta * v[i];
    residual = trl_norm2(ax.data(), n);
    return R_FINITE(theta) && R_FINITE(residual) &&
           residual <=
               tol * std::max(1.4 * std::abs(theta), .8 * (std::abs(theta) + norm_a));
  }

  bool confirm() {
    if (separated_dense_edge(spread, kind, theta, residual, x.data(), n)) return true;
    int status = 0;
    const auto t = native_timer_now();
    const int clean = block_lanczos_window_complement_clean(
        &op, dense_symmetric_apply, n, kind, nullptr, 0, x.data(), 1, theta, norm_a,
        tol, 8, 0, &workspace, &probe, nullptr, &status);
    stage.apply += native_timer_elapsed(t);
    return clean && !status;
  }

  // H = sign*A - shift*I + bump*x*x'. Choose the threshold just
  // inside the current Ritz value. On x-perp the update vanishes, so
  // a successful Cholesky bounds the second eigenvalue even though
  // the final eigenvector will differ from x. R checks the rounding
  // bound against the FINAL measured residual before using the proof.
  bool refine(double gap) {
    sign = kind == 1 ? -1 : kind == 2 ? 1 : theta >= 0 ? -1 : 1;
    const double scale = std::max(std::abs(theta), gap);
    shift = sign * theta + std::max(2e-7, 20 * tol) * scale;
    bump = .1 * scale;
    x2 = krylov::dot(n, x.data(), x.data());
    if (!(bump > 0) || !R_FINITE(shift) || (kind == 3 && shift >= 0)) return false;
    const int ld = deflated_cholesky::stride(n);
    const auto t = native_timer_now();
    std::unique_ptr<double[]> H(new (std::nothrow) double[static_cast<size_t>(ld) * n]);
    if (!H) return false;
    auto factor = [&](double direction, bool deflate) {
      double out[3] = {};
      ++factors;
      deflated_cholesky::factor(n, op.dense.values, deflate ? 1 : 0, x.data(),
                                direction, shift, deflate ? bump : 0, H.get(), ld, out);
      frob2 = std::max(frob2, out[1]);
      return out[0] == 0 && out[2] > 0;
    };
    // For magnitude the opposite tail must be empty. Check that one
    // first, so we can reuse the same workspace for both triangles.
    factored = (kind != 3 || factor(-sign, false)) && factor(sign, true);
    factor_seconds = native_timer_elapsed(t);
    if (!factored) return false;
    // z = H^-1 x is parallel to (sign*A - shift*I)^-1 x.
    // For subsequent right-hand sides, use Sherman-Morrison scaled
    // by 1 - bump*x'z to avoid division by a small denominator.
    auto solve = [&](double* y) {
      const auto start = native_timer_now();
      substitute(n, H.get(), ld, y);
      solve_seconds += native_timer_elapsed(start);
      ++solves;
    };
    std::vector<double> z = x;
    solve(z.data());
    const double weight = 1 - bump * krylov::dot(n, x.data(), z.data());
    std::vector<double> y = z;
    if (!normalize(n, y.data(), trl_norm2(y.data(), n))) return false;
    for (int i = 2; i <= 8; ++i) {
      eigencore_check_interrupt();
      solve(y.data());
      const double c = bump * krylov::dot(n, x.data(), y.data());
      for (int j = 0; j < n; ++j) y[j] = weight * y[j] + c * z[j];
      if (!normalize(n, y.data(), trl_norm2(y.data(), n))) return false;
      if (accurate(y.data()) && sign * theta + 2 * residual < shift) {
        x.swap(y);
        return true;
      }
    }
    return false;
  }

  bool run(const double* start, int limit, bool use_factor) {
    std::unique_ptr<double[]> V(new double[static_cast<size_t>(n) * (limit + 1)]);
    std::copy_n(start, n, V.get());
    if (!normalize(n, V.get(), trl_norm2(start, n))) return false;
    Projection proj(limit);
    std::vector<double> d(limit), e(limit);
    for (int m = 1; m <= limit; ++m) {
      steps = m;
      double* v = V.get() + static_cast<size_t>(m - 1) * n;
      double* next = v + n;
      apply(v, next);
      const auto t = native_timer_now();
      const double a = krylov::dot(n, v, next);
      d[m - 1] = a;
      for (int i = 0; i < n; ++i) next[i] -= a * v[i];
      if (m > 1)
        for (int i = 0; i < n; ++i) next[i] -= e[m - 2] * v[i - n];
      const double beta = trl_norm2(next, n);
      e[m - 1] = beta;
      const bool stop = beta <= 32 * DBL_EPSILON * norm_a;
      if (!R_FINITE(a) || !R_FINITE(beta) || (!stop && !normalize(n, next, beta)))
        return false;
      stage.recurrence += native_timer_elapsed(t);
      if (m < 2 && stop) return false;
      if (!stop && m < limit && (m < 6 || (m - 6) % 4 != 0)) continue;
      eigencore_check_interrupt();
      const auto projected = native_timer_now();
      if (!proj.update(kind, m, d.data(), e.data())) return false;
      stage.projected_eigensolve += native_timer_elapsed(projected);
      stage.projected_solve = stage.projected_eigensolve;
      const bool ready =
          use_factor && !factors && m >= 10 && proj.estimate < .1 * proj.gap;
      if (!stop && !ready && m < limit &&
          proj.estimate > tol * std::max(1.4 * std::abs(proj.theta),
                                         .8 * (std::abs(proj.theta) + norm_a)))
        continue;
      const auto combination = native_timer_now();
      std::fill(x.begin(), x.end(), 0.);
      krylov::combine(n, m, 1, V.get(), proj.z.data(), x.data());
      if (!normalize(n, x.data(), trl_norm2(x.data(), n))) return false;
      stage.ritz_vector_form += native_timer_elapsed(combination);
      if (accurate(x.data())) return confirm();
      if (stop) return false;
      if (ready && residual < .1 * proj.gap &&
          !separated_dense_edge(spread, kind, theta, residual, x.data(), n) &&
          refine(proj.gap))
        return true;
    }
    return false;
  }
};
}  // namespace lanczos_edge

#endif

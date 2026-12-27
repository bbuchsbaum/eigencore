#ifndef EIGENCORE_LANCZOS_EDGE_H
#define EIGENCORE_LANCZOS_EDGE_H

#include "lanczos_panels.h"
#include "rounded_cholesky.h"

// Included after the dense operator and the thick-restart result packer.
// Only the automatic, exactly symmetric, one-pair route uses this trial.
// Loss of Lanczos orthogonality can give misleading projected gaps and
// residuals. Both serve as scheduling hints only. Reapply A, then require
// the ordinary certificate and target completeness checks in R.
namespace lanczos_edge {

struct Projection {
  std::vector<double> z, diag, off, values, vectors, work;
  std::vector<int> iwork;
  double theta = 0, gap = 0, estimate = 0, opposite = 0;
  bool upper_end = false;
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
      if (kind == 3 && upper) {
        // Cost estimate only. The factorization tests both ends of A.
        if (std::abs(values[1]) <= std::abs(theta)) {
          opposite = std::abs(values[1]) + .5 * std::abs(e[m - 1] * vectors[2 * m - 1]);
          continue;
        }
        opposite = std::abs(theta) + .5 * estimate;
      }
      upper_end = upper;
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
template<class T, class Product>
inline void substitute(int n, const T* L, int ld, T* x, Product gemv) {
  // Short diagonal solves leave more work to GEMV on Apple silicon.
#if defined(__APPLE__) && defined(__aarch64__)
  constexpr int panel = 32;
#else
  constexpr int panel = 128;
#endif
  const int inc = 1;
  const char nt = 'N', trans = 'T';
  const T minus = -1, plus = 1;
  for (int j = 0; j < n; j += panel) {
    const int w = std::min(n - j, panel), h = n - j - w;
    const T* M = L + static_cast<size_t>(j) * ld + j;
    for (int k = 0; k < w; ++k) {
      const T* col = M + k * ld;
      const T alpha = x[j + k] / col[k];
      x[j + k] = alpha;
      for (int i = k + 1; i < w; ++i) x[j + i] -= alpha * col[i];
    }
    if (h)
      gemv(&nt, &h, &w, &minus, M + w, &ld, x + j, &inc, &plus, x + j + w, &inc FCONE);
  }
  for (int last = n; last > 0; last -= panel) {
    const int w = std::min(last, panel), j = last - w, h = n - last;
    const T* M = L + static_cast<size_t>(j) * ld + j;
    if (h)
      gemv(&trans, &h, &w, &minus, M + w, &ld, x + last, &inc, &plus, x + j, &inc FCONE);
    for (int k = w - 1; k >= 0; --k) {
      const T* col = M + k * ld;
      T sum = 0;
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

// Each measured residual encloses an eigenvalue. Disjoint intervals
// strictly outside the requested tail contribute separately to the
// centered norm, in addition to the two hypothetical extreme roots.
struct Interior {
  static constexpr int limit = 8;
  int count = 0;
  double values[limit], residuals[limit];

  double distance(DenseSpread spread, int kind, double edge, double err, double rounding) const {
    double radius[limit], norm = 0.;
    for (int i = 0; i < count; ++i) {
      const double value = values[i];
      radius[i] = 2. * residuals[i] + rounding;
      const double gap = kind == 1 ? edge - value :
                         kind == 2 ? value - edge : std::abs(edge) - std::abs(value);
      if (!(gap > err + radius[i])) return 0.;
      for (int j = 0; j < i; ++j)
        if (!(std::abs(value - values[j]) > radius[i] + radius[j])) return 0.;
      const double lower = std::abs(value - spread.center) - radius[i];
      if (!(lower > 0.)) return 0.;
      norm = std::hypot(norm, lower);
    }
    return norm;
  }

  // Schedule true products using Ritz estimates only. An overlapping
  // or out-of-range interval does not count towards the projected sum.
  double offer(double value, double err, DenseSpread spread, int kind, const Projection& proj) {
    if (count == limit) return 0.;
    values[count] = value;
    residuals[count++] = err;
    const double delta = distance(spread, kind, proj.theta, 2. * proj.estimate, 0.);
    if (!(delta > 0.)) --count;
    return delta;
  }
};

// Select candidate directions on the small tridiagonal problem. Inspect
// both ends even on a one-sided request. For example a negative interior
// root can help prove that a positive root really is the largest.
struct InteriorTrial {
  static constexpr int cap = 26;
  double vectors[cap * cap];
  int pick[Interior::limit], count = 0;
  bool extend = false;

  void select(DenseSpread spread, int kind, const Projection& proj, int m,
              const double* d, const double* e) {
    if (m > cap || !(spread.norm > 0.) ||
        std::abs(proj.theta - spread.center) < .1 * spread.norm) return;
    double a[cap], b[cap], w[cap], work[20 * cap];
    std::copy_n(d, m, a);
    std::copy_n(e, m, b);
    const char job = 'V', range = 'A';
    int il = 1, iu = m, support[2 * cap], iwork[10 * cap], found = 0, info = 0;
    int lw = 20 * cap, liw = 10 * cap;
    double lo = 0, hi = 0, abstol = 0;
    F77_CALL(dstevr)(&job, &range, &m, a, b, &lo, &hi, &il, &iu, &abstol,
                     &found, w, vectors, &m, support, work, &lw, iwork, &liw, &info FCONE FCONE);
    if (info || found != m) return;
    // The two DSTEVR ranges can round the same root differently.
    // Exclude the selected endpoint by position before comparing gaps.
    // Visit the remaining values farthest from the center first.
    Interior trial, optimistic;
    int left = proj.upper_end ? 0 : 1, right = proj.upper_end ? m - 2 : m - 1;
    while (left <= right && trial.count < Interior::limit) {
      const int i = std::abs(w[left] - spread.center) > std::abs(w[right] - spread.center)
                        ? left++ : right--;
      if (!R_FINITE(w[i])) return;
      optimistic.offer(w[i], 0., spread, kind, proj);
      pick[trial.count] = i;
      const double err = std::abs(e[m - 1] * vectors[i * m + m - 1]);
      const double delta = trial.offer(w[i], err, spread, kind, proj);
      if (delta > 0 && separated_dense_edge(spread, kind, proj.theta, proj.estimate, delta)) {
        count = trial.count;
        return;
      }
    }
    // If smaller residuals at the same centers could suffice, allow
    // one more projection before trying a factorization.
    const double best = optimistic.distance(spread, kind, proj.theta, 2. * proj.estimate, 0.);
    extend = best > 0 && separated_dense_edge(spread, kind, proj.theta, proj.estimate, best);
  }
};

struct Search {
  DenseSymmetricOperator op;
  int n, kind;
  double tol, norm_a, probe_tol;
  DenseSpread spread;
  EigencoreWorkspace workspace{};
  NativeBlockStageSeconds stage;
  std::vector<double> x, ax;
  static constexpr int correction_limit = 384;
  int steps = 0, checks = 0, probe = 0, factors = 0, solves = 0;
  int cg_steps = 0, screen_steps = 0;
  bool screen = false;
  int single_steps = 0, pair_steps = 0, corrections = 0, active = 0;
  double theta = 0, residual = R_PosInf;
  double sign = 0, shift = 0, bump = 0, x2 = 0, frob2 = 0;
  double factor_seconds = 0, solve_seconds = 0;
  Interior interior;
  bool factored = false;
  int guarded_attempts = 0, guarded_factors = 0;
  double diagonal_guard = 0, rounded_bound = 0;
  int rounded_width = 0;

  Search(double* A, int n, int kind, double tol, double norm_a, DenseSpread spread)
      : op{{n, n, A}, nullptr, 12, krylov::linux_arm_serial()},
        n(n),
        kind(kind),
        tol(tol),
        norm_a(norm_a),
        probe_tol(tol),
        spread(spread),
        x(n),
        ax(n) {}

  void apply(const double* v, double* y) {
    const auto t = native_timer_now();
    dense_symmetric_apply(&op, EIGENCORE_TRANSPOSE_NONE, 1, v, n, 1., 0., y, n,
                          &workspace);
    stage.apply += native_timer_elapsed(t);
  }

  double residual_scale(double value) const {
    return std::max(1.4 * std::abs(value), .8 * (std::abs(value) + norm_a));
  }

  bool accurate(const double* v) {
    ++checks;
    apply(v, ax.data());
    theta = krylov::dot(n, v, ax.data());
    for (int i = 0; i < n; ++i) ax[i] -= theta * v[i];
    residual = trl_norm2(ax.data(), n);
    return R_FINITE(theta) && R_FINITE(residual) &&
           residual <= tol * residual_scale(theta);
  }

  bool interior_separation(double value, double width) const {
    if (!interior.count) return false;
    const double rounding = 64. * n * DBL_EPSILON * norm_a;
    const double delta = interior.distance(spread, kind, value, width, rounding);
    return delta > 0 && separated_dense_edge(spread, kind, value, width, delta);
  }

  bool isolated_pair(double value, double err) const {
    return interior_separation(value, 2. * (2. * err + 64. * n * DBL_EPSILON * norm_a));
  }

  // x and ax are spare until the leading vector is formed. Rebuild
  // the Rayleigh quotient and residual on A, even for a rounded search.
  void measure_interior(const InteriorTrial& trial, int m, const double* V) {
    for (int k = 0; k < trial.count; ++k) {
      const auto begin = native_timer_now();
      std::fill(x.begin(), x.end(), 0.);
      krylov::combine(n, m, 1, V, trial.vectors + m * trial.pick[k], x.data());
      if (!normalize(n, x.data(), trl_norm2(x.data(), n)) ||
          !(trl_norm2(x.data(), n) > .5)) return;
      stage.ritz_vector_form += native_timer_elapsed(begin);
      ++checks;
      apply(x.data(), ax.data());
      const double value = krylov::dot(n, x.data(), ax.data());
      for (int i = 0; i < n; ++i) ax[i] -= value * x[i];
      interior.values[k] = value;
      interior.residuals[k] = trl_norm2(ax.data(), n);
      ++interior.count;
    }
  }

  void project(std::vector<double>& y) const {
    const double a = krylov::dot(n, x.data(), y.data());
    for (int i = 0; i < n; ++i) y[i] -= a * x[i];
  }

  bool polish(Panels&, Projection&, int, const double*, double*, double*);
  bool screen_ends(Panels&);

  bool confirm(Panels& panels) {
    if (screen && panels.data) {
      const auto begin = native_timer_now();
      const bool ok = screen_ends(panels);
      stage.apply += native_timer_elapsed(begin);
      probe += screen_steps;
      if (!ok) return false;
    }
    int status = 0;
    const auto t = native_timer_now();
    const int clean = block_lanczos_window_complement_clean(
        &op, dense_symmetric_apply, n, kind, nullptr, 0, x.data(), 1, theta, norm_a,
        probe_tol, 8, 0, &workspace, &probe, nullptr, &status);
    stage.apply += native_timer_elapsed(t);
    return clean && !status;
  }

  // Precondition the measured double residual and project the step onto
  // x-perp. Use Anderson acceleration on these corrections. If Delta F
  // holds successive differences of corrections and Delta Z those of
  // proposed iterates, keep Q = Delta F R^-1 and U = Delta Z R^-1. The
  // least-squares update is then z - U Q' f. No normal equations are formed.
  template<class Solve>
  bool correct(Solve solve) {
    constexpr int limit = 8;
    std::vector<double> v = x, f(n), last(n), previous(n);
    std::vector<double> Q(n * (limit - 1)), U(n * (limit - 1));
    for (int i = 0; i < limit; ++i) {
      eigencore_check_interrupt();
      f = ax;
      solve(f.data());
      const double along = krylov::dot(n, x.data(), f.data()) / x2;
      for (int j = 0; j < n; ++j) {
        f[j] = sign * (f[j] - along * x[j]);
        v[j] -= f[j];
      }
      if (i) {
        double* q = Q.data() + (i - 1) * n;
        double* u = U.data() + (i - 1) * n;
        for (int j = 0; j < n; ++j) {
          q[j] = f[j] - last[j];
          u[j] = v[j] - previous[j];
        }
        const double initial = trl_norm2(q, n);
        for (int pass = 0; pass < 2; ++pass) {
          for (int k = 0; k < i - 1; ++k) {
            const double* a = Q.data() + k * n;
            const double* b = U.data() + k * n;
            const double weight = krylov::dot(n, q, a);
            for (int j = 0; j < n; ++j) {
              q[j] -= weight * a[j];
              u[j] -= weight * b[j];
            }
          }
        }
        const double norm = trl_norm2(q, n);
        if (!(norm > 1e-12 * initial && R_FINITE(norm))) return false;
        const double inv = 1. / norm;
        for (int j = 0; j < n; ++j) {
          q[j] *= inv;
          u[j] *= inv;
        }
      }
      previous = v;
      for (int k = 0; k < i; ++k) {
        const double weight = krylov::dot(n, f.data(), Q.data() + k * n);
        const double* u = U.data() + k * n;
        for (int j = 0; j < n; ++j) v[j] -= weight * u[j];
      }
      last.swap(f);
      if (!normalize(n, v.data(), trl_norm2(v.data(), n))) return false;
      const double before = residual;
      if (accurate(v.data()) && sign * theta + 2 * residual < shift) {
        x.swap(v);
        return true;
      }
      if (!(residual < 4 * before)) return false;
    }
    return false;
  }

  // H = sign*A - shift*I + bump*x*x'. Choose the threshold just
  // inside the current Ritz value. On x-perp the update vanishes, so
  // a successful Cholesky bounds the second eigenvalue even though
  // the final eigenvector will differ from x. R checks the rounding
  // bound against the FINAL measured residual before using the proof.
  bool refine(double gap, double opposite) {
    sign = kind == 1 ? -1 : kind == 2 ? 1 : theta >= 0 ? -1 : 1;
    const double scale = std::max(std::abs(theta), gap);
    shift = sign * theta + std::max(2e-7, 20 * tol) * scale;
    bump = .1 * scale;
    x2 = krylov::dot(n, x.data(), x.data());
    if (!(bump > 0) || !R_FINITE(shift) || (kind == 3 && shift >= 0)) return false;
    const int ld = deflated_cholesky::stride(n);
    std::unique_ptr<double[]> H;
    std::unique_ptr<float[]> single, scratch;
    std::vector<double> rows;
    double allowance = 0.;
    const auto* lib = rounded_cholesky::available(n, norm_a, tol);
    const int width = lib ? rounded_cholesky::choose_width(
        *lib, n, scale, spread.norm, gap, allowance) : 0;
    bool use_guard = width != 0;
    if (use_guard) {
      const int count = lib->scratch_width() * ld;
      scratch.reset(new (std::nothrow) float[count]);
      if (scratch) {
        rows.resize(n);
        workspace.allocation_count += 2;
        workspace.bytes_allocated += count * sizeof(float) + n * sizeof(double);
      } else {
        use_guard = false;
      }
    }
    // Keep at most one full triangle. Only the original matrix is shared
    // across the two ends and across any retries.
    const size_t entries = static_cast<size_t>(ld) * n;
    auto factor = [&](double direction, bool deflate, bool guarded) {
      if (guarded && !single) {
        H.reset();
        single.reset(new (std::nothrow) float[entries]);
        if (!single) return false;
      } else if (!guarded && !H) {
        single.reset();
        H.reset(new (std::nothrow) double[entries]);
        if (!H) return false;
      }
      const auto begin = native_timer_now();
      ++factors;
      if (guarded) ++guarded_attempts;
      double guard = 0., out[3] = {};
      bool ok;
      if (guarded) {
        rounded_width = width;
        guard = allowance;
        rounded_cholesky::form(n, op.dense.values, deflate ? x.data() : nullptr,
                               direction, shift, bump, guard, single.get(), ld);
        double bound = 0.;
        ok = rounded_cholesky::factor(*lib, n, width, single.get(), ld, scratch.get()) &&
            rounded_cholesky::inspect(n, width, single.get(), ld, rows.data(), out[1], bound) &&
            bound <= guard;
        if (ok) rounded_bound = std::max(rounded_bound, bound);
      } else {
        deflated_cholesky::factor(n, op.dense.values, deflate ? 1 : 0, x.data(),
                                  direction, shift, deflate ? bump : 0, H.get(), ld, out);
        ok = out[0] == 0 && out[2] > 0;
      }
      factor_seconds += native_timer_elapsed(begin);
      if (!ok) return false;
      if (guarded) {
        ++guarded_factors;
        diagonal_guard = std::max(diagonal_guard, guard);
      }
      frob2 = std::max(frob2, out[1]);
      return true;
    };
    // A nearby opposite Ritz value can rule out a useful single-precision
    // attempt. Always check that end, falling back to double independently.
    const bool try_other = use_guard && std::abs(theta) - opposite >= allowance;
    if (kind == 3 && !(try_other && factor(-sign, false, true)) &&
        !factor(-sign, false, false)) return false;
    auto solve = [&](double* y) {
      const auto start = native_timer_now();
      if (single) {
        float* tmp = scratch.get();
        for (int j = 0; j < n; ++j) tmp[j] = static_cast<float>(y[j]);
        if (const auto gemv = krylov::single_product())
          substitute(n, single.get(), ld, tmp, gemv);
        else
          guarded_cholesky::substitute(n, single.get(), ld, tmp);
        for (int j = 0; j < n; ++j) y[j] = tmp[j];
      } else {
        substitute(n, H.get(), ld, y, &F77_CALL(dgemv));
      }
      solve_seconds += native_timer_elapsed(start);
      ++solves;
    };
    if (use_guard && factor(sign, true, true)) {
      if (correct(solve)) {
        factored = true;
        return true;
      }
      // A small gap can slow the correction. Keep the same shift and
      // deflator for the ordinary double solve. Restore the original pair.
      --guarded_factors;
      accurate(x.data());
    }
    factored = factor(sign, true, false);
    if (!factored) return false;
    // z = H^-1 x is parallel to (sign*A - shift*I)^-1 x.
    // For subsequent right-hand sides, use Sherman-Morrison scaled
    // by 1 - bump*x'z to avoid division by a small denominator.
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

  // If two nearby extremes could account for almost all the norm, try
  // one small subspace iteration before abandoning a failed scalar run.
  // The size test is a cost heuristic. Acceptance needs two fresh double
  // residuals and a disjoint interior interval on the original matrix.
  bool finish_pair(const double* start, int limit) {
    if (!checks || factors || cg_steps || steps + 3 > limit ||
        !(residual < .001 * std::abs(theta)) ||
        !(std::abs(std::sqrt(2.) * std::abs(theta) - spread.norm) < .02 * spread.norm))
      return false;
    // Reuse A*x from the last residual. For rank two, its span with
    // A*start is already the full range if the two are independent.
    std::vector<double> u(n), v(n), w(n);
    for (int i = 0; i < n; ++i) u[i] = theta * x[i] + ax[i];
    std::copy_n(start, n, w.data());
    if (!normalize(n, w.data(), trl_norm2(w.data(), n))) return false;
    apply(w.data(), v.data());
    ++pair_steps;
    ++steps;
    ++corrections;
    active = 2;
    Projection proj(2);
    for (int k = 0; k < 5 && steps + 2 <= limit; ++k) {
      eigencore_check_interrupt();
      const auto basis = native_timer_now();
      if (!normalize(n, u.data(), trl_norm2(u.data(), n))) return false;
      double tmp;
      trl_orthogonalise(nullptr, 0, u.data(), 1, v.data(), &tmp, n);
      if (!normalize(n, v.data(), trl_norm2(v.data(), n))) return false;
      stage.recurrence += native_timer_elapsed(basis);
      apply(u.data(), w.data());
      apply(v.data(), ax.data());
      pair_steps += 2;
      steps += 2;
      const auto projected = native_timer_now();
      const double d[2] = {krylov::dot(n, u.data(), w.data()),
                           krylov::dot(n, v.data(), ax.data())};
      const double e[2] = {krylov::dot(n, v.data(), w.data()), 0.};
      if (!R_FINITE(d[0]) || !R_FINITE(d[1]) || !R_FINITE(e[0]) ||
          !proj.update(kind, 2, d, e)) return false;
      stage.projected_eigensolve += native_timer_elapsed(projected);
      stage.projected_solve = stage.projected_eigensolve;
      const auto form = native_timer_now();
      const double c = proj.z[0], s = proj.z[1];
      // Use the two images to estimate the residual. Unless the small
      // remaining spectrum is dying out quickly, use ordinary Lanczos.
      for (int i = 0; i < n; ++i)
        x[i] = c * (w[i] - proj.theta * u[i]) + s * (ax[i] - proj.theta * v[i]);
      const double err = trl_norm2(x.data(), n);
      if (!(err <= tol * std::abs(proj.theta))) {
        if (!(err < .01 * std::abs(proj.theta))) return false;
        u.swap(w);
        v.swap(ax);
        stage.ritz_vector_form += native_timer_elapsed(form);
        continue;
      }
      for (int i = 0; i < n; ++i) {
        x[i] = c * u[i] + s * v[i];
        v[i] = c * v[i] - s * u[i];
      }
      if (!normalize(n, v.data(), trl_norm2(v.data(), n)) ||
          !normalize(n, x.data(), trl_norm2(x.data(), n))) return false;
      stage.ritz_vector_form += native_timer_elapsed(form);
      // Discard any overlapping intervals from the failed run.
      accurate(v.data());
      if (!R_FINITE(theta) || !R_FINITE(residual)) return false;
      interior.values[0] = theta;
      interior.residuals[0] = residual;
      interior.count = 1;
      return accurate(x.data()) && isolated_pair(theta, residual);
    }
    return false;
  }

  bool run(const double* start, int limit, bool use_factor) {
    // If the start barely sees a leading root, a mixture dominated by
    // its neighbor can have residual of order gap times the small
    // component. Require fourteen more bits before relying on a probe.
    // A count or a separation proof can use the original tolerance.
    if (!use_factor)
      probe_tol = std::min(tol, std::max(16. * DBL_EPSILON, tol / 16384.));
    const bool tighten = probe_tol < tol;
    std::unique_ptr<double[]> V(new double[static_cast<size_t>(n) * (limit + 1)]);
    std::copy_n(start, n, V.get());
    if (!normalize(n, V.get(), trl_norm2(start, n))) return false;
    Projection proj(limit);
    std::vector<double> d(limit), e(limit);
    Panels panels;
    // At small orders even a diffuse spectrum cannot repay the copy
    // if the trial is allowed only a few more products.
    const bool can_pack = tol >= 1e-10 && tol <= 1e-6 && (n >= 768 || limit >= 14);
    const bool unfactored_magnitude = !use_factor && kind == 3;
    // A large column compared with the RMS column, but still small
    // compared with the whole matrix, often means a distributed leading
    // direction. This can justify preparing the packed recurrence early.
    // Exclude large scalar shifts and localized columns. This predicts
    // cost only. Keep the very same start and certify on the original A.
    const double root_n = std::sqrt(static_cast<double>(n));
    const bool concentrated = limit >= 14 && n >= 1024 &&
        norm_a * root_n > 2. * spread.norm && norm_a < .2 * spread.norm &&
        std::abs(spread.center) * root_n < .5 * spread.norm;
    const bool extended = !use_factor && n >= 2048 && n <= 4096 && limit >= 256;
    // The short packed search normally stops at 24 MiB. On Linux
    // with serial OpenBLAS, wait for three double products before
    // deciding whether a concentrated spectrum warrants extra space.
    const bool deferred = extended && concentrated && kind != 3 &&
        op.use_symv && Panels::needs_extension(n);
    // For a diffuse magnitude problem the first packed correction may
    // discard the other end entirely. Screen both ends independently.
    screen = extended && kind == 3 && norm_a * root_n <= 2. * spread.norm &&
        std::abs(spread.center) * root_n < .5 * spread.norm;
    bool isolated = false, collecting = false;
    for (int m = 1; steps < limit; ++m) {
      active = m;
      ++steps;
      double* v = V.get() + static_cast<size_t>(m - 1) * n;
      double* next = v + n;
      // Outside the screened route, only pack a magnitude problem
      // when the second direction captures much of the squared norm.
      const bool pack_now = unfactored_magnitude ?
          (steps == 3 && (screen || (concentrated &&
           std::hypot(d[1] - spread.center, e[1]) > .35 * spread.norm))) :
          (concentrated ? steps == (deferred ? 4 : 1) : steps == 3);
      if (can_pack && pack_now && (steps != 3 ||
          !separated_dense_edge(spread, kind, d[1], e[1], v - n, n))) {
        // On smaller matrices packing only pays for longer searches.
        bool prefer_packed = steps == 3 &&
            std::abs(d[1] - spread.center) + e[1] < .15 * spread.norm;
        if (deferred) {
          // Compare a Ritz value with the centered norm. This only
          // predicts cost. Acceptance still needs a fresh residual on A.
          const auto t = native_timer_now();
          prefer_packed = m == 4 && proj.update(kind, 3, d.data(), e.data()) &&
              separated_dense_edge(spread, kind, proj.theta, 0.);
          stage.projected_eigensolve += native_timer_elapsed(t);
          stage.projected_solve = stage.projected_eigensolve;
        }
        const auto pack = native_timer_now();
        if (panels.prepare(n, op.dense.values, norm_a, prefer_packed, workspace, extended))
          op.calls_until_pack = 0;
        stage.apply += native_timer_elapsed(pack);
      }
      if (panels.data) {
        const auto multiply = native_timer_now();
        panels.apply(n, v, next);
        stage.apply += native_timer_elapsed(multiply);
        ++single_steps;
      } else {
        apply(v, next);
      }
      const auto t = native_timer_now();
      const double a = krylov::dot(n, v, next);
      d[m - 1] = a;
      for (int i = 0; i < n; ++i) next[i] -= a * v[i];
      if (m > 1)
        for (int i = 0; i < n; ++i) next[i] -= e[m - 2] * v[i - n];
      // Suppress copies of converged directions while resolving the
      // smaller roots. All selected intervals still get fresh products.
      if (collecting && !corrections && !interior.count && m <= InteriorTrial::cap) {
        double coef[InteriorTrial::cap];
        krylov::subtract_projection(n, m, V.get(), next, coef, nullptr, 0);
      }
      const double beta = trl_norm2(next, n);
      e[m - 1] = beta;
      const bool stop = beta <= 32 * DBL_EPSILON * norm_a;
      if (!R_FINITE(a) || !R_FINITE(beta) || (!stop && !normalize(n, next, beta)))
        return false;
      stage.recurrence += native_timer_elapsed(t);
      if (m < 2 && stop) return false;
      // A well-separated pair often needs just one or two more products,
      // especially after a restart from the true residual. Check the small
      // projection more often, then resume the usual stride if it stalls.
      const bool early = isolated && m >= 2 && m < 14;
      const bool scheduled = m >= 6 && (m - 6) % 4 == 0;
      if (!stop && steps < limit && !early && !scheduled) continue;
      eigencore_check_interrupt();
      const auto projected = native_timer_now();
      if (!proj.update(kind, m, d.data(), e.data())) return false;
      stage.projected_eigensolve += native_timer_elapsed(projected);
      stage.projected_solve = stage.projected_eigensolve;
      if (steps == 6)
        isolated = separated_dense_edge(spread, kind, proj.theta, proj.estimate);
      // If the extreme explains about 30 to 49 percent of the centered
      // squared norm, several smaller roots can complete the count.
      // Bound the extra work even when the spectrum is too flat.
      if (!isolated && m >= 6 && m <= InteriorTrial::cap && !corrections &&
          !interior.count && spread.norm > 0.) {
        const double distance = std::abs(proj.theta - spread.center);
        collecting = distance > .55 * spread.norm && distance < .70 * spread.norm;
      }
      if (!isolated && !interior.count && !corrections && !factors &&
          (m >= 10 || stop) && m <= InteriorTrial::cap && (m <= 14 || collecting) &&
          !separated_dense_edge(spread, kind, proj.theta, proj.estimate)) {
        const auto begin = native_timer_now();
        InteriorTrial trial;
        trial.select(spread, kind, proj, m, d.data(), e.data());
        stage.projected_eigensolve += native_timer_elapsed(begin);
        stage.projected_solve = stage.projected_eigensolve;
        if (!stop && !trial.count && steps + 4 <= limit &&
            ((trial.extend && m == 10) || (collecting && m < InteriorTrial::cap))) continue;
        measure_interior(trial, m, V.get());
        isolated = isolated_pair(proj.theta, proj.estimate);
      }
      // Until the second Ritz value settles, the projected gap can look
      // too large. Cap the residual for starting a costly factorization.
      // The final checks still use the residual on the original matrix.
      const double trial_threshold = std::min(.12 * proj.gap,
          .002 * std::max(proj.gap, std::abs(proj.theta)));
      const bool ready = use_factor && !factors && !corrections && !early && m >= 10 &&
                         proj.estimate < trial_threshold;
      const double goal = (isolated ? tol : probe_tol) * residual_scale(proj.theta);
      // For an isolated root, get close to single precision before
      // paying for a true double product and restarting the recurrence.
      // Recompute the residual before roundoff in the first correction
      // masks further progress. Both restarts share the same step limit.
      const bool tighten_packed = tighten && !isolated;
      const double anchor_tol = corrections ? 5e-11 : early ? 1e-7 : tighten_packed ? 1e-6 : 5e-6;
      const bool anchor = panels.data && (!corrections || (tighten_packed && corrections == 1)) &&
          proj.estimate <= anchor_tol * std::max(norm_a, std::abs(proj.theta));
      if (!stop && !ready && !anchor && steps < limit && proj.estimate > goal) continue;
      const auto combination = native_timer_now();
      std::fill(x.begin(), x.end(), 0.);
      krylov::combine(n, m, 1, V.get(), proj.z.data(), x.data());
      if (!normalize(n, x.data(), trl_norm2(x.data(), n))) return false;
      stage.ritz_vector_form += native_timer_elapsed(combination);
      if (accurate(x.data())) {
        if (separated_dense_edge(spread, kind, theta, residual, x.data(), n) ||
            isolated_pair(theta, residual)) return true;
        if (residual <= probe_tol * residual_scale(theta)) return confirm(panels);
        isolated = false;
      }
      if (stop) return false;
      if (ready && residual < trial_threshold &&
          !separated_dense_edge(spread, kind, theta, residual, x.data(), n) &&
          !isolated_pair(theta, residual)) {
        if (refine(proj.gap, proj.opposite)) return true;
        if (panels.data) return false;
      }
      if (panels.data && (anchor || proj.estimate <= goal)) {
        // Restart from the true Rayleigh quotient and residual on A.
        // Single precision now affects the small correction, not the
        // leading direction. Return to ordinary Lanczos on stagnation
        // or an unresolved edge. Leave room for a full correction step.
        if (corrections >= (tighten ? 2 : 1) || steps + 1 >= limit) return false;
        const double min_gap = 1e-4 * std::max(norm_a, std::abs(theta));
        // A ghost Ritz value can collapse the projected gap. In that case
        // require the norm bound to exclude the same full margin.
        const double margin = std::max(20. * residual, min_gap);
        if (!(residual < .05 * proj.gap && proj.gap > min_gap) &&
            !separated_dense_edge(spread, kind, theta, margin) &&
            !interior_separation(theta, margin)) return false;
        if (extended && tighten_packed && !corrections && m >= 10)
          return polish(panels, proj, m, V.get(), d.data(), e.data());
        ++corrections;
        std::copy_n(x.data(), n, V.get());
        std::copy_n(ax.data(), n, V.get() + n);
        if (!normalize(n, V.get() + n, residual)) return false;
        d[0] = theta;
        e[0] = residual;
        m = 1;
      }
    }
    return false;
  }
};
}  // namespace lanczos_edge

#include "lanczos_correction.h"
#endif

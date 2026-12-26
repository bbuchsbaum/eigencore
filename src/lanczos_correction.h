#ifndef EIGENCORE_LANCZOS_CORRECTION_H
#define EIGENCORE_LANCZOS_CORRECTION_H

#include "probe_rng.h"

// Included after Search in lanczos_edge.h. These steps guide the trial.
// Only products with the original A can supply its final Ritz pair.
namespace lanczos_edge {

inline bool Search::screen_ends(Panels& panels) {
  const double scale = std::max(norm_a, std::abs(theta));
  const double shift = std::abs(theta) - 1e-5 * scale;
  if (!(shift > 0.)) return false;
  ShiftProbe lower{shift}, upper{shift};
  const double cutoff = 1e-5 / std::sqrt(static_cast<double>(n));
  std::vector<double> v(n), prev(n), next(n);
  eigencore_probe::Rng rng{0x39DD105B60145B4AULL};
  for (double& t : v) t = rng.normal();
  project(v);
  if (!normalize(n, v.data(), trl_norm2(v.data(), n))) return false;
  double beta = 0.;
  for (int j = 0; j < correction_limit / 2; ++j) {
    if (j % 20 == 0) eigencore_check_interrupt();
    panels.apply(n, v.data(), next.data());
    ++screen_steps;
    const double a = krylov::dot(n, v.data(), next.data());
    for (int i = 0; i < n; ++i) next[i] -= a * v[i] + beta * prev[i];
    project(next);
    beta = trl_norm2(next.data(), n);
    if (!(beta > 32 * DBL_EPSILON * scale) || !R_FINITE(beta) ||
        !lower.advance(-a, beta) || !upper.advance(a, beta)) return false;
    if (lower.overlap <= cutoff && upper.overlap <= cutoff) return true;
    if (!normalize(n, next.data(), beta)) return false;
    prev.swap(v);
    v.swap(next);
  }
  return false;
}

// Approximate the inverse on directions near the selected end. Use
// positive rank-one additions to I. Even if the Lanczos vectors have
// lost orthogonality, this preconditioner is positive definite.
struct Neighbors {
  static constexpr int count = 8;
  double weight[count];
  std::vector<double> basis;

  explicit Neighbors(int n) : basis(n * count) {}

  bool prepare(int n, int m, const double* V, double* d, double* e,
               const double* x, double theta, double center, int direction,
               Projection& proj) {
    // The scalar recurrence is finished. Reuse its work arrays and
    // allow LAPACK to overwrite the tridiagonal.
    const char job = 'V', range = 'I';
    double lo = 0., hi = 0., abstol = 0.;
    int lw = 20 * m, liw = 10 * m, found = 0, info = 0, support[2 * count];
    int il = direction > 0 ? m - count : 2, iu = il + count - 1;
    proj.vectors.resize(m * count);
    F77_CALL(dstevr)(&job, &range, &m, d, e, &lo, &hi, &il, &iu, &abstol, &found,
                     proj.values.data(), proj.vectors.data(), &m, support,
                     proj.work.data(), &lw, proj.iwork.data(), &liw, &info FCONE FCONE);
    if (info || found != count) return false;
    krylov::combine(n, m, count, V, proj.vectors.data(), basis.data());
    for (int j = 0; j < count; ++j) {
      const double gap = direction * (theta - proj.values[j]);
      if (!(gap > 0.)) return false;
      weight[j] = std::max(0., std::abs(theta - center) / gap - 1.);
      double* q = basis.data() + j * n;
      const double along = krylov::dot(n, x, q);
      for (int i = 0; i < n; ++i) q[i] -= along * x[i];
      if (!normalize(n, q, trl_norm2(q, n))) return false;
    }
    return true;
  }

  void apply(int n, const double* r, double* z) const {
    std::copy_n(r, n, z);
    for (int j = 0; j < count; ++j) {
      const double* q = basis.data() + j * n;
      const double c = weight[j] * krylov::dot(n, q, r);
      for (int i = 0; i < n; ++i) z[i] += c * q[i];
    }
  }
};

// On x-perp solve s*(theta I - A)u = s*(Ax - theta*x), where s is +1
// for the upper end and -1 for the lower. Scale both sides before using
// the float panels. Negative curvature or stagnation rejects the trial.
inline bool Search::polish(Panels& panels, Projection& proj, int m,
                           const double* V, double* d, double* e) {
  const int s = proj.upper_end ? 1 : -1;
  const double scale = std::max(norm_a, std::abs(theta));
  const auto setup = native_timer_now();
  Neighbors neighbors(n);
  const bool ready = neighbors.prepare(n, m, V, d, e, x.data(), theta, spread.center, s, proj);
  stage.projected_eigensolve += native_timer_elapsed(setup);
  stage.projected_solve = stage.projected_eigensolve;
  if (!ready) return false;
  std::vector<double> r(n), p(n), z(n), w(n), u(n);
  // The recurrence now stores only five vectors, regardless of step
  // count. All three passes share a limit with the initial search.
  while (corrections < 3 && steps < correction_limit) {
    const double initial = residual;
    if (!(initial > 0.) || !R_FINITE(initial)) return false;
    const double goal = probe_tol * residual_scale(theta) / initial;
    const double stop = std::max(2e-5, .65 * goal);
    ++corrections;
    auto begin = native_timer_now();
    std::fill(u.begin(), u.end(), 0.);
    for (int i = 0; i < n; ++i) r[i] = s * ax[i] / initial;
    project(r);
    double previous = 0.;
    while (steps < correction_limit) {
      if (steps % 20 == 0) eigencore_check_interrupt();
      neighbors.apply(n, r.data(), z.data());
      project(z);
      const double rz = krylov::dot(n, r.data(), z.data());
      if (!(rz > 0.) || !R_FINITE(rz)) return false;
      const double beta = previous > 0. ? rz / previous : 0.;
      for (int i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
      project(p);
      stage.recurrence += native_timer_elapsed(begin);
      const auto multiply = native_timer_now();
      panels.apply(n, p.data(), w.data());
      ++steps;
      ++single_steps;
      ++cg_steps;
      stage.apply += native_timer_elapsed(multiply);
      begin = native_timer_now();
      for (int i = 0; i < n; ++i) w[i] = s * (theta * p[i] - w[i]) / scale;
      project(w);
      const double curvature = krylov::dot(n, p.data(), w.data());
      if (!(curvature > 0.) || !R_FINITE(curvature)) return false;
      const double alpha = rz / curvature;
      for (int i = 0; i < n; ++i) {
        u[i] += alpha * p[i];
        r[i] -= alpha * w[i];
      }
      const double err = trl_norm2(r.data(), n);
      if (!R_FINITE(err)) return false;
      if (err <= stop) break;
      previous = rz;
    }
    const double factor = initial / scale;
    for (int i = 0; i < n; ++i) x[i] += factor * u[i];
    if (!normalize(n, x.data(), trl_norm2(x.data(), n))) return false;
    stage.recurrence += native_timer_elapsed(begin);
    if (accurate(x.data()) && residual <= probe_tol * residual_scale(theta))
      return confirm(panels);
    if (!(residual < .2 * initial)) return false;
  }
  return false;
}

}  // namespace lanczos_edge
#endif

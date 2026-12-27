#ifndef EIGENCORE_ARNOLDI_PROJECTION_H
#define EIGENCORE_ARNOLDI_PROJECTION_H

#include "krylov_products.h"

#ifdef EIGENCORE_LINUX_NEON
namespace arnoldi_projection {

// A verifier panel accumulates each dot product in twelve lanes. Give
// the compiler names for all six pairs to keep the sums in registers.
struct Lanes {
  float64x2_t a{}, b{}, c{}, d{}, e{}, f{};

  void add(const double* u, const double* x) {
    a += vld1q_f64(u) * vld1q_f64(x);
    b += vld1q_f64(u + 2) * vld1q_f64(x + 2);
    c += vld1q_f64(u + 4) * vld1q_f64(x + 4);
    d += vld1q_f64(u + 6) * vld1q_f64(x + 6);
    e += vld1q_f64(u + 8) * vld1q_f64(x + 8);
    f += vld1q_f64(u + 10) * vld1q_f64(x + 10);
  }

  // Preserve the left-to-right reduction and the scalar tail in dots().
  double finish(int n, int i, const double* u, const double* x) const {
    double s = a[0] + a[1];
    s += b[0]; s += b[1];
    s += c[0]; s += c[1];
    s += d[0]; s += d[1];
    s += e[0]; s += e[1];
    s += f[0]; s += f[1];
    for (; i < n; ++i) s += u[i] * x[i];
    return s;
  }
};

template <int cols>
inline void panel(int n, const double* v, const double* x, double* out) {
  static_assert(cols == 1 || cols == 4, "Unexpected Arnoldi panel");
  Lanes p, q, r, s;
  int i = 0;
  for (; i <= n - 12; i += 12) {
    p.add(v + i, x + i);
    if constexpr (cols == 4) {
      q.add(v + n + i, x + i);
      r.add(v + 2 * n + i, x + i);
      s.add(v + 3 * n + i, x + i);
    }
  }
  out[0] = p.finish(n, i, v, x);
  if constexpr (cols == 4) {
    out[1] = q.finish(n, i, v + n, x);
    out[2] = r.finish(n, i, v + 2 * n, x);
    out[3] = s.finish(n, i, v + 3 * n, x);
  }
}

// Scalar Arnoldi takes even and odd sums separately. Eight columns
// allow eight independent loads and additions for each input pair.
inline void eight(int n, const double* v, const double* x, double* out) {
  float64x2_t a{}, b{}, c{}, d{}, e{}, f{}, g{}, h{};
  const auto ld = static_cast<int64_t>(n);
  int i = 0;
  for (; i <= n - 2; i += 2) {
    const auto y = vld1q_f64(x + i);
    a += vld1q_f64(v + i) * y;
    b += vld1q_f64(v + ld + i) * y;
    c += vld1q_f64(v + 2 * ld + i) * y;
    d += vld1q_f64(v + 3 * ld + i) * y;
    e += vld1q_f64(v + 4 * ld + i) * y;
    f += vld1q_f64(v + 5 * ld + i) * y;
    g += vld1q_f64(v + 6 * ld + i) * y;
    h += vld1q_f64(v + 7 * ld + i) * y;
  }
  auto finish = [&](int j, float64x2_t pair) {
    double s = pair[0];
    if (i < n) s += v[j * ld + i] * x[i];
    out[j] = s + pair[1];
  };
  finish(0, a); finish(1, b); finish(2, c); finish(3, d);
  finish(4, e); finish(5, f); finish(6, g); finish(7, h);
}
}  // namespace arnoldi_projection
#endif
#endif

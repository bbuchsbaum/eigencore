#ifndef EIGENCORE_ARNOLDI_SCHUR_H
#define EIGENCORE_ARNOLDI_SCHUR_H

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <R_ext/Lapack.h>
#include "real_norm.h"

// Small real Schur problems in restarted Arnoldi. After truncation and
// expansion, only the retained l columns can violate Hessenberg structure.
// Reuse that structure and work on the short active rows and columns in
// place. Keep the original matrix for a LAPACK retry on any stalled step.
namespace arnoldi_schur {

// Restore Hessenberg form from the bottom of the retained block.
// The new columns are already Hessenberg, so only the first l rows/cols
// participate in the orthogonal similarity.
inline bool arrow_reduce(int m, int l, double* H, double* Q, double* v, double* u) {
  std::fill_n(Q, m * m, 0.);
  for (int i = 0; i < m; ++i) Q[i + i * m] = 1.;
  for (int len = l; len > 1; --len) {
    for (int j = 0; j < len; ++j) v[j] = H[len + j * m];
    const double norm = real_norm::vector(len, v);
    if (norm == 0.) continue;
    if (norm < DBL_MIN / DBL_EPSILON) return false;
    const double diag = -std::copysign(norm, v[len - 1]);
    const double diff = v[len - 1] - diag;
    const double tau = -diff / diag;
    for (int j = 0; j < len - 1; ++j) {
      v[j] /= diff;
      H[len + j * m] = 0.;
    }
    v[len - 1] = 1.;
    H[len + (len - 1) * m] = diag;
    auto right = [&](double* X, int rows) {
      std::fill_n(u, rows, 0.);
      for (int j = 0; j < len; ++j)
        for (int i = 0; i < rows; ++i) u[i] += X[i + j * m] * v[j];
      for (int j = 0; j < len; ++j) {
        const double a = tau * v[j];
        for (int i = 0; i < rows; ++i) X[i + j * m] -= u[i] * a;
      }
    };
    right(H, len);
    right(Q, l);
    for (int j = 0; j < m; ++j) {
      double s = 0.;
      for (int i = 0; i < len; ++i) s += v[i] * H[i + j * m];
      s *= tau;
      for (int i = 0; i < len; ++i) H[i + j * m] -= s * v[i];
    }
  }
  return true;
}

// Orthogonal similarity on a two- or three-column bulge. All cuts use
// the active Hessenberg window. In particular a deflated trailing block
// still has a nonzero upper right coupling that needs the left transform.
template <int width>
inline void right(double* a, int n, int end, double tau, double v, double w) {
  double* b = a + n;
  double* c = width == 3 ? b + n : nullptr;
  for (int i = 0; i < end; ++i) {
    double dot = a[i] + v * b[i];
    if (width == 3) dot += w * c[i];
    dot *= tau;
    a[i] -= dot;
    b[i] -= dot * v;
    if (width == 3) c[i] -= dot * w;
  }
}

template <int width>
inline bool reflector(int n, int lo, int hi, int k, double* H, double* Q, double x,
                      double y, double z) {
  const double scale = std::max(std::abs(x), std::max(std::abs(y), std::abs(z)));
  if (!(scale > 0.) || !std::isfinite(scale)) return false;
  if (scale < 1e-100 || scale > 1e100) {
    x /= scale;
    y /= scale;
    z /= scale;
  }
  const double beta = -std::copysign(std::sqrt(x * x + y * y + z * z), x);
  const double a = x - beta;
  const double v = y / a, w = z / a, tau = -a / beta;
  if (k > lo) {
    double* h = H + (k - 1) * n + k;
    h[0] = (scale < 1e-100 || scale > 1e100) ? beta * scale : beta;
    h[1] = 0.;
    if (width == 3) h[2] = 0.;
  }
  for (int col = k; col < n; ++col) {
    double* h = H + col * n + k;
    double dot = h[0] + v * h[1];
    if (width == 3) dot += w * h[2];
    dot *= tau;
    h[0] -= dot;
    h[1] -= dot * v;
    if (width == 3) h[2] -= dot * w;
  }
  right<width>(H + k * n, n, std::min(hi + 1, k + width + 1), tau, v, w);
  right<width>(Q + k * n, n, n, tau, v, w);
  return true;
}

// A small subdiagonal alone is insufficient for a nonnormal matrix.
// Also bound the product of the two off-diagonal entries relative to
// the local diagonal gap (Ahues--Tisseur deflation test).
inline bool negligible(const double* p, int n) {
  const double x = std::abs(p[1]);
  if (x == 0.) return true;
  const double a = std::abs(p[0]), d = std::abs(p[n + 1]);
  if (x > DBL_EPSILON * (a + d)) return false;
  const double upper = std::abs(p[n]);
  const double ab = std::max(upper, x), ba = std::min(upper, x);
  const double diff = std::abs(p[0] - p[n + 1]);
  const double aa = std::max(d, diff), bb = std::min(d, diff);
  const double s = ab + aa;
  return ba * (ab / s) <= std::max(DBL_MIN / DBL_EPSILON, DBL_EPSILON * (aa / s) * bb);
}

// Implicit Francis double shifts, working upwards from the trailing
// unreduced block. Use both roots of its last 2x2 if complex, otherwise
// the real root nearer the bottom diagonal, twice. Q accumulates every
// orthogonal similarity, including the final real 2x2 rotations.
inline bool schur(int n, double* H, double* Q, double* wr, double* wi) {
  int count = 0;
  int hi = n - 1;
  while (hi >= 0) {
    int lo = hi;
    while (lo > 0) {
      double* p = H + (lo - 1) * (n + 1);
      if (negligible(p, n)) {
        p[1] = 0.;
        break;
      }
      --lo;
    }
    if (hi == lo) {
      wr[hi] = H[hi * (n + 1)];
      wi[hi] = 0.;
      --hi;
      count = 0;
      continue;
    }
    double* p = H + (hi - 1) * (n + 1);
    if (hi == lo + 1) {
      double cs, sn;
      F77_CALL(dlanv2)(p, p + n, p + 1, p + n + 1, wr + lo, wi + lo, wr + hi, wi + hi,
                       &cs, &sn);
      auto rotate = [&](double* u, double* v, int stride, int len) {
        for (int i = 0, j = 0; i < len; ++i, j += stride) {
          const double a = u[j], b = v[j];
          u[j] = cs * a + sn * b;
          v[j] = cs * b - sn * a;
        }
      };
      if (hi + 1 < n) rotate(p + 2 * n, p + 2 * n + 1, n, n - hi - 1);
      rotate(H + n * lo, H + n * hi, 1, lo);
      rotate(Q + n * lo, Q + n * hi, 1, n);
      hi -= 2;
      count = 0;
      continue;
    }
    // Leave difficult cases to the ordinary full Schur driver.
    if (++count > 32) return false;
    double a = p[0], d = p[n + 1], bc = p[n] * p[1];
    const double delta = 0.5 * (a - d), disc = delta * delta + bc;
    if (disc >= 0.) {
      const double denom = delta + std::copysign(std::sqrt(disc), delta);
      const double root = denom == 0. ? d : d - bc / denom;
      d = a = root;
      bc = 0.;
    }
    // Perturb the shifts if the active block is slow to split.
    if (count % 10 == 0) {
      const double extra = std::abs(p[1]) + std::abs(p[-n]);
      d = a = p[n + 1] + 0.75 * extra;
      bc = -0.4375 * extra * extra;
    }
    // First column of (H-a I)(H-d I) - bc I on the active block.
    const double* top = H + lo * (n + 1);
    double x = (top[0] - a) * (top[0] - d) - bc + top[1] * top[n];
    double y = top[1] * ((top[0] - a) + (top[n + 1] - d));
    double z = top[1] * top[n + 2];
    for (int k = lo; k < hi; ++k) {
      if (k > lo) {
        double* f = H + k + (k - 1) * n;
        x = f[0];
        y = f[1];
        z = (k + 1 < hi) ? f[2] : 0.;
      }
      if (k + 1 < hi) {
        if (!reflector<3>(n, lo, hi, k, H, Q, x, y, z)) return false;
      } else {
        if (!reflector<2>(n, lo, hi, k, H, Q, x, y, z)) return false;
      }
    }
  }
  return true;
}
}  // namespace arnoldi_schur
#endif

#ifndef EIGENCORE_GUARDED_CHOLESKY_H
#define EIGENCORE_GUARDED_CHOLESKY_H

#include <cfenv>
#include "deflated_cholesky.h"
#include "krylov_products.h"

// One-sided definiteness test for a real, shifted triangle. Keep the
// factor, diagonal blocks, triangular solves and running Schur complement
// in double precision. Only the temporary panel products use SGEMM.
namespace guarded_cholesky {
using Product = void (*)(const char*, const char*, const int*, const int*, const int*,
                         const float*, const float*, const int*, const float*, const int*,
                         const float*, float*, const int* FCLEN FCLEN);

inline Product product(int n, double norm, double tol) {
#if defined(__APPLE__) && defined(__aarch64__) && !defined(__FAST_MATH__)
  // Only use the tuned provider and range. R need not supply SGEMM.
  if (n < 768 || n > 3072 || !(norm >= 1e-6 && norm <= 1e6) ||
      !(tol >= 1e-10 && tol <= 1e-6) || std::fegetround() != FE_TONEAREST ||
      krylov::products() != krylov::Products::arm_openblas)
    return nullptr;
  static const Product multiply = []() -> Product {
    Dl_info blas{}, dbl{}, sgl{};
    void* entry = dlsym(RTLD_DEFAULT, "sgemm_");
    if (entry && dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &blas) &&
        dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &dbl) &&
        blas.dli_fbase == dbl.dli_fbase &&
        dladdr(entry, &sgl) && dbl.dli_fbase == sgl.dli_fbase)
      return reinterpret_cast<Product>(entry);
    return nullptr;
  }();
  return multiply;
#else
  return nullptr;
#endif
}

constexpr int width = 96;

// For a panel B of w columns the symmetric error E in the computed
// lower triangle of B B' obeys |E| <= gamma_(w+2) |B| |B|' (two casts
// and a dot product). Subtract a diagonal D bounding those absolute row
// sums. D +/- E are positive semidefinite by diagonal dominance. Thus
// positivity of the *smaller* updated triangle suffices for the original.
// See inertia_deflated_cholesky_check for the remaining double errors.
inline int factor(int n, double* H, int ld, Product multiply, float* scratch,
                  double* rows, double& guard) {
  const char lower = 'L', right = 'R', trans = 'T', normal = 'N';
  const double one = 1.;
  const float alpha = 1.f, zero = 0.f;
  float* block = scratch + ld * width;
  guard = 0;
  for (int j = 0; j < n; j += width) {
    eigencore_check_interrupt();
    const int w = std::min(width, n - j), h = n - j - w;
    double* diag = H + j * (ld + 1);
    int info = 0;
    F77_CALL(dpotrf)(&lower, &w, diag, &ld, &info FCONE);
    if (info || !h) return info;
    F77_CALL(dtrsm)(&right, &lower, &trans, &normal, &h, &w, &one, diag, &ld,
                    diag + w, &ld FCONE FCONE FCONE FCONE);
    std::fill_n(rows, h, 0.);
    for (int k = 0; k < w; ++k) {
      const double* col = diag + w + k * ld;
      double sums[8] = {};
      int i = 0;
      for (; i <= h - 8; i += 8) {
        for (int r = 0; r < 8; ++r) sums[r] += std::abs(col[i + r]);
      }
      for (; i < h; ++i) sums[0] += std::abs(col[i]);
      double total = 0.;
      for (double value : sums) total += value;
      if (!(total < 1e8)) return n + 1;
      for (int r = 0; r < h; ++r) {
        rows[r] += total * std::abs(col[r]);
        scratch[k * ld + r] = static_cast<float>(col[r]);
      }
    }
    // With w <= 96, 1.01 covers the gamma denominator and double
    // summation error. At most 3072 entries per row, |B_ij| < 1e8.
    // Even flushing subnormal float inputs/products adds < 1e-21 per row.
    const double coeff = (w + 2) * (0.5 * FLT_EPSILON) * 1.01;
    double* trailing = diag + w * (ld + 1);
    double largest = 0.;
    for (int e = 0; e < h; e += width) {
      const int c = std::min(width, h - e), m = h - e;
      multiply(&normal, &trans, &m, &c, &w, &alpha, scratch + e, &ld, scratch + e,
               &ld, &zero, block, &ld FCONE FCONE);
      for (int k = 0; k < c; ++k) {
        double* dst = trailing + e + (e + k) * ld;
        for (int i = k; i < m; ++i) dst[i] -= block[i + k * ld];
        const double bound = coeff * rows[e + k] + 1e-21;
        dst[k] -= bound;
        largest = std::max(largest, bound);
      }
    }
    guard += largest;
  }
  return 0;
}
}  // namespace guarded_cholesky
#endif

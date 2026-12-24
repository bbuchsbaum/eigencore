#ifndef EIGENCORE_GUARDED_CHOLESKY_H
#define EIGENCORE_GUARDED_CHOLESKY_H

#include <cfenv>
#include "deflated_cholesky.h"
#include "krylov_products.h"

// One-sided definiteness test for a real, shifted triangle. Keep the
// factor, diagonal blocks, triangular solves and running Schur complement
// in double precision. Only the inner products of panel rows use floats.
namespace guarded_cholesky {
inline bool available(int n, double norm, double tol) {
#if defined(__APPLE__) && defined(__aarch64__) && !defined(__FAST_MATH__)
  if (n < 768 || n > 3072 || !(norm >= 1e-6 && norm <= 1e6) ||
      !(tol >= 1e-10 && tol <= 1e-6) || std::fegetround() != FE_TONEAREST ||
      krylov::products() != krylov::Products::arm_openblas)
    return false;
  static const bool consistent = []() {
    Dl_info mv{}, mm{};
    return dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &mv) &&
           dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &mm) &&
           mv.dli_fbase == mm.dli_fbase;
  }();
  return consistent;
#else
  return false;
#endif
}

constexpr int width = 96;
constexpr int tile_rows = 12, tile_cols = 6;
static_assert(width >= tile_rows && tile_rows % tile_cols == 0, "Invalid Cholesky tile");

// Subtract the lower triangle of B B' without materializing a rectangular
// product. Each sum follows one row pair in order, starting at zero. Only
// convert to double for the final subtraction. B has zero-padded rows.
inline void update(int h, int ld, const float* __restrict__ B, double* __restrict__ H) {
  for (int j = 0; j < h; j += tile_cols) {
    for (int i = j / tile_rows * tile_rows; i < h; i += tile_rows) {
      float sums[tile_cols][tile_rows] = {};
      for (int k = 0; k < width; ++k) {
        const float* col = B + k * ld;
        for (int c = 0; c < tile_cols; ++c) {
          const float x = col[j + c];
          for (int r = 0; r < tile_rows; ++r) sums[c][r] += col[i + r] * x;
        }
      }
      double* dst = H + i + j * ld;
      if (i >= j + tile_cols && i + tile_rows <= h) {
        for (int c = 0; c < tile_cols; ++c)
          for (int r = 0; r < tile_rows; ++r) dst[c * ld + r] -= sums[c][r];
      } else {
        for (int c = 0; c < std::min(tile_cols, h - j); ++c)
          for (int r = std::max(0, j + c - i); r < std::min(tile_rows, h - i); ++r)
            dst[c * ld + r] -= sums[c][r];
      }
    }
  }
}

// For a panel B of w columns the symmetric error E in the computed
// lower triangle of B B' obeys |E| <= gamma_(w+2) |B| |B|' (two casts
// and a dot product). Subtract a diagonal D bounding those absolute row
// sums. D +/- E are positive semidefinite by diagonal dominance. Thus
// positivity of the *smaller* updated triangle suffices for the original.
// See inertia_deflated_cholesky_check for the remaining double errors.
inline int factor(int n, double* H, int ld, float* scratch,
                  double* rows, double& guard) {
  const char lower = 'L', right = 'R', trans = 'T', normal = 'N';
  const double one = 1.;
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
      // A nonempty trailing block implies w == width and h <= ld - width.
      std::fill_n(scratch + k * ld + h, tile_rows - 1, 0.f);
    }
    // With w <= 96, 1.01 covers the gamma denominator and double
    // summation error. At most 3072 entries per row, |B_ij| < 1e8.
    // Even flushing subnormal float inputs/products adds < 1e-21 per row.
    const double coeff = (w + 2) * (0.5 * FLT_EPSILON) * 1.01;
    double* trailing = diag + w * (ld + 1);
    double largest = 0.;
    update(h, ld, scratch, trailing);
    for (int k = 0; k < h; ++k) {
      const double bound = coeff * rows[k] + 1e-21;
      trailing[k * (ld + 1)] -= bound;
      largest = std::max(largest, bound);
    }
    guard += largest;
  }
  return 0;
}
}  // namespace guarded_cholesky
#endif

#ifndef EIGENCORE_GUARDED_CHOLESKY_H
#define EIGENCORE_GUARDED_CHOLESKY_H

#include <algorithm>
#include <cmath>
#include "krylov_products.h"
#if defined(EIGENCORE_LINUX_NEON) || (defined(__APPLE__) && defined(__aarch64__) && \
     defined(__ARM_NEON) && __has_include(<arm_neon.h>))
#include <arm_neon.h>
#define EIGENCORE_NEON_SOLVE
#endif

// Local single-precision factor for arm64. Only rounded_cholesky
// can select this kernel. It checks the factor's backward error against
// the shift allowance before any result can be used.
namespace guarded_cholesky {
constexpr int width = 32;
constexpr int tile = 8;

#ifdef EIGENCORE_LINUX_NEON
// GCC can spill the array of partial sums on every inner iteration.
// Keep each 4-by-4 product in four registers, one per output column.
struct Product4 {
  float32x4_t c0{}, c1{}, c2{}, c3{};

  void add(float32x4_t a, float32x4_t b) {
    c0 = vfmaq_laneq_f32(c0, a, b, 0);
    c1 = vfmaq_laneq_f32(c1, a, b, 1);
    c2 = vfmaq_laneq_f32(c2, a, b, 2);
    c3 = vfmaq_laneq_f32(c3, a, b, 3);
  }

  void subtract(float* z, int ld) const {
    vst1q_f32(z, vsubq_f32(vld1q_f32(z), c0));
    vst1q_f32(z + ld, vsubq_f32(vld1q_f32(z + ld), c1));
    vst1q_f32(z + 2 * ld, vsubq_f32(vld1q_f32(z + 2 * ld), c2));
    vst1q_f32(z + 3 * ld, vsubq_f32(vld1q_f32(z + 3 * ld), c3));
  }
};
#endif

// A and B are two groups of eight rows from the same packed panel.
// Split the rows into two groups of four so that the sums vectorize.
// Each dot starts at zero, with just one subtraction from the triangle.
inline void update(const float* A, const float* B, float* dst, int ld) {
#ifdef EIGENCORE_LINUX_NEON
  static_assert(tile == 8, "The four quadrants cover one 8-by-8 tile");
  Product4 top_left, bottom_left, top_right, bottom_right;
  for (int k = 0; k < width; ++k) {
    const auto top = vld1q_f32(A + k * tile), bottom = vld1q_f32(A + k * tile + 4);
    const auto left = vld1q_f32(B + k * tile), right = vld1q_f32(B + k * tile + 4);
    top_left.add(top, left);
    bottom_left.add(bottom, left);
    top_right.add(top, right);
    bottom_right.add(bottom, right);
  }
  top_left.subtract(dst, ld);
  bottom_left.subtract(dst + 4, ld);
  top_right.subtract(dst + 4 * ld, ld);
  bottom_right.subtract(dst + 4 * ld + 4, ld);
#else
  float sums[tile][2][4] = {};
  for (int k = 0; k < width; ++k) {
    for (int half = 0; half < 2; ++half) {
      for (int c = 0; c < tile; ++c)
        for (int r = 0; r < 4; ++r)
          sums[c][half][r] += A[k * tile + 4 * half + r] * B[k * tile + c];
    }
  }
  for (int c = 0; c < tile; ++c)
    for (int half = 0; half < 2; ++half)
      for (int r = 0; r < 4; ++r) dst[c * ld + 4 * half + r] -= sums[c][half][r];
#endif
}

#ifdef EIGENCORE_NEON_SOLVE
// Four consecutive columns share the same earlier entries. Keep
// the two halves of each column together while solving the panel.
struct PanelColumn {
  float32x4_t top, bottom;

  explicit PanelColumn(const float* src)
      : top(vld1q_f32(src)), bottom(vld1q_f32(src + 4)) {}

  void subtract(const PanelColumn& x, float a) {
    top -= x.top * a;
    bottom -= x.bottom * a;
  }

  void finish(float scale, float* col, float* dest) {
    top *= scale;
    bottom *= scale;
    vst1q_f32(col, top);
    vst1q_f32(col + 4, bottom);
    vst1q_f32(dest, top);
    vst1q_f32(dest + 4, bottom);
  }
};

// Finish in triangular order. Each output still uses the original
// sequence of subtractions before multiplication by the reciprocal.
inline void solve(const float d[][width], float* panel, int ld, float* packed) {
  static_assert(width % 4 == 0 && tile == 8, "Check the triangular block size");
  for (int k = 0; k < width; k += 4) {
    PanelColumn x0(panel + k * ld);
    PanelColumn x1(panel + (k + 1) * ld);
    PanelColumn x2(panel + (k + 2) * ld);
    PanelColumn x3(panel + (k + 3) * ld);
    for (int q = 0; q < k; ++q) {
      const PanelColumn prev(packed + q * tile);
      x0.subtract(prev, d[k][q]);
      x1.subtract(prev, d[k + 1][q]);
      x2.subtract(prev, d[k + 2][q]);
      x3.subtract(prev, d[k + 3][q]);
    }
    x0.finish(d[k][k], panel + k * ld, packed + k * tile);
    x1.subtract(x0, d[k + 1][k]);
    x1.finish(d[k + 1][k + 1], panel + (k + 1) * ld, packed + (k + 1) * tile);
    x2.subtract(x0, d[k + 2][k]);
    x2.subtract(x1, d[k + 2][k + 1]);
    x2.finish(d[k + 2][k + 2], panel + (k + 2) * ld, packed + (k + 2) * tile);
    x3.subtract(x0, d[k + 3][k]);
    x3.subtract(x1, d[k + 3][k + 1]);
    x3.subtract(x2, d[k + 3][k + 2]);
    x3.finish(d[k + 3][k + 3], panel + (k + 3) * ld, packed + (k + 3) * tile);
  }
}
#else
// Solve eight rows together. The packed copy is used for dependencies
// within the solve and for both sides of every subsequent tile product.
inline void solve(const float d[][width], float* panel, int ld, float* packed) {
  for (int k = 0; k < width; ++k) {
    float* col = panel + k * ld;
    float x[tile];
    std::copy_n(col, tile, x);
    for (int q = 0; q < k; ++q)
      for (int r = 0; r < tile; ++r) x[r] -= packed[q * tile + r] * d[k][q];
    for (int r = 0; r < tile; ++r) col[r] = packed[k * tile + r] = x[r] * d[k][k];
  }
}
#endif
#undef EIGENCORE_NEON_SOLVE

// H holds the lower triangle only. Keep a row-major copy of the small
// diagonal factor, with reciprocal pivots for the rectangular solves.
// The extra rounding of each reciprocal is included in the guard.
inline bool factor(int n, float* H, int ld, float* work) {
  float d[width][width];
  for (int j = 0; j < n; j += width) {
    eigencore_check_interrupt();
    const int w = std::min(width, n - j), h = n - j - w;
    float* diag = H + j * (ld + 1);
    for (int k = 0; k < w; ++k) {
      float* col = diag + k * ld;
      float pivot = col[k];
      for (int q = 0; q < k; ++q) pivot -= d[k][q] * d[k][q];
      if (!(pivot > 0.f)) return false;
      col[k] = std::sqrt(pivot);
      d[k][k] = 1.f / col[k];
      for (int i = k + 1; i < w; ++i) {
        float x = col[i];
        for (int q = 0; q < k; ++q) x -= d[i][q] * d[k][q];
        col[i] = d[i][k] = x * d[k][k];
      }
    }
    if (!h) break;

    // A trailing block implies w == width. Zero-pad the final group
    // privately. Its packed rows still fit in width * ld slots, since
    // h <= n - width. The actual matrix needs no padding.
    float* panel = diag + w;
    const int full = h - h % tile;
    for (int i = 0; i < full; i += tile)
      solve(d, panel + i, ld, work + i * width);
    if (full < h) {
      float last[width * tile] = {};
      for (int k = 0; k < width; ++k)
        std::copy_n(panel + k * ld + full, h - full, last + k * tile);
      solve(d, last, tile, work + full * width);
      for (int k = 0; k < width; ++k)
        std::copy_n(last + k * tile, h - full, panel + k * ld + full);
    }
    float* trailing = diag + w * (ld + 1);
    for (int c = 0; c < h; c += tile) {
      const float* right = work + c * width;
      for (int i = c; i < h; i += tile) {
        float* dst = trailing + c * ld + i;
        const float* left = work + i * width;
        if (i > c && i + tile <= h) {
          update(left, right, dst, ld);
        } else {
          // Neither read the unused upper triangle nor write past a
          // partial tile. The temporary holds the negated product.
          float temp[tile * tile] = {};
          update(left, right, temp, tile);
          for (int s = 0; s < std::min(tile, h - c); ++s)
            for (int r = std::max(0, c + s - i); r < std::min(tile, h - i); ++r)
              dst[s * ld + r] += temp[s * tile + r];
        }
      }
    }
  }
  return true;
}

// Solve L L' x = b in place when the reference BLAS lacks SGEMV. The
// solution only proposes a correction. Recheck it on the original A.
inline void substitute(int n, const float* L, int ld, float* x) {
  for (int j = 0; j < n; ++j) {
    const float* col = L + j * ld;
    const float y = x[j] / col[j];
    x[j] = y;
    for (int i = j + 1; i < n; ++i) x[i] -= col[i] * y;
  }
  for (int j = n - 1; j >= 0; --j) {
    const float* col = L + j * ld;
    float sums[8] = {};
    int i = j + 1;
    for (; i <= n - 8; i += 8)
      for (int r = 0; r < 8; ++r) sums[r] += col[i + r] * x[i + r];
    float dot = 0;
    for (float s : sums) dot += s;
    for (; i < n; ++i) dot += col[i] * x[i];
    x[j] = (x[j] - dot) / col[j];
  }
}
}  // namespace guarded_cholesky
#endif

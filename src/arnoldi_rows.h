#ifndef EIGENCORE_ARNOLDI_ROWS_H
#define EIGENCORE_ARNOLDI_ROWS_H

#include <algorithm>
#include <cmath>
#include "krylov_products.h"

// With a supported arm64 OpenBLAS, stream 16 adjacent output rows.
// The matrix is packed once, within the existing transpose budget.
namespace arnoldi_rows {
constexpr int width = 16;

inline bool supported() {
  return krylov::products() == krylov::Products::arm_openblas || krylov::linux_arm_serial();
}

// Immediately above the double-copy limit, stream pairs of original
// columns. One pass over y accounts for two inputs in their original
// order. Both streams have unit stride and require no temporary storage.
inline void column_pairs(int n, const double* __restrict__ A,
                         const double* __restrict__ x, double* __restrict__ y) {
  std::fill_n(y, n, 0.);
  int j = 0;
  for (; j <= n - 2; j += 2, A += 2 * n) {
    const double a = x[j], b = x[j + 1];
    int i = 0;
#ifdef EIGENCORE_LINUX_NEON
    for (; i <= n - 12; i += 12) {
      const double* p = A + i;
      double* dst = y + i;
      auto r0 = vfmaq_n_f64(vld1q_f64(dst), vld1q_f64(p), a);
      auto r1 = vfmaq_n_f64(vld1q_f64(dst + 2), vld1q_f64(p + 2), a);
      auto r2 = vfmaq_n_f64(vld1q_f64(dst + 4), vld1q_f64(p + 4), a);
      auto r3 = vfmaq_n_f64(vld1q_f64(dst + 6), vld1q_f64(p + 6), a);
      auto r4 = vfmaq_n_f64(vld1q_f64(dst + 8), vld1q_f64(p + 8), a);
      auto r5 = vfmaq_n_f64(vld1q_f64(dst + 10), vld1q_f64(p + 10), a);
      p += n;
      vst1q_f64(dst, vfmaq_n_f64(r0, vld1q_f64(p), b));
      vst1q_f64(dst + 2, vfmaq_n_f64(r1, vld1q_f64(p + 2), b));
      vst1q_f64(dst + 4, vfmaq_n_f64(r2, vld1q_f64(p + 4), b));
      vst1q_f64(dst + 6, vfmaq_n_f64(r3, vld1q_f64(p + 6), b));
      vst1q_f64(dst + 8, vfmaq_n_f64(r4, vld1q_f64(p + 8), b));
      vst1q_f64(dst + 10, vfmaq_n_f64(r5, vld1q_f64(p + 10), b));
    }
#endif
    for (; i < n; ++i) y[i] = std::fma(b, A[n + i], std::fma(a, A[i], y[i]));
  }
  if (j < n) {
    for (int i = 0; i < n; ++i) y[i] = std::fma(x[j], A[i], y[i]);
  }
}

template <class T>
inline void pack(int n, const double* __restrict__ A, double inv,
                 T* __restrict__ out, int ld, bool strips) {
  if (strips) {
    for (int j = 0; j < n; j += width) {
      const int b = std::min(width, n - j);
      for (int i = 0; i < n; ++i) {
        const double* part = A + i * n + j;
        for (int r = 0; r < b; ++r) out[r] = static_cast<T>(part[r] * inv);
        out += b;
      }
    }
    return;
  }
  // Read adjacent pairs and write eight consecutive entries per row.
  // Bound the number of open output rows, including the last short tile.
  for (int i = 0; i < n; i += 256) {
    const int end = std::min(i + 256, n);
    int j = 0;
    for (; j <= n - 8; j += 8) {
      int r = i;
      for (; r <= end - 2; r += 2) {
        double tmp[2][8];
        for (int b = 0; b < 8; ++b) {
          for (int c = 0; c < 2; ++c) tmp[c][b] = A[(j + b) * n + r + c] * inv;
        }
        for (int c = 0; c < 2; ++c) {
          for (int b = 0; b < 8; ++b) out[(r + c) * ld + j + b] = static_cast<T>(tmp[c][b]);
        }
      }
      if (r < end) {
        for (int b = 0; b < 8; ++b) out[r * ld + j + b] = static_cast<T>(A[(j + b) * n + r] * inv);
      }
    }
    for (; j < n; ++j) {
      for (int r = i; r < end; ++r) out[r * ld + j] = static_cast<T>(A[j * n + r] * inv);
    }
  }
}

#ifdef EIGENCORE_LINUX_NEON
// GCC can spill a loop over an array of sums on every input. Name all
// sixteen accumulators so that both the even and odd sums stay live.
template <class T> struct Strip;

template <> struct Strip<double> {
  float64x2_t a{}, b{}, c{}, d{}, e{}, f{}, g{}, h{};
  void add(const double* p, double x) {
    a = vfmaq_n_f64(a, vld1q_f64(p), x);
    b = vfmaq_n_f64(b, vld1q_f64(p + 2), x);
    c = vfmaq_n_f64(c, vld1q_f64(p + 4), x);
    d = vfmaq_n_f64(d, vld1q_f64(p + 6), x);
    e = vfmaq_n_f64(e, vld1q_f64(p + 8), x);
    f = vfmaq_n_f64(f, vld1q_f64(p + 10), x);
    g = vfmaq_n_f64(g, vld1q_f64(p + 12), x);
    h = vfmaq_n_f64(h, vld1q_f64(p + 14), x);
  }
  void combine(const Strip& other, double* y) const {
    vst1q_f64(y, vaddq_f64(a, other.a));
    vst1q_f64(y + 2, vaddq_f64(b, other.b));
    vst1q_f64(y + 4, vaddq_f64(c, other.c));
    vst1q_f64(y + 6, vaddq_f64(d, other.d));
    vst1q_f64(y + 8, vaddq_f64(e, other.e));
    vst1q_f64(y + 10, vaddq_f64(f, other.f));
    vst1q_f64(y + 12, vaddq_f64(g, other.g));
    vst1q_f64(y + 14, vaddq_f64(h, other.h));
  }
};

template <> struct Strip<float> {
  float32x4_t a{}, b{}, c{}, d{};
  void add(const float* p, float x) {
    a = vfmaq_n_f32(a, vld1q_f32(p), x);
    b = vfmaq_n_f32(b, vld1q_f32(p + 4), x);
    c = vfmaq_n_f32(c, vld1q_f32(p + 8), x);
    d = vfmaq_n_f32(d, vld1q_f32(p + 12), x);
  }
  void combine(const Strip& other, float* y) const {
    vst1q_f32(y, vaddq_f32(a, other.a));
    vst1q_f32(y + 4, vaddq_f32(b, other.b));
    vst1q_f32(y + 8, vaddq_f32(c, other.c));
    vst1q_f32(y + 12, vaddq_f32(d, other.d));
  }
};
#endif

template <class T>
inline void apply(int n, const T* __restrict__ p, const T* __restrict__ x,
                  T* __restrict__ y) {
  int j = 0;
  for (; j <= n - width; j += width) {
    int i = 0;
#ifdef EIGENCORE_LINUX_NEON
    static_assert(width == 16, "Each strip holds sixteen rows");
    Strip<T> even, odd;
    for (; i <= n - 2; i += 2) {
      even.add(p, x[i]);
      odd.add(p + width, x[i + 1]);
      p += 2 * width;
    }
    even.combine(odd, y + j);
#else
    T even[width] = {}, odd[width] = {};
    for (; i <= n - 2; i += 2) {
      for (int r = 0; r < width; ++r) {
        even[r] += p[r] * x[i];
        odd[r] += p[width + r] * x[i + 1];
      }
      p += 2 * width;
    }
    for (int r = 0; r < width; ++r) y[j + r] = even[r] + odd[r];
#endif
    if (i < n) {
      for (int r = 0; r < width; ++r) y[j + r] += p[r] * x[i];
      p += width;
    }
  }
  // The short final strip has no padding.
  if (j < n) {
    std::fill(y + j, y + n, T(0));
    for (int i = 0; i < n; ++i) {
      for (int r = j; r < n; ++r) y[r] += *p++ * x[i];
    }
  }
}
}  // namespace arnoldi_rows

#endif

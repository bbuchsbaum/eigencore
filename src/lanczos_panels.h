#ifndef EIGENCORE_LANCZOS_PANELS_H
#define EIGENCORE_LANCZOS_PANELS_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>
#include "krylov_products.h"

namespace lanczos_edge {

// The packed triangle is only a search operator. The residual, Rayleigh
// quotient, final complement checks and factors use the original A.
struct Panels {
  static constexpr int width = 128, group = 4;
  bool fused = false, aligned = false;
  float* first = nullptr;
  std::unique_ptr<float[]> data;
  std::vector<float> x, y;
  double scale = 1;
  krylov::Sgemv gemv = nullptr;

  bool prepare(int n, const double* A, double norm, bool long_search,
               EigencoreWorkspace& workspace, bool extended = false) {
    // The space for 32 extra rows per column covers either the ordinary
    // stride (at most 31), or up to 63 floats of initial alignment and
    // 63 zero rows in the last partial panel only (at most 127 columns).
    aligned = krylov::arm_accelerate();
    const bool linux_serial = krylov::linux_arm_serial();
    fused = linux_serial || krylov::products() == krylov::Products::arm_openblas ||
            krylov::arm_reference();
    const int minimum = long_search && linux_serial ? 512 :
                        long_search && (aligned || fused) ? 768 : 1024;
    const int64_t count = static_cast<int64_t>(n) * (n + width + 64) / 2;
    // Only a long unfactored search can justify the extra storage.
    // At 4096 rows the padded triangle occupies at most 33.5 MiB.
    if (n < minimum || n > 4096 ||
        (count > 24 * 1024 * 1024 / static_cast<int64_t>(sizeof(float)) &&
         !(long_search && extended))) return false;
    gemv = krylov::single_product();
    if (!gemv && !krylov::arm_reference()) return false;
    const int m = fused ? (n + group - 1) / group * group : n;
    // With full diagonal squares the fused layout holds m/group groups
    // of heights group, 2*group, ..., m. Its size never exceeds count.
    const int64_t size = fused ? static_cast<int64_t>(m) * (m + group) / 2 : count;
    data.reset(new (std::nothrow) float[static_cast<size_t>(size)]);
    if (!data) return false;
    if (aligned) {
      void* buffer = data.get();
      size_t bytes = size * sizeof(float);
      first = static_cast<float*>(std::align(256, bytes - 63 * sizeof(float), buffer, bytes));
      if (!first) {
        data.reset();
        return false;
      }
    } else {
      first = data.get();
    }
    ++workspace.allocation_count;
    workspace.bytes_allocated += size * sizeof(float);
    x.assign(product_length(m), 0.f);
    y.resize(m);
    // Scale by a power of two near the largest column norm, keeping the
    // cast in range without a change to the relative spacing of the entries.
    scale = std::scalbn(1., std::ilogb(norm));
    const double inv = 1 / scale;
    if (fused) {
      pack_fused(n, A, inv);
      return true;
    }
    float* dst = first;
    for (int j = 0; j < n; j += width) {
      const int h = j + std::min(width, n - j), ld = stride(h);
      for (int c = j; c < h; ++c) {
        const double* col = A + static_cast<size_t>(c) * n;
        for (int i = 0; i < h; ++i) dst[i] = static_cast<float>(col[i] * inv);
        if (aligned) std::fill(dst + h, dst + ld, 0.f);
        dst += ld;
      }
    }
    return true;
  }

  void apply(int n, const double* v, double* av) {
    for (int i = 0; i < n; ++i) x[i] = static_cast<float>(v[i]);
    if (fused)
      apply_fused(n);
    else
      apply_blas(n);
    for (int i = 0; i < n; ++i) av[i] = scale * static_cast<double>(y[i]);
  }

 private:
  // Full panels already span a multiple of 64 floats. Zero-pad only the
  // final dot products. The reverse products still have exactly j rows.
  int product_length(int h) const { return aligned ? (h + 63) & ~63 : h; }
  int stride(int h) const { return aligned ? product_length(h) : krylov::packed_stride(h); }

  void apply_blas(int n) {
    const float* part = first;
    const int inc = 1;
    const float one = 1, zero = 0;
    const char trans = 'T', normal = 'N';
    for (int j = 0; j < n; j += width) {
      const int b = std::min(width, n - j), h = j + b, ld = stride(h);
      const int inner = product_length(h);
      gemv(&trans, &inner, &b, &one, part, &ld, x.data(), &inc, &zero, y.data() + j,
           &inc FCONE);
      if (j)
        gemv(&normal, &j, &b, &one, part, &ld, x.data() + j, &inc, &one, y.data(),
             &inc FCONE);
      part += ld * b;
    }
  }

  // A pair of SGEMVs reads an off-diagonal panel twice. A 4-by-4 square
  // feeds both products from the same loads. Keep the diagonal in full.
  void pack_fused(int n, const double* A, double inv) {
    float* dst = data.get();
    for (int j = 0; j < n; j += group) {
      const int b = std::min(group, n - j);
      // The last group can be short. Pad its rows and columns with zeros.
      if (b < group) std::fill_n(dst, (j + group) * group, 0.f);
      for (int i = 0; i < j; i += group) {
        for (int c = 0; c < b; ++c) {
          const double* col = A + static_cast<size_t>(j + c) * n + i;
          for (int k = 0; k < group; ++k)
            dst[c * group + k] = static_cast<float>(col[k] * inv);
        }
        dst += group * group;
      }
      for (int c = 0; c < b; ++c) {
        const double* col = A + static_cast<size_t>(j + c) * n + j;
        for (int k = 0; k < b; ++k)
          dst[c * group + k] = static_cast<float>(col[k] * inv);
      }
      dst += group * group;
    }
  }

  void apply_fused(int n) {
    const float* src = data.get();
    for (int j = 0; j < n; j += group) {
      float sums[group][group] = {}, weights[group];
      for (int c = 0; c < group; ++c) weights[c] = x[j + c];
      // Each 4-by-4 square updates both directions while in registers.
#ifdef EIGENCORE_LINUX_NEON
      static_assert(group == 4, "One float vector per column of the square");
      const auto w = vld1q_f32(weights);
      float32x4_t partial[group] = {};
      auto update = [&](int i, const float* block) {
        const auto u = vld1q_f32(x.data() + i);
        auto dst = vld1q_f32(y.data() + i);
        const auto a = vld1q_f32(block), b = vld1q_f32(block + 4);
        const auto c = vld1q_f32(block + 8), d = vld1q_f32(block + 12);
        partial[0] = vfmaq_f32(partial[0], a, u);
        partial[1] = vfmaq_f32(partial[1], b, u);
        partial[2] = vfmaq_f32(partial[2], c, u);
        partial[3] = vfmaq_f32(partial[3], d, u);
        dst = vfmaq_laneq_f32(dst, a, w, 0);
        dst = vfmaq_laneq_f32(dst, b, w, 1);
        dst = vfmaq_laneq_f32(dst, c, w, 2);
        dst = vfmaq_laneq_f32(dst, d, w, 3);
        vst1q_f32(y.data() + i, dst);
      };
      // Batch three squares without changing the order of any sum.
      int i = 0;
      for (; i <= j - 12; i += 12) {
        update(i, src);
        update(i + 4, src + 16);
        update(i + 8, src + 32);
        src += 48;
      }
      for (; i < j; i += group) {
        update(i, src);
        src += group * group;
      }
      for (int c = 0; c < group; ++c) vst1q_f32(sums[c], partial[c]);
#else
      for (int i = 0; i < j; i += group) {
        float u[group], dst[group];
        for (int k = 0; k < group; ++k) {
          u[k] = x[i + k];
          dst[k] = y[i + k];
        }
        for (int c = 0; c < group; ++c) {
          for (int k = 0; k < group; ++k) {
            const float a = src[c * group + k];
            sums[c][k] += a * u[k];
            dst[k] += a * weights[c];
          }
        }
        for (int k = 0; k < group; ++k) y[i + k] = dst[k];
        src += group * group;
      }
#endif
      for (int c = 0; c < group; ++c) {
        float dot = 0;
        for (float value : sums[c]) dot += value;
        for (int k = 0; k < group; ++k) dot += weights[k] * src[c * group + k];
        y[j + c] = dot;
      }
      src += group * group;
    }
  }
};

// On x-perp, test whether a fresh Gaussian start could still be hiding
// a root near either end. For a tridiagonal T with positive off-diagonals,
// beta_m * [(shift I - T)^(-1)](1,m) is the product of beta_i / pivot_i.
// In exact arithmetic this bounds the start's overlap with a unit
// eigenvector beyond the shift. In a rounded recurrence use it only as
// a reason to retry, never as a proof of completeness.
struct ShiftProbe {
  double shift, previous = 0., overlap = 1.;

  bool advance(double a, double beta) {
    // Check every pivot until both ends pass together. A later
    // nonpositive pivot overrides any earlier small overlap.
    const double pivot = shift - a - previous;
    if (!(pivot > 0.) || !std::isfinite(pivot)) return false;
    const double ratio = beta / pivot;
    previous = ratio * beta;
    overlap *= ratio;
    return std::isfinite(previous) && std::isfinite(overlap);
  }
};

}  // namespace lanczos_edge
#endif

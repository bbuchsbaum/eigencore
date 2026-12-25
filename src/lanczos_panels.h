#ifndef EIGENCORE_LANCZOS_PANELS_H
#define EIGENCORE_LANCZOS_PANELS_H

#include <algorithm>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>
#include "krylov_products.h"

namespace lanczos_edge {

// The packed triangle is only a search operator. The residual, Rayleigh
// quotient, complement and any factorization always use the original A.
struct Panels {
  static constexpr int width = 128, group = 8, rows = 4;
  bool fused = false, aligned = false;
  float* first = nullptr;
  std::unique_ptr<float[]> data;
  std::vector<float> x, y;
  double scale = 1;
  krylov::Sgemv gemv = nullptr;

  bool prepare(int n, const double* A, double norm, bool long_search,
               EigencoreWorkspace& workspace) {
    // The space for 32 extra rows per column covers either the ordinary
    // stride (at most 31), or up to 63 floats of initial alignment and
    // 63 zero rows in the last partial panel only (at most 127 columns).
    aligned = krylov::arm_accelerate();
    const int minimum = aligned && long_search ? 768 : 1024;
    const int64_t count = static_cast<int64_t>(n) * (n + width + 64) / 2;
    if (n < minimum || count > 24 * 1024 * 1024 / static_cast<int64_t>(sizeof(float)))
      return false;
    gemv = krylov::single_product();
    if (!gemv) return false;
    fused = krylov::products() == krylov::Products::arm_openblas;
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

  // A pair of SGEMVs reads an off-diagonal panel twice. On Apple silicon
  // with OpenBLAS, interleave short rows of eight columns instead. Each
  // load then feeds both products. Keep the diagonal square in full.
  void pack_fused(int n, const double* A, double inv) {
    float* dst = data.get();
    for (int j = 0; j < n; j += group) {
      const int b = std::min(group, n - j);
      // The last group can be short. Pad its rows and columns with zeros.
      if (b < group) std::fill_n(dst, (j + group) * group, 0.f);
      for (int i = 0; i < j; i += rows) {
        for (int c = 0; c < b; ++c) {
          const double* col = A + static_cast<size_t>(j + c) * n + i;
          for (int k = 0; k < rows; ++k)
            dst[c * rows + k] = static_cast<float>(col[k] * inv);
        }
        dst += group * rows;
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
      float sums[group][rows] = {}, weights[group];
      for (int c = 0; c < group; ++c) weights[c] = x[j + c];
      // All earlier groups have initialized their part of y. Independent
      // even and odd sums shorten the dependency chain for each row.
      for (int i = 0; i < j; i += rows) {
        float u[rows], even[rows], odd[rows] = {};
        for (int k = 0; k < rows; ++k) {
          u[k] = x[i + k];
          even[k] = y[i + k];
        }
        for (int c = 0; c < group; ++c) {
          for (int k = 0; k < rows; ++k) {
            const float a = src[c * rows + k];
            sums[c][k] += a * u[k];
            if (c % 2)
              odd[k] += a * weights[c];
            else
              even[k] += a * weights[c];
          }
        }
        for (int k = 0; k < rows; ++k) y[i + k] = even[k] + odd[k];
        src += rows * group;
      }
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

}  // namespace lanczos_edge
#endif

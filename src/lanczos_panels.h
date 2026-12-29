#ifndef EIGENCORE_LANCZOS_PANELS_H
#define EIGENCORE_LANCZOS_PANELS_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>
#include "krylov_products.h"
#if defined(EIGENCORE_LINUX_NEON) || (defined(__APPLE__) && defined(__aarch64__) && \
     defined(__ARM_NEON) && __has_include(<arm_neon.h>))
#include <arm_neon.h>
#define EIGENCORE_PANEL_NEON
#endif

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

  static constexpr int64_t capacity(int n) {
    // Allow 32 extra rows per column for padding and alignment.
    return static_cast<int64_t>(n) * (n + width + 64) / 2;
  }

  static constexpr bool needs_extension(int n) {
    return capacity(n) > 24 * 1024 * 1024 / static_cast<int64_t>(sizeof(float));
  }

  bool prepare(int n, const double* A, double norm, bool prefer_packed,
               EigencoreWorkspace& workspace, bool extended = false) {
    // The space for 32 extra rows per column covers either the ordinary
    // stride (at most 31), or up to 63 floats of initial alignment and
    // 63 zero rows in the last partial panel only (at most 127 columns).
    aligned = krylov::arm_accelerate();
    const bool linux_serial = krylov::linux_arm_serial();
    fused = linux_serial || krylov::products() == krylov::Products::arm_openblas ||
            krylov::arm_reference();
    const int minimum = prefer_packed && linux_serial ? 512 :
                        prefer_packed && (aligned || fused) ? 768 : 1024;
    // At 4096 rows the padded triangle occupies at most 33.5 MiB.
    if (n < minimum || n > 4096 ||
        (needs_extension(n) && !(prefer_packed && extended))) return false;
    gemv = krylov::single_product();
    if (!gemv && !krylov::arm_reference()) return false;
    const int m = fused ? (n + group - 1) / group * group : n;
    // With full diagonal squares the fused layout holds m/group groups
    // of heights group, 2*group, ..., m. Its size never exceeds capacity(n).
    const int64_t size = fused ? static_cast<int64_t>(m) * (m + group) / 2 : capacity(n);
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
      paired(n, data.get(), x.data(), y.data());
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

  // Pack two adjacent groups of four columns together. At every height
  // the two 4-by-4 squares share a fetch of x and an update of y. The
  // diagonal still has two full squares with one square between them.
  void pack_fused(int n, const double* A, double inv) {
    float* dst = data.get();
    auto square = [&](int i, int j, int rows, int cols) {
      for (int c = 0; c < cols; ++c) {
        const double* col = A + static_cast<size_t>(j + c) * n + i;
        for (int k = 0; k < rows; ++k)
          dst[c * group + k] = static_cast<float>(col[k] * inv);
      }
      dst += group * group;
    };
    for (int j = 0; j < n; j += 2 * group) {
      const int left = std::min(group, n - j);
      const int right = std::min(group, n - j - left);
      if (right < group) {
        // Only the last pair needs padding. It can be a single group.
        const int count = j + group + (right ? j + 2 * group : 0);
        std::fill_n(dst, count * group, 0.f);
      }
      for (int i = 0; i < j; i += group) {
        square(i, j, group, left);
        if (right) square(i, j + group, group, right);
      }
      square(j, j, left, left);
      if (right) {
        square(j, j + group, group, right);
        square(j + group, j + group, right, right);
      }
    }
  }

  static_assert(group == 4, "One vector per column of a square");
#ifdef EIGENCORE_PANEL_NEON
  using Four = float32x4_t;
  static Four load(const float* p) { return vld1q_f32(p); }
  static void store(float* p, Four x) { vst1q_f32(p, x); }
#else
  using Four = std::array<float, group>;
  static Four load(const float* p) { return {p[0], p[1], p[2], p[3]}; }
  static void store(float* p, Four x) { std::copy_n(x.begin(), group, p); }
#endif

  struct Columns {
    Four weights;
    // Named accumulators keep all four dot products in registers.
    Four a{}, b{}, c{}, d{};

    // Accumulate the four transpose products and update the same four
    // output rows in column order. No horizontal reduction occurs here.
    Four update(const float* block, Four u, Four dst) {
      const auto p = load(block), q = load(block + 4);
      const auto r = load(block + 8), s = load(block + 12);
#ifdef EIGENCORE_PANEL_NEON
      a = vfmaq_f32(a, p, u);
      b = vfmaq_f32(b, q, u);
      c = vfmaq_f32(c, r, u);
      d = vfmaq_f32(d, s, u);
      dst = vfmaq_laneq_f32(dst, p, weights, 0);
      dst = vfmaq_laneq_f32(dst, q, weights, 1);
      dst = vfmaq_laneq_f32(dst, r, weights, 2);
      dst = vfmaq_laneq_f32(dst, s, weights, 3);
#else
      for (int k = 0; k < group; ++k) {
        a[k] += p[k] * u[k]; dst[k] += p[k] * weights[0];
        b[k] += q[k] * u[k]; dst[k] += q[k] * weights[1];
        c[k] += r[k] * u[k]; dst[k] += r[k] * weights[2];
        d[k] += s[k] * u[k]; dst[k] += s[k] * weights[3];
      }
#endif
      return dst;
    }

    void diagonal(const float* block, float* out) const {
      const Four sums[group] = {a, b, c, d};
      for (int j = 0; j < group; ++j) {
        float dot = 0;
        for (int k = 0; k < group; ++k) dot += sums[j][k];
        // Match the existing diagonal reduction on each provider.
        // The Linux vector multiply rounds before the horizontal sum.
#if defined(EIGENCORE_LINUX_NEON)
        const auto products = vmulq_f32(weights, load(block + j * group));
        for (int k = 0; k < group; ++k) dot += products[k];
#elif defined(EIGENCORE_PANEL_NEON)
        for (int k = 0; k < group; ++k)
          dot = std::fma(weights[k], block[j * group + k], dot);
#else
        for (int k = 0; k < group; ++k) dot += weights[k] * block[j * group + k];
#endif
        out[j] = dot;
      }
    }
  };

  static void paired(int n, const float* __restrict__ src,
                     const float* __restrict__ x, float* __restrict__ y) {
    constexpr int tile = group * group;
    int j = 0;
    for (; j + group < n; j += 2 * group) {
      Columns left{load(x + j)}, right{load(x + j + group)};
      for (int i = 0; i < j; i += group) {
        const auto u = load(x + i);
        const auto mid = left.update(src, u, load(y + i));
        store(y + i, right.update(src + tile, u, mid));
        src += 2 * tile;
      }
      // Complete the left diagonal before applying the cross term.
      left.diagonal(src, y + j);
      store(y + j, right.update(src + tile, left.weights, load(y + j)));
      right.diagonal(src + 2 * tile, y + j + group);
      src += 3 * tile;
    }
    if (j < n) {
      Columns last{load(x + j)};
      for (int i = 0; i < j; i += group) {
        store(y + i, last.update(src, load(x + i), load(y + i)));
        src += tile;
      }
      last.diagonal(src, y + j);
    }
  }
};

#undef EIGENCORE_PANEL_NEON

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

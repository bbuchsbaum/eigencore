#ifndef EIGENCORE_LANCZOS_PANELS_H
#define EIGENCORE_LANCZOS_PANELS_H

#include <algorithm>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>
#include <R_ext/BLAS.h>
#if defined(__APPLE__) || defined(__linux__)
#include <dlfcn.h>
#endif

namespace lanczos_edge {

// R's BLAS interface guarantees DGEMV, not SGEMV. Only use the optional
// routine when both resolve to the very same loaded library. In particular,
// do not pair a reference BLAS with a vendor BLAS loaded by another package.
using Sgemv = void (*)(const char*, const int*, const int*, const float*, const float*,
                       const int*, const float*, const int*, const float*, float*,
                       const int* FCLEN);

inline Sgemv single_product() {
#if (defined(__APPLE__) || defined(__linux__)) && !defined(EIGENCORE_REFERENCE_BLAS)
  static const Sgemv product = []() -> Sgemv {
    Dl_info dbl{}, sgl{};
    void* entry = dlsym(RTLD_DEFAULT, "sgemv_");
    if (entry && dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &dbl) &&
        dladdr(entry, &sgl) && dbl.dli_fbase == sgl.dli_fbase) {
      return reinterpret_cast<Sgemv>(entry);
    }
    return nullptr;
  }();
  return product;
#else
  return nullptr;
#endif
}

// The packed triangle is only a search operator. The residual, Rayleigh
// quotient, complement and any factorization always use the original A.
struct Panels {
  static constexpr int width = 128;
  std::unique_ptr<float[]> data;
  std::vector<float> x, y;
  double scale = 1;
  Sgemv gemv = nullptr;

  static int stride(int h) {
    int ld = (h + 15) & ~15;
    if (ld % 256 == 0) ld += 16;
    return ld;
  }

  bool prepare(int n, const double* A, double norm, EigencoreWorkspace& workspace) {
    // Each full panel keeps its diagonal square and up to 31 pad rows.
    const int64_t count = static_cast<int64_t>(n) * (n + width + 64) / 2;
    if (n < 1024 || count > 24 * 1024 * 1024 / static_cast<int64_t>(sizeof(float)))
      return false;
    gemv = single_product();
    if (!gemv) return false;
    data.reset(new (std::nothrow) float[static_cast<size_t>(count)]);
    if (!data) return false;
    ++workspace.allocation_count;
    workspace.bytes_allocated += count * sizeof(float);
    x.resize(n);
    y.resize(n);
    // Scale by a power of two near the largest column norm, keeping the
    // cast in range without a change to the relative spacing of the entries.
    scale = std::scalbn(1., std::ilogb(norm));
    const double inv = 1 / scale;
    float* dst = data.get();
    for (int j = 0; j < n; j += width) {
      const int h = j + std::min(width, n - j), ld = stride(h);
      for (int c = j; c < h; ++c) {
        const double* col = A + static_cast<size_t>(c) * n;
        for (int i = 0; i < h; ++i) dst[i] = static_cast<float>(col[i] * inv);
        dst += ld;
      }
    }
    return true;
  }

  void apply(int n, const double* v, double* av) {
    for (int i = 0; i < n; ++i) x[i] = static_cast<float>(v[i]);
    const float* part = data.get();
    const int inc = 1;
    const float one = 1, zero = 0;
    const char trans = 'T', normal = 'N';
    for (int j = 0; j < n; j += width) {
      const int b = std::min(width, n - j), h = j + b, ld = stride(h);
      gemv(&trans, &h, &b, &one, part, &ld, x.data(), &inc, &zero, y.data() + j,
           &inc FCONE);
      if (j)
        gemv(&normal, &j, &b, &one, part, &ld, x.data() + j, &inc, &one, y.data(),
             &inc FCONE);
      part += ld * b;
    }
    for (int i = 0; i < n; ++i) av[i] = scale * static_cast<double>(y[i]);
  }
};

}  // namespace lanczos_edge
#endif

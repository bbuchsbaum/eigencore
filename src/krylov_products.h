#ifndef EIGENCORE_KRYLOV_PRODUCTS_H
#define EIGENCORE_KRYLOV_PRODUCTS_H

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <R_ext/BLAS.h>
#if defined(__APPLE__) || defined(__linux__)
#include <dlfcn.h>
#endif

#if defined(__linux__) && defined(__aarch64__) && defined(__ARM_NEON) && __has_include(<arm_neon.h>)
#include <arm_neon.h>
#include <R_ext/Lapack.h>
#define EIGENCORE_LINUX_NEON 1
#endif

// Real, column-major Krylov work arrays with unit strides and disjoint
// outputs. Keep the ordinary BLAS calls for other shapes and providers.
namespace krylov {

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

// The packed search and the guarded factor share this Linux policy.
// BLAS and LAPACK may be separate libraries. Verify the BLAS products
// as a group and the OpenBLAS counter against DPOTRF. Cache only the
// binding, since a caller can change the thread count between solves.
inline bool linux_arm_serial() {
#if defined(EIGENCORE_LINUX_NEON) && !defined(__FAST_MATH__) && !defined(EIGENCORE_REFERENCE_BLAS)
  using ThreadCount = int (*)(void);
  static const ThreadCount threads = []() -> ThreadCount {
    void* get = dlsym(RTLD_DEFAULT, "openblas_get_num_threads");
    Dl_info count{}, lapack{}, mv{}, mm{}, sym{};
    if (!get || !dladdr(get, &count) ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dpotrf)), &lapack) ||
        count.dli_fbase != lapack.dli_fbase ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &mv) ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &mm) ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dsymv)), &sym) ||
        mv.dli_fbase != mm.dli_fbase || mv.dli_fbase != sym.dli_fbase) return nullptr;
    return reinterpret_cast<ThreadCount>(get);
  }();
  return threads && single_product() && threads() == 1;
#else
  return false;
#endif
}

// Select Apple silicon layouts only when both package bindings resolve
// to Accelerate. A process can have more than one BLAS loaded.
inline bool arm_accelerate() {
#if defined(__APPLE__) && defined(__aarch64__) && !defined(EIGENCORE_REFERENCE_BLAS)
  static const bool available = []() {
    Dl_info mv{}, mm{};
    return dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &mv) &&
           dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &mm) &&
           mv.dli_fbase == mm.dli_fbase && mv.dli_fname &&
           std::strstr(mv.dli_fname, "/Accelerate.framework/");
  }();
  return available;
#else
  return false;
#endif
}

inline int packed_stride(int h) {
  int ld = (h + 15) & ~15;
  if (ld % 256 == 0) ld += 16;
  return ld;
}

enum class Products { blas, reference, arm_openblas, intel_accelerate };

inline Products products() {
#if defined(EIGENCORE_REFERENCE_BLAS)
  return Products::reference;
#elif defined(__APPLE__)
  // R and the package can bind the same routine to different libraries.
  // Inspect the package's actual binding once, without opening a library,
  // changing global BLAS settings or timing the user's first solve.
  static const Products selected = []() {
    Dl_info info{};
    if (dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &info) &&
        info.dli_fname != nullptr) {
      const char* slash = std::strrchr(info.dli_fname, '/');
      const char* file = slash ? slash + 1 : info.dli_fname;
      if (std::strcmp(file, "libRblas.0.dylib") == 0) return Products::reference;
#if defined(__aarch64__)
      if (std::strncmp(file, "libopenblas", 11) == 0) return Products::arm_openblas;
#elif defined(__x86_64__)
      if (std::strcmp(file, "libBLAS.dylib") == 0 &&
          std::strstr(info.dli_fname, "/Accelerate.framework/") != nullptr) {
        return Products::intel_accelerate;
      }
#endif
    }
    return Products::blas;
  }();
  return selected;
#else
  return Products::blas;
#endif
}

// The reference BLAS shipped with arm64 R can lack SGEMV. The local
// single-precision search and correction need no optional BLAS symbols.
inline bool arm_reference() {
#if defined(__APPLE__) && defined(__aarch64__) && !defined(EIGENCORE_REFERENCE_BLAS)
  return products() == Products::reference;
#else
  return false;
#endif
}

inline bool use_local_vectors(int n) {
  return n >= 64 && (products() == Products::reference || products() == Products::arm_openblas);
}

// Form several dot products together. Independent partial sums let the
// compiler vectorize without reassociating arbitrary floating point code.
template<int Cols, int Rows>
inline void dots(int n, const double* A, const double* x, double* out) {
  double sums[Cols][Rows] = {};
  int i = 0;
  for (; i <= n - Rows; i += Rows) {
    for (int j = 0; j < Cols; ++j) {
      const double* col = A + static_cast<int64_t>(j) * n + i;
      for (int r = 0; r < Rows; ++r) sums[j][r] += col[r] * x[i + r];
    }
  }
  for (int j = 0; j < Cols; ++j) {
    const double* col = A + static_cast<int64_t>(j) * n;
    double s = 0.0;
    for (double v : sums[j]) s += v;
    for (int r = i; r < n; ++r) s += col[r] * x[r];
    out[j] = s;
  }
}

inline double dot(int n, const double* x, const double* y) {
  if (n >= 64 && products() == Products::reference) {
    double ans;
    dots<1, 12>(n, x, y, &ans);
    return ans;
  }
  const int inc = 1;
  return F77_CALL(ddot)(&n, x, &inc, y, &inc);
}

// out = V' x, where V has n rows and cols columns.
inline void local_project(int n, int cols, const double* V, const double* x, double* out) {
  int j = 0;
  for (; j <= cols - 6; j += 6) {
    dots<6, 8>(n, V + static_cast<int64_t>(j) * n, x, out + j);
  }
  for (; j < cols; ++j) dots<1, 12>(n, V + static_cast<int64_t>(j) * n, x, out + j);
}

inline void project(int n, int cols, const double* V, const double* x, double* out) {
  if (use_local_vectors(n)) return local_project(n, cols, V, x, out);
  const char trans = 'T';
  const int inc = 1;
  const double one = 1.0, zero = 0.0;
  F77_CALL(dgemv)(&trans, &n, &cols, &one, V, &n, x, &inc, &zero, out, &inc FCONE);
}

// For a short scalar projection, Accelerate can change the summation
// order of both GEMV and single-column GEMM with the alignment of y.
// Apply the precomputed coefficients in a fixed order in both recurrences.
inline bool subtract_short(int n, int cols, const double* V,
                           const double* coeff, double* y) {
  if (n > 1024) return false;
  for (int j = 0; j < cols; ++j) {
    const double* v = V + static_cast<int64_t>(j) * n;
    const double c = coeff[j];
    for (int i = 0; i < n; ++i) y[i] -= v[i] * c;
  }
  return true;
}

// y += alpha V x. Update each slice of y with eight columns per pass.
inline void local_add(int n, int cols, double alpha, const double* V,
                      const double* x, double* y) {
  int j = 0;
  for (; j <= cols - 8; j += 8) {
    double a[8];
    const double* col[8];
    for (int k = 0; k < 8; ++k) {
      a[k] = alpha * x[j + k];
      col[k] = V + static_cast<int64_t>(j + k) * n;
    }
    int i = 0;
    for (; i <= n - 4; i += 4) {
      double w[4];
      for (int r = 0; r < 4; ++r) w[r] = y[i + r];
      for (int k = 0; k < 8; ++k) {
        for (int r = 0; r < 4; ++r) w[r] += col[k][i + r] * a[k];
      }
      for (int r = 0; r < 4; ++r) y[i + r] = w[r];
    }
    for (; i < n; ++i) {
      for (int k = 0; k < 8; ++k) y[i] += col[k][i] * a[k];
    }
  }
  for (; j < cols; ++j) {
    const double a = alpha * x[j];
    const double* col = V + static_cast<int64_t>(j) * n;
    for (int i = 0; i < n; ++i) y[i] += a * col[i];
  }
}

inline void add(int n, int cols, double alpha, const double* V,
                const double* x, double* y) {
  if (use_local_vectors(n)) return local_add(n, cols, alpha, V, x, y);
  const char trans = 'N';
  const int inc = 1;
  const double one = 1.0;
  F77_CALL(dgemv)(&trans, &n, &cols, &alpha, V, &n, x, &inc, &one, y, &inc FCONE);
}

// On Intel Accelerate, keep each part of a large basis hot between the
// transposed and ordinary products. Use panels of about 8 MiB once the
// basis reaches 16 MiB and each column is at least 256 KiB.
inline int projection_width(int n, int cols) {
  if (n >= 32768 && static_cast<int64_t>(n) * cols >= 2 * 1024 * 1024 &&
      products() == Products::intel_accelerate) {
    return std::max(8, (1024 * 1024 / n / 8) * 8);
  }
  return cols;
}

// One classical Gram-Schmidt pass, x -= V (V' x). For a panelled pass
// every dot product must see the original x, including in later panels.
// The caller can use the next unfilled basis column for that copy.
inline void subtract_projection(int n, int cols, const double* V, double* x,
                                double* coeff, double* scratch, int width) {
  if (!scratch || width <= 0 || width >= cols) {
    project(n, cols, V, x, coeff);
    add(n, cols, -1.0, V, coeff, x);
    return;
  }
  std::copy_n(x, n, scratch);
  for (int j = 0; j < cols;) {
    const int count = std::min(width, cols - j);
    const double* panel = V + static_cast<int64_t>(j) * n;
    project(n, count, panel, scratch, coeff + j);
    add(n, count, -1.0, panel, coeff + j, x);
    j += count;
  }
}

// out = V' W. OpenBLAS keeps its matrix-matrix kernel.
inline void gram(int n, int rows, int cols, const double* V,
                 const double* W, double* out) {
  if (n >= 128 && products() == Products::reference) {
    for (int64_t j = 0; j < cols; ++j) project(n, rows, V, W + j * n, out + j * rows);
    return;
  }
  const char t = 'T', nt = 'N';
  const double one = 1.0, zero = 0.0;
  F77_CALL(dgemm)(&t, &nt, &rows, &cols, &n, &one, V, &n, W, &n,
                  &zero, out, &rows FCONE FCONE);
}

// out = V S for a tall n by width basis and cols selected Ritz vectors.
// Reuse six basis entries across four output columns without packing V.
inline void combine(int n, int width, int cols, const double* V,
                    const double* S, double* out) {
  if (n < 128 || products() != Products::reference) {
    const char nt = 'N';
    const double one = 1.0, zero = 0.0;
    F77_CALL(dgemm)(&nt, &nt, &n, &cols, &width, &one, V, &n, S, &width,
                    &zero, out, &n FCONE FCONE);
    return;
  }
  // Keep one strip of V in cache until all its output columns are done.
  const int full = cols - cols % 4;
  int i = 0;
  for (; i <= n - 6; i += 6) {
    for (int j = 0; j < full; j += 4) {
      double w[4][6] = {};
      for (int p = 0; p < width; ++p) {
        const double* v = V + static_cast<int64_t>(p) * n + i;
        for (int c = 0; c < 4; ++c) {
          const double a = S[static_cast<int64_t>(j + c) * width + p];
          for (int r = 0; r < 6; ++r) w[c][r] += v[r] * a;
        }
      }
      for (int c = 0; c < 4; ++c) {
        std::copy_n(w[c], 6, out + static_cast<int64_t>(j + c) * n + i);
      }
    }
  }
  for (; i < n; ++i) {
    for (int j = 0; j < full; ++j) {
      double sum = 0.0;
      const double* s = S + static_cast<int64_t>(j) * width;
      for (int64_t p = 0; p < width; ++p) sum += V[p * n + i] * s[p];
      out[static_cast<int64_t>(j) * n + i] = sum;
    }
  }
  for (int j = full; j < cols; ++j) {
    double* y = out + static_cast<int64_t>(j) * n;
    std::fill_n(y, n, 0.0);
    add(n, width, 1.0, V, S + static_cast<int64_t>(j) * width, y);
  }
}

// For an exactly symmetric matrix, use each off-diagonal rectangle twice
// in one pass. Earlier panels have already initialized the prefix of y.
inline void symmetric(int n, const double* A, const double* x, double* y) {
#if defined(__x86_64__) || defined(_M_X64)
  // Keep fewer columns live on x86-64. Wide panels are particularly
  // costly when column starts map to the same cache sets.
  constexpr int width = 6;
#else
  constexpr int width = 10;
#endif
  static_assert(width % 2 == 0, "Panels must contain whole row pairs");
  int j = 0;
  for (; j <= n - width; j += width) {
    const double* col[width];
    double s[width][2] = {};
    double weight[width];
    for (int c = 0; c < width; ++c) {
      col[c] = A + static_cast<int64_t>(j + c) * n;
      weight[c] = x[j + c];
    }
    // An even panel width leaves whole row pairs above the diagonal.
    // Separate even and odd columns to shorten the sum for each output.
    for (int i = 0; i < j; i += 2) {
      double u[2], even[2], odd[2] = {};
      for (int r = 0; r < 2; ++r) {
        u[r] = x[i + r];
        even[r] = y[i + r];
      }
      for (int c = 0; c < width; ++c) {
        for (int r = 0; r < 2; ++r) {
          const double a = col[c][i + r];
          s[c][r] += a * u[r];
          if (c % 2) odd[r] += a * weight[c];
          else even[r] += a * weight[c];
        }
      }
      for (int r = 0; r < 2; ++r) y[i + r] = even[r] + odd[r];
    }
    for (int c = 0; c < width; ++c) {
      double value = 0.0;
      for (double v : s[c]) value += v;
      for (int h = j; h < j + width; ++h) value += col[c][h] * x[h];
      y[j + c] = value;
    }
  }
  for (; j < n; ++j) {
    const double* col = A + static_cast<int64_t>(j) * n;
    double value = col[j] * x[j];
    for (int i = 0; i < j; ++i) {
      value += col[i] * x[i];
      y[i] += col[i] * x[j];
    }
    y[j] = value;
  }
}

}  // namespace krylov
#endif

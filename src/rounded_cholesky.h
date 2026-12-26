#ifndef EIGENCORE_ROUNDED_CHOLESKY_H
#define EIGENCORE_ROUNDED_CHOLESKY_H

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cfloat>
#include "krylov_products.h"
#include "guarded_cholesky.h"
#ifdef EIGENCORE_GUARDED_NEON
#include <R_ext/Lapack.h>
#endif

// Test a slightly smaller triangle in single precision. Accept its factor
// only if the measured backward error fits inside the diagonal subtraction.
// The original double triangle is still the fallback for either end.
namespace rounded_cholesky {

constexpr int strip = 128;

struct Kernels {
  using Potrf = void (*)(const char*, const int*, float*, const int*, int*);
  using Trsm = void (*)(const char*, const char*, const char*, const char*, const int*,
                        const int*, const float*, const float*, const int*, float*,
                        const int* FCLEN FCLEN FCLEN FCLEN);
  using Gemm = void (*)(const char*, const char*, const int*, const int*, const int*,
                        const float*, const float*, const int*, const float*, const int*,
                        const float*, float*, const int* FCLEN FCLEN);
  Potrf potrf;
  Trsm trsm;
  Gemm gemm;
  bool packed = false;

  int scratch_width() const { return packed ? guarded_cholesky::width : strip; }
};

// R does not guarantee single-precision BLAS/LAPACK. Require the same
// loaded BLAS for every BLAS product. OpenBLAS and R's reference BLAS
// use a local factorization. On Accelerate use Apple's LP64 LAPACK
// interface. Never load a library or modify its thread settings.
inline const Kernels* available(int n, double norm, double tol) {
#if ((defined(__APPLE__) && defined(__aarch64__)) || defined(EIGENCORE_GUARDED_NEON)) && \
    !defined(__FAST_MATH__) && !defined(EIGENCORE_REFERENCE_BLAS)
  if (n < 512 || n > 3072 || !(norm >= 1e-6 && norm <= 1e6) ||
      !(tol >= 1e-10 && tol <= 1e-6) || std::fegetround() != FE_TONEAREST ||
      (!krylov::single_product() && !krylov::arm_reference())) return nullptr;
#ifdef EIGENCORE_GUARDED_NEON
  // The local factor replaces DPOTRF. Check the thread count on that
  // library, which can be distinct from the BLAS on Linux. Cache only
  // the binding. The user can change the thread count between solves.
  using ThreadCount = int (*)(void);
  static const ThreadCount threads = []() -> ThreadCount {
    void* get = dlsym(RTLD_DEFAULT, "openblas_get_num_threads");
    Dl_info count{}, lapack{}, mv{}, mm{};
    if (!get || !dladdr(get, &count) ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dpotrf)), &lapack) ||
        count.dli_fbase != lapack.dli_fbase ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &mv) ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &mm) ||
        mv.dli_fbase != mm.dli_fbase) return nullptr;
    return reinterpret_cast<ThreadCount>(get);
  }();
  static const Kernels packed{nullptr, nullptr, nullptr, true};
  return threads && threads() == 1 ? &packed : nullptr;
#else
  static const Kernels kernels = []() -> Kernels {
    if (krylov::products() == krylov::Products::arm_openblas || krylov::arm_reference()) {
      Dl_info mv{}, mm{};
      if (dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &mv) &&
          dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &mm) &&
          mv.dli_fbase == mm.dli_fbase) return {nullptr, nullptr, nullptr, true};
      return {};
    }
    if (!krylov::arm_accelerate()) return {};
    void* diag = dlsym(RTLD_DEFAULT, "spotrf$NEWLAPACK");
    void* solve = dlsym(RTLD_DEFAULT, "strsm_");
    void* product = dlsym(RTLD_DEFAULT, "sgemm_");
    Dl_info dp{}, sp{}, mm{}, tr{};
    if (!diag || !solve || !product ||
        !dladdr(diag, &sp) || !sp.dli_fname ||
        !std::strstr(sp.dli_fname, "/Accelerate.framework/") ||
        !dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemv)), &dp) ||
        !dladdr(solve, &tr) || !dladdr(product, &mm) ||
        dp.dli_fbase != tr.dli_fbase || dp.dli_fbase != mm.dli_fbase) return {};
    return {reinterpret_cast<Kernels::Potrf>(diag), reinterpret_cast<Kernels::Trsm>(solve),
            reinterpret_cast<Kernels::Gemm>(product)};
  }();
  return kernels.packed || kernels.potrf ? &kernels : nullptr;
#endif
#else
  return nullptr;
#endif
}

// Charge a dot product or triangular factor of at most w columns, one
// separate subtraction per block, the initial cast and guard digits for
// divisions. See docs/guarded-cholesky.md for the backward argument.
inline double coefficient(int n, int w) {
  return 1.02 * (w + (n + w - 1) / w + 4) * (.5 * FLT_EPSILON);
}

// This is a cost decision only. Use the spread to predict how much
// rounding the off-diagonal entries may contribute. A smaller block
// usually admits a smaller allowance at the cost of more updates.
inline int choose_width(const Kernels& lib, int n, double scale, double spread,
                        double gap, double& guard) {
  const double ratio = spread / scale;
  if (lib.packed) {
    constexpr int w = guarded_cholesky::width;
    // The packed update has column-specific error weights. Predict a
    // typical column in an early panel, where a column has more entries.
    const double steps = .75 * w + .375 * ((n + w - 1) / w) + 4;
    const double estimate = scale * (n / 24. + .5 * ratio * ratio);
    guard = 1.02 * steps * (.5 * FLT_EPSILON) * estimate;
    return guard > 0 && guard < .08 * scale && 1.5 * guard <= gap ? w : 0;
  }
  const double estimate = scale * (.025 * n + .75 * ratio * ratio);
  for (int w : {128, 96}) {
    const double amount = coefficient(n, w) * estimate;
    if (amount > 0 && amount < .08 * scale && 2 * amount <= gap) {
      guard = amount;
      return w;
    }
  }
  return 0;
}

// Build sign*A - shift*I + bump*x*x' - guard*I. Round the diagonal only
// after forming it in double, so the allowance is not lost to cancellation.
inline void form(int n, const double* A, const double* x, double sign, double shift,
                 double bump, double guard, float* H, int ld) {
  for (int j = 0; j < n; ++j) {
    const double* src = A + j * n;
    float* dst = H + j * ld;
    const double weight = x ? bump * x[j] : 0.;
    if (x) {
      for (int i = j + 1; i < n; ++i) dst[i] = static_cast<float>(sign * src[i] + weight * x[i]);
    } else {
      for (int i = j + 1; i < n; ++i) dst[i] = static_cast<float>(sign * src[i]);
    }
    const double diagonal = sign * src[j] + (x ? weight * x[j] : 0.);
    dst[j] = static_cast<float>((diagonal - shift) - guard);
  }
}

// Keep each panel product separate from the running triangle. A GEMM
// with beta = 1 could round an earlier contribution once per inner step.
inline bool factor(const Kernels& lib, int n, int width, float* H, int ld, float* work) {
  if (lib.packed)
    return width == guarded_cholesky::width && guarded_cholesky::factor(n, H, ld, work);
  const char lower = 'L', right = 'R', trans = 'T', normal = 'N';
  const float one = 1.f, zero = 0.f;
  for (int j = 0; j < n; j += width) {
    eigencore_check_interrupt();
    float* diag = H + j * (ld + 1);
    const int w = std::min(width, n - j), h = n - j - w;
    int info = 0;
    lib.potrf(&lower, &w, diag, &ld, &info);
    if (info) return false;
    if (!h) break;
    float* panel = diag + w;
    lib.trsm(&right, &lower, &trans, &normal, &h, &w, &one, diag, &ld,
             panel, &ld FCONE FCONE FCONE FCONE);
    for (int k = 0; k < h; k += strip) {
      const int rows = h - k, cols = std::min(rows, strip);
      lib.gemm(&normal, &trans, &rows, &cols, &w, &one, panel + k, &ld,
               panel + k, &ld, &zero, work, &ld FCONE FCONE);
      float* dst = diag + (w + k) * (ld + 1);
      for (int c = 0; c < cols; ++c)
        for (int r = c; r < rows; ++r) dst[c * ld + r] -= work[c * ld + r];
    }
  }
  return true;
}

// Bound each absolute error row by multiplying weighted absolute column
// sums back into the rows. Keep the factor norm and all sums in
// double. Reject nonfinite factors, very small pivots and extreme scales.
inline bool inspect(int n, int width, const float* H, int ld, double* sums,
                    double& norm2, double& bound) {
  const bool packed = width == guarded_cholesky::width;
  norm2 = 0.;
  std::fill_n(sums, n, 0.);
  for (int j = 0; j < n; ++j) {
    const float* col = H + j * ld;
    if (!(col[j] > 1e-12f)) return false;
    double parts[8] = {}, squares[8] = {};
    int i = j;
    for (; i <= n - 8; i += 8) {
      for (int k = 0; k < 8; ++k) {
        const double x = std::abs(col[i + k]);
        parts[k] += x;
        squares[k] += x * x;
      }
    }
    for (; i < n; ++i) {
      const double x = std::abs(col[i]);
      parts[0] += x;
      squares[0] += x * x;
    }
    double weight = 0.;
    for (double x : parts) weight += x;
    if (!(weight < 1e8)) return false;
    if (packed) {
      // An earlier dot uses the suffix of the panel. A diagonal
      // equation or triangular solve uses the prefix. Expansion back
      // to the input also crosses j / width block subtractions.
      const int t = j % width;
      weight *= j / width + std::max(t, width - t) + 4;
    }
    for (double x : squares) norm2 += x;
    for (int r = j; r < n; ++r) sums[r] += weight * std::abs(col[r]);
  }
  const double coeff = packed ? 1.02 * (.5 * FLT_EPSILON) : coefficient(n, width);
  bound = coeff * *std::max_element(sums, sums + n) + 1e-20;
  return true;
}

}  // namespace rounded_cholesky
#endif

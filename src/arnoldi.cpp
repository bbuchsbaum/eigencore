#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>
#include "eigencore_common.h"
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include "eigencore_lapack_compat.h"
#include "native_operators.h"
#include "real_norm.h"
#include "krylov_products.h"
#include "krylov_sparse.h"
#include "arnoldi_schur.h"

static Rcomplex complex_conj(Rcomplex z) {
  Rcomplex out;
  out.r = z.r;
  out.i = -z.i;
  return out;
}

// ---------------------------------------------------------------------------
// Shared Krylov helpers
// ---------------------------------------------------------------------------

// Breakdown threshold factor: a new Arnoldi direction is treated as lying in
// the current Krylov space when its norm after orthogonalization falls below
// this multiple of eps times the running ||A v_j|| scale. The test is relative
// so it behaves the same for A, 1e-12 * A and 1e12 * A.
static const double kArnoldiBreakdownFactor = 100.0;

// Euclidean norm: unscaled sum of squares with four accumulators (fast path);
// falls back to the overflow/underflow-safe dnrm2 when the sum leaves the
// comfortable floating-point range, so huge or tiny scalings stay exact.
static inline double arnoldi_norm2(int n, const double* x) {
  double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
  int i = 0;
  for (; i + 4 <= n; i += 4) {
    s0 += x[i] * x[i];
    s1 += x[i + 1] * x[i + 1];
    s2 += x[i + 2] * x[i + 2];
    s3 += x[i + 3] * x[i + 3];
  }
  for (; i < n; ++i) {
    s0 += x[i] * x[i];
  }
  const double sum = (s0 + s1) + (s2 + s3);
  if (sum > 1e-280 && sum < 1e280) {
    return std::sqrt(sum);
  }
  if (sum != sum) {
    return sum;
  }
  const int inc = 1;
  return F77_CALL(dnrm2)(&n, x, &inc);
}

// Keep the blocked OpenBLAS path for tall, narrow panels. On Apple
// platforms the shared kernels also dispatch for reference BLAS.
static inline bool arnoldi_shared_products(int n) {
#if defined(__APPLE__)
  return n >= 128;
#else
  return krylov::use_local_vectors(n);
#endif
}

static void arnoldi_gemv_t(int n, int cols, const double* __restrict__ V,
                           const double* __restrict__ w, double* __restrict__ out) {
  if (arnoldi_shared_products(n)) return krylov::project(n, cols, V, w, out);
  int c = 0;
  for (; c + 4 <= cols; c += 4) {
    const double* __restrict__ v0 = V + static_cast<int64_t>(c) * n;
    const double* __restrict__ v1 = v0 + n;
    const double* __restrict__ v2 = v1 + n;
    const double* __restrict__ v3 = v2 + n;
    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
    double b0 = 0.0, b1 = 0.0, b2 = 0.0, b3 = 0.0;
    int i = 0;
    for (; i + 2 <= n; i += 2) {
      const double x0 = w[i];
      const double x1 = w[i + 1];
      a0 += v0[i] * x0; b0 += v0[i + 1] * x1;
      a1 += v1[i] * x0; b1 += v1[i + 1] * x1;
      a2 += v2[i] * x0; b2 += v2[i + 1] * x1;
      a3 += v3[i] * x0; b3 += v3[i + 1] * x1;
    }
    for (; i < n; ++i) {
      a0 += v0[i] * w[i];
      a1 += v1[i] * w[i];
      a2 += v2[i] * w[i];
      a3 += v3[i] * w[i];
    }
    out[c] = a0 + b0;
    out[c + 1] = a1 + b1;
    out[c + 2] = a2 + b2;
    out[c + 3] = a3 + b3;
  }
  for (; c < cols; ++c) {
    const double* __restrict__ v0 = V + static_cast<int64_t>(c) * n;
    double a0 = 0.0, b0 = 0.0, c0 = 0.0, d0 = 0.0;
    int i = 0;
    for (; i + 4 <= n; i += 4) {
      a0 += v0[i] * w[i];
      b0 += v0[i + 1] * w[i + 1];
      c0 += v0[i + 2] * w[i + 2];
      d0 += v0[i + 3] * w[i + 3];
    }
    for (; i < n; ++i) {
      a0 += v0[i] * w[i];
    }
    out[c] = (a0 + b0) + (c0 + d0);
  }
}

static void arnoldi_gemv_n_sub(int n, int cols, const double* __restrict__ V,
                               const double* __restrict__ h, double* __restrict__ w) {
  if (arnoldi_shared_products(n)) return krylov::add(n, cols, -1.0, V, h, w);
  int c = 0;
  for (; c + 4 <= cols; c += 4) {
    const double* __restrict__ v0 = V + static_cast<int64_t>(c) * n;
    const double* __restrict__ v1 = v0 + n;
    const double* __restrict__ v2 = v1 + n;
    const double* __restrict__ v3 = v2 + n;
    const double h0 = h[c], h1 = h[c + 1], h2 = h[c + 2], h3 = h[c + 3];
    for (int i = 0; i < n; ++i) {
      w[i] -= (v0[i] * h0 + v1[i] * h1) + (v2[i] * h2 + v3[i] * h3);
    }
  }
  for (; c < cols; ++c) {
    const double* __restrict__ v0 = V + static_cast<int64_t>(c) * n;
    const double h0 = h[c];
    for (int i = 0; i < n; ++i) {
      w[i] -= v0[i] * h0;
    }
  }
}

// One projection pass. For deflated Arnoldi the excluded directions
// D and the growing Krylov basis V may reside in separate arrays.
static void arnoldi_project_out(int n, int cols, const double* V,
                                double* w, double* h) {
  if (cols <= 0 || V == nullptr) return;
  arnoldi_gemv_t(n, cols, V, w, h);
  arnoldi_gemv_n_sub(n, cols, V, h, w);
}

// Classical Gram-Schmidt against the first `cols` columns of V (leading
// dimension n) with the DGKS reorthogonalization test: a second CGS pass runs
// whenever the first pass removed more than 1 - 1/sqrt(2) of ||w|| (always
// when `norm_before` is negative). Each pass is one blocked V^T w product and
// one blocked w -= V h update (see arnoldi_gemv_t / arnoldi_gemv_n_sub), not
// scalar per-column loops. Accumulated projection coefficients are written to
// coeff; tmp is scratch of length cols. On return *norm_after = ||w||.
// Returns the number of passes performed.
static int arnoldi_cgs2(int n, int cols, const double* V, double* w,
                        double* coeff, double* tmp, double norm_before,
                        double* norm_after, bool local = false,
                        const double* D = nullptr, int dcols = 0,
                        double* dcoeff = nullptr) {
  if (cols <= 0 && dcols <= 0) {
    *norm_after = (norm_before >= 0.0) ? norm_before : arnoldi_norm2(n, w);
    return 0;
  }
  auto project = [&](double* h) {
    // Include D on each pass. Projecting twice against D and then
    // twice against V can restore components along D. Normalizing a
    // nearly dependent column would amplify them at every step.
    arnoldi_project_out(n, dcols, D, w, dcoeff);
    if (local && cols > 0) {
      krylov::local_project(n, cols, V, w, h);
      krylov::local_add(n, cols, -1., V, h, w);
    } else {
      arnoldi_project_out(n, cols, V, w, h);
    }
  };
  project(coeff);
  double after = arnoldi_norm2(n, w);
  if (norm_before >= 0.0 && after > 0.7071067811865476 * norm_before) {
    *norm_after = after;
    return 1;
  }
  project(tmp);
  for (int i = 0; i < cols; ++i) {
    coeff[i] += tmp[i];
  }
  *norm_after = arnoldi_norm2(n, w);
  return 2;
}

// A long sequence of individually well-scaled CGS steps can still amplify
// old projection errors. Check a normalized direction against the entire
// prefix every eight columns and at the restart boundary. Once drift is
// measurable, use two passes on every later column, across all restarts.
struct ArnoldiOrthogonality {
  int unchecked = 0;
  bool two_passes = false;

  void observe(int n, int cols, const double* base, double* tmp,
               int added, bool boundary) {
    if (two_passes) return;
    unchecked += added;
    if (unchecked < 8 && !boundary) return;
    unchecked = 0;
    arnoldi_gemv_t(n, cols, base, base + static_cast<int64_t>(cols) * n, tmp);
    for (int i = 0; i < cols; ++i) {
      if (!(std::abs(tmp[i]) <= 48 * DBL_EPSILON)) {
        two_passes = true;
        return;
      }
    }
  }
};

// Deflation (target-completeness probe, R/completeness_nonsym.R): remove the
// components of w along the orthonormal columns of D (n x dcols) with two
// classical Gram-Schmidt passes. Arnoldi on vectors orthogonal to D with this
// projection applied after every operator product is Arnoldi on the
// compression (I - D D^T) A (I - D D^T) to the orthogonal complement of D.
static void arnoldi_deflate(int n, int dcols, const double* D, double* w,
                            double* dcoeff) {
  for (int pass = 0; pass < 2; ++pass) {
    arnoldi_project_out(n, dcols, D, w, dcoeff);
  }
}

// The complement check needs a basis of [Re X, Im X], including the
// missing half of a split conjugate pair. Match its two projections
// against B and its two against the growing basis, without copying the
// accepted prefix for every column. Test rank against the input norm.
extern "C" SEXP eigencore_arnoldi_real_basis(SEXP X_, SEXP B_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isMatrix(X_) || (!isReal(X_) && !isComplex(X_)) ||
      (B_ != R_NilValue && (!isMatrix(B_) || !isReal(B_) ||
                            nrows(B_) != nrows(X_)))) {
    error("invalid Arnoldi basis inputs");
  }
  const int n = nrows(X_), cols = ncols(X_);
  const int b = B_ == R_NilValue ? 0 : ncols(B_);
  const int64_t width = static_cast<int64_t>(cols) * (isComplex(X_) ? 2 : 1);
  if (n < 1 || width > INT_MAX || !eigencore_int_indexable(n * width) ||
      !eigencore_int_indexable(static_cast<int64_t>(n) * b)) {
    error("invalid Arnoldi basis dimensions");
  }
  const int cap = std::min(n, static_cast<int>(width));
  std::vector<double> Q(static_cast<size_t>(n) * cap);
  std::vector<double> coeff(std::max(cap, b));
  const double* B = b ? REAL(B_) : nullptr;
  int kept = 0;
  for (int j = 0; j < width && kept < cap; ++j) {
    if ((j & 31) == 0) eigencore_check_interrupt();
    double* x = Q.data() + static_cast<int64_t>(n) * kept;
    if (isComplex(X_)) {
      const Rcomplex* z = COMPLEX(X_) + static_cast<int64_t>(n) * (j % cols);
      if (j < cols) {
        for (int i = 0; i < n; ++i) x[i] = z[i].r;
      } else {
        for (int i = 0; i < n; ++i) x[i] = z[i].i;
      }
    } else {
      std::copy_n(REAL(X_) + static_cast<int64_t>(n) * j, n, x);
    }
    const double before = real_norm::vector(n, x);
    if (!std::isfinite(before) || before == 0.0) continue;
    for (int pass = 0; pass < 2; ++pass) {
      arnoldi_project_out(n, b, B, x, coeff.data());
      arnoldi_project_out(n, kept, Q.data(), x, coeff.data());
    }
    const double after = real_norm::vector(n, x);
    if (!std::isfinite(after) || after <= 1e-10 * before) continue;
    for (int i = 0; i < n; ++i) x[i] /= after;
    ++kept;
  }
  SEXP out = PROTECT(allocMatrix(REALSXP, n, kept));
  if (kept) std::copy_n(Q.data(), static_cast<size_t>(n) * kept, REAL(out));
  UNPROTECT(1);
  return out;
  EIGENCORE_ENTRY_END
}

static double arnoldi_normalize_start(int n, const double* start, double* v) {
  const double start_norm = arnoldi_norm2(n, start);
  if (!std::isfinite(start_norm) || !(start_norm > 0.0)) {
    error("native Arnoldi start vector is zero or non-finite");
  }
  for (int i = 0; i < n; ++i) {
    v[i] = start[i] / start_norm;
  }
  return start_norm;
}

// Fill v with a random direction orthonormal to the first `cols` columns of V.
// Used after an Arnoldi breakdown (an invariant subspace was found) so the
// factorization A V = V H + f e^T stays valid with a zero subdiagonal entry.
// Returns false when no such direction exists numerically (cols == n).
static bool arnoldi_random_orthonormal(int n, int cols, const double* V,
                                       double* v, double* coeff, double* tmp,
                                       const double* D = nullptr, int dcols = 0,
                                       double* dcoeff = nullptr) {
  if (cols + std::max(dcols, 0) >= n) {
    return false;
  }
  for (int attempt = 0; attempt < 3; ++attempt) {
    GetRNGstate();
    for (int i = 0; i < n; ++i) {
      v[i] = norm_rand();
    }
    PutRNGstate();
    const double before = arnoldi_norm2(n, v);
    double after = 0.0;
    arnoldi_cgs2(n, cols, V, v, coeff, tmp, -1.0, &after, false, D, dcols, dcoeff);
    if (std::isfinite(after) && after > 1e-3 * before) {
      for (int i = 0; i < n; ++i) {
        v[i] /= after;
      }
      return true;
    }
  }
  return false;
}

static void arnoldi_apply_column(void* impl, EigencoreApplyFn apply, int n,
                                 const double* x, double* y,
                                 EigencoreWorkspace* workspace,
                                 const char* context) {
  std::fill(y, y + n, 0.0);
  const int status = apply(impl, EIGENCORE_TRANSPOSE_NONE, 1, x, n,
                           1.0, 0.0, y, n, workspace);
  if (status != 0) {
    eigencore_apply_status_error(context, status);
  }
  int bad = 0;
  for (int i = 0; i < n; ++i) bad |= !std::isfinite(y[i]);
  if (bad) {
    error("%s returned a non-finite value (check input for NA/NaN/Inf)", context);
  }
}

static SEXP native_arnoldi_cycle_impl(void* impl,
                                      EigencoreApplyFn apply,
                                      int64_t n64,
                                      const double* start,
                                      int max_subspace) {
  if (n64 < 1 || max_subspace < 1) {
    error("native Arnoldi requires positive dimensions");
  }
  if (!eigencore_int_indexable(n64) || !eigencore_int_indexable(max_subspace + 1) ||
      !eigencore_int_indexable(n64 * (static_cast<int64_t>(max_subspace) + 1))) {
    error("native Arnoldi dimensions exceed LP64 BLAS/R integer range");
  }
  const int n = static_cast<int>(n64);
  const int m_budget = std::min(max_subspace, n);
  const int ldh = m_budget + 1;
  SEXP V_ = PROTECT(allocMatrix(REALSXP, n, m_budget + 1));
  SEXP H_ = PROTECT(allocMatrix(REALSXP, ldh, m_budget));
  double* V = REAL(V_);
  double* H = REAL(H_);
  std::memset(V, 0, sizeof(double) * static_cast<size_t>(n) *
              static_cast<size_t>(m_budget + 1));
  std::memset(H, 0, sizeof(double) * static_cast<size_t>(ldh) *
              static_cast<size_t>(m_budget));

  arnoldi_normalize_start(n, start, V);

  double* w = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(n), sizeof(double)));
  double* tmp = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(ldh), sizeof(double)));
  EigencoreWorkspace workspace = {0, 0, nullptr, 0};
  int iterations = 0;
  int matvecs = 0;
  int reorthogonalization_passes = 0;
  ArnoldiOrthogonality monitor;
  double scale = 0.0;

  for (int j = 0; j < m_budget; ++j) {
    eigencore_check_interrupt();
    arnoldi_apply_column(impl, apply, n, V + static_cast<int64_t>(j) * n, w,
                         &workspace, "native Arnoldi operator apply");
    ++matvecs;
    const double wnorm = arnoldi_norm2(n, w);
    scale = std::max(scale, wnorm);
    double* hcol = H + static_cast<int64_t>(j) * ldh;
    double beta = 0.0;
    reorthogonalization_passes += arnoldi_cgs2(
      n, j + 1, V, w, hcol, tmp, monitor.two_passes ? -1.0 : wnorm, &beta);

    iterations = j + 1;
    if (!std::isfinite(beta)) {
      error("native Arnoldi produced a non-finite residual norm");
    }
    if (beta <= kArnoldiBreakdownFactor * DBL_EPSILON * scale ||
        iterations == m_budget) {
      H[(j + 1) + static_cast<int64_t>(j) * ldh] =
        (beta <= kArnoldiBreakdownFactor * DBL_EPSILON * scale) ? 0.0 : beta;
      break;
    }
    H[(j + 1) + static_cast<int64_t>(j) * ldh] = beta;
    double* vnext = V + static_cast<int64_t>(j + 1) * n;
    for (int row = 0; row < n; ++row) {
      vnext[row] = w[row] / beta;
    }
    monitor.observe(n, j + 1, V, tmp, 1, false);
  }

  SEXP out_ = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out_, 0, V_);
  SET_VECTOR_ELT(out_, 1, H_);
  SET_VECTOR_ELT(out_, 2, ScalarInteger(iterations));
  SET_VECTOR_ELT(out_, 3, ScalarInteger(matvecs));
  SET_VECTOR_ELT(out_, 4, ScalarInteger(reorthogonalization_passes));
  SET_VECTOR_ELT(out_, 5, ScalarInteger(static_cast<int>(workspace.bytes_allocated)));
  SEXP names_ = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(names_, 0, mkChar("V"));
  SET_STRING_ELT(names_, 1, mkChar("H"));
  SET_STRING_ELT(names_, 2, mkChar("iterations"));
  SET_STRING_ELT(names_, 3, mkChar("matvecs"));
  SET_STRING_ELT(names_, 4, mkChar("reorthogonalization_passes"));
  SET_STRING_ELT(names_, 5, mkChar("native_workspace_bytes"));
  setAttrib(out_, R_NamesSymbol, names_);
  UNPROTECT(4);
  return out_;
}

// ---------------------------------------------------------------------------
// Real Krylov-Schur restarted Arnoldi (Stewart 2001)
// ---------------------------------------------------------------------------
//
// Maintains A V_l = V_l S_l + v_{l+1} b^T with V orthonormal and S_l upper
// quasi-triangular after each restart. Each outer iteration:
//   1. expands the factorization to size m with CGS2 Arnoldi steps;
//   2. computes the real Schur form S_m = Q T Q^T (dgees);
//   3. moves the wanted Ritz values to the leading block with dtrsen, never
//      splitting a 2x2 block (conjugate pairs stay together);
//   4. estimates Ritz residuals |b^T Q y| from eigenvectors y of the leading
//      block (dtrevc) and stops once the k wanted values satisfy
//      res <= tol * max(|theta|, eps^(1/3) * ||T||_F), a scale-invariant
//      test (|theta|-relative like ARPACK, with a floor for theta ~ 0);
//   5. otherwise truncates to the leading p columns and continues.
// The returned decomposition (V: n x (p+1), H = [T_p; b^T]: (p+1) x p) feeds
// the existing projected/refined Ritz extraction; certificates are computed
// afterwards in R against the original operator.

enum ArnoldiTargetCode {
  ARNOLDI_TARGET_LARGEST_REAL = 0,
  ARNOLDI_TARGET_SMALLEST_REAL = 1,
  ARNOLDI_TARGET_LARGEST_MAGNITUDE = 2,
  ARNOLDI_TARGET_LARGEST_IMAGINARY = 3,
  ARNOLDI_TARGET_SMALLEST_IMAGINARY = 4,
  ARNOLDI_TARGET_SMALLEST_MAGNITUDE = 5,
  // Internal: nearest to a given set of values. Used by the adjoint
  // (left-eigenvector) solve, which must find the eigenvalues the right solve
  // already returned rather than re-deciding which ones are extremal.
  ARNOLDI_TARGET_NEAREST_SET = 6
};

struct ArnoldiTarget {
  int code;
  const Rcomplex* values;
  int count;
};

static bool arnoldi_panel_target(const ArnoldiTarget& target) {
  return target.code == ARNOLDI_TARGET_LARGEST_MAGNITUDE ||
         target.code == ARNOLDI_TARGET_LARGEST_REAL ||
         target.code == ARNOLDI_TARGET_SMALLEST_REAL;
}

static inline double arnoldi_target_key(const ArnoldiTarget& target, double re, double im) {
  switch (target.code) {
  case ARNOLDI_TARGET_NEAREST_SET: {
    double best = R_PosInf;
    for (int j = 0; j < target.count; ++j) {
      best = std::min(best, std::hypot(re - target.values[j].r, im - target.values[j].i));
    }
    return -best;
  }
  case ARNOLDI_TARGET_SMALLEST_REAL:
    return -re;
  case ARNOLDI_TARGET_LARGEST_MAGNITUDE:
    return std::hypot(re, im);
  case ARNOLDI_TARGET_LARGEST_IMAGINARY:
    return im;
  case ARNOLDI_TARGET_SMALLEST_IMAGINARY:
    return -im;
  case ARNOLDI_TARGET_SMALLEST_MAGNITUDE:
    return -std::hypot(re, im);
  case ARNOLDI_TARGET_LARGEST_REAL:
  default:
    return re;
  }
}

// order[0..count) = indices sorted from most to least wanted (stable).
static void arnoldi_rank(const ArnoldiTarget& target, int count, const double* wr,
                         const double* wi, int* order, double* keys) {
  for (int i = 0; i < count; ++i) {
    order[i] = i;
    // Nearest-set ranking searches all right eigenvalues. Do that once
    // per Ritz value, even when insertion sort moves a long prefix.
    keys[i] = arnoldi_target_key(target, wr[i], wi[i]);
  }
  // Insertion sort: count is the (small) Krylov dimension and this avoids
  // heap allocation inside .Call code that can longjmp.
  for (int i = 1; i < count; ++i) {
    const int idx = order[i];
    const double key = keys[idx];
    int j = i - 1;
    while (j >= 0 && keys[order[j]] < key) {
      order[j + 1] = order[j];
      --j;
    }
    order[j + 1] = idx;
  }
}

// Partner of eigenvalue i inside a real Schur form (pairs are adjacent with
// wi[j] > 0, wi[j + 1] < 0), or -1 for a real eigenvalue.
static inline int arnoldi_schur_partner(int i, int count, const double* wi) {
  if (wi[i] > 0.0 && i + 1 < count) {
    return i + 1;
  }
  if (wi[i] < 0.0 && i > 0) {
    return i - 1;
  }
  return -1;
}

// Select the `want` most wanted eigenvalues (whole conjugate pairs) without
// exceeding max_keep. Returns the number of selected eigenvalues.
static int arnoldi_select(int count, const double* wi, const int* order,
                          int want, int max_keep, int* select) {
  std::fill(select, select + count, 0);
  int chosen = 0;
  // `taken` counts ranked picks; a conjugate partner added to keep a 2x2
  // block intact does not use up the budget (for imaginary-part targets the
  // partner of a wanted value is the least wanted one), but a partner that is
  // itself reached in rank order does count.
  int taken = 0;
  for (int r = 0; r < count && taken < want; ++r) {
    const int i = order[r];
    if (select[i]) {
      ++taken;
      continue;
    }
    const int partner = arnoldi_schur_partner(i, count, wi);
    const int size = (partner >= 0) ? 2 : 1;
    if (chosen + size > max_keep) {
      continue;
    }
    select[i] = 1;
    if (partner >= 0) {
      select[partner] = 1;
    }
    chosen += size;
    ++taken;
  }
  return chosen;
}

// Ritz residual estimates |b^T y| / ||y|| for the eigenvalues of the leading
// cnt x cnt block of the real Schur form T (leading dimension ldt), with bq
// the Schur-basis coupling row. Y (cnt x cnt) and work (3 cnt) are scratch.
// Returns the dtrevc info code.
static int arnoldi_schur_residuals(int cnt, const double* T, int ldt,
                                   const double* bq, double* Y, double* work,
                                   double* res) {
  const char side = 'R';
  const char howmny = 'A';
  int vl_dummy_ld = 1;
  double vl_dummy = 0.0;
  int mout = 0;
  int info = 0;
  int select_dummy = 0;
  const int inc = 1;
  F77_CALL(dtrevc)(&side, &howmny, &select_dummy, &cnt, const_cast<double*>(T), &ldt,
                   &vl_dummy, &vl_dummy_ld, Y, &cnt, &cnt, &mout, work, &info
                   FCONE FCONE);
  if (info != 0) {
    return info;
  }
  for (int j = 0; j < cnt;) {
    const double* yr = Y + static_cast<int64_t>(j) * cnt;
    const bool pair = (j + 1 < cnt) && T[(j + 1) + static_cast<int64_t>(j) * ldt] != 0.0;
    if (!pair) {
      const double ynorm = arnoldi_norm2(cnt, yr);
      const double dot = F77_CALL(ddot)(&cnt, bq, &inc, yr, &inc);
      res[j] = (ynorm > 0.0) ? std::fabs(dot) / ynorm : std::fabs(dot);
      j += 1;
    } else {
      const double* yi = Y + static_cast<int64_t>(j + 1) * cnt;
      const double nr = arnoldi_norm2(cnt, yr);
      const double ni = arnoldi_norm2(cnt, yi);
      const double ynorm = std::sqrt(nr * nr + ni * ni);
      const double d1 = F77_CALL(ddot)(&cnt, bq, &inc, yr, &inc);
      const double d2 = F77_CALL(ddot)(&cnt, bq, &inc, yi, &inc);
      const double r = (ynorm > 0.0) ? std::hypot(d1, d2) / ynorm : std::hypot(d1, d2);
      res[j] = r;
      res[j + 1] = r;
      j += 2;
    }
  }
  return 0;
}

// Scale-invariant convergence test (ARPACK-style, relative to |theta|, with
// a floor proportional to ||T||_F so eigenvalues at or near zero can
// converge): res <= tol_eff * max(|theta|, eps^(1/3) * ||T||_F), tol_eff
// never below 100 * eps, the attainable residual level. Counts the passing
// values among the `check` most wanted (order[0..check)).
static int arnoldi_count_converged(int check, const int* order, const double* wr,
                                   const double* wi, const double* res,
                                   double tol, double tnorm) {
  const double tol_eff = std::max(tol, 100.0 * DBL_EPSILON);
  const double floor_scale = std::cbrt(DBL_EPSILON) * tnorm;
  int nconv = 0;
  for (int r = 0; r < check; ++r) {
    const int idx = order[r];
    const double theta = std::hypot(wr[idx], wi[idx]);
    if (res[idx] <= tol_eff * std::max(theta, floor_scale)) {
      ++nconv;
    }
  }
  return nconv;
}

// Double the subspace after twelve unsuccessful restarts at a given size.
// The plan caps growth, including when the caller fixes the subspace.
static const int kKrylovSchurGrowAfter = 12;

struct ArnoldiKrylovSchurResult {
  int size;
  int matvecs;
  int restarts;
  int nconv;
  int reorthogonalization_passes;
  int breakdowns;
  int growths;
  double apply_seconds;
  double orthogonalization_seconds;
  double schur_seconds;
  double restart_seconds;
};

#include "arnoldi_panel.h"

// A polynomial search retains a basis X, but its projected matrix is
// unrelated to the residuals we need. Form A X = X T + Q R with the
// original sparse matrix. The restart buffer holds the product and then
// its QR factorization. Only [T; R] is needed for refined extraction.
static void arnoldi_project_original(CSCOperator* At, int n, int p,
                                     const double* X, double* AX, double* H,
                                     double* tau, double* work, int lwork) {
  if (eigencore_csc_apply(At, EIGENCORE_TRANSPOSE_ADJOINT, p, X, n,
                          1., 0., AX, n, nullptr)) {
    error("sparse Arnoldi projection on the original matrix failed");
  }
  const char tr = 'T', nt = 'N';
  const int ld = 2 * p;
  const double one = 1., zero = 0., minus = -1.;
  F77_CALL(dgemm)(&tr, &nt, &p, &p, &n, &one, X, &n, AX, &n, &zero,
                   H, &ld FCONE FCONE);
  F77_CALL(dgemm)(&nt, &nt, &n, &p, &p, &minus, X, &n, H, &ld, &one,
                   AX, &n FCONE FCONE);
  // DGEQRF needs at least p work entries. The Schur buffer has >= 3*m.
  int info = 0;
  F77_CALL(dgeqrf)(&n, &p, AX, &n, tau, work, &lwork, &info);
  if (info != 0) error("sparse Arnoldi projection QR failed with info=%d", info);
  for (int j = 0; j < p; ++j) {
    double* r = H + static_cast<size_t>(j) * ld + p;
    std::copy_n(AX + static_cast<size_t>(j) * n, j + 1, r);
    std::fill(r + j + 1, r + p, 0.);
  }
}

struct SparseArnoldiFilter {
  krylov::ArnoldiRows rows;
  int degree;
  bool taylor;
  double* scratch;
  CSCOperator* original_t;
  double* permuted;
};

static SEXP native_krylov_schur_impl(void* impl,
                                     EigencoreApplyFn apply,
                                     int64_t n64,
                                     const double* start,
                                     int k,
                                     int max_subspace,
                                     const ArnoldiTarget& target,
                                     double tol,
                                     int max_iterations,
                                     const double* D = nullptr,
                                     int dcols = 0,
                                     int subspace_limit = 0,
                                     const SparseArnoldiFilter* trial = nullptr,
                                     bool allow_panels = false,
                                     double start_edge = 0., int start_steps = 0) {
  if (n64 < 1 || max_subspace < 1 || k < 1) {
    error("native Krylov-Schur Arnoldi requires positive dimensions");
  }
  if (!eigencore_int_indexable(n64) ||
      !eigencore_int_indexable(n64 * (static_cast<int64_t>(max_subspace) + 1))) {
    error("native Krylov-Schur Arnoldi dimensions exceed LP64 BLAS/R integer range");
  }
  if (!(tol > 0.0) || !std::isfinite(tol)) {
    error("native Krylov-Schur Arnoldi requires a positive finite tolerance");
  }
  if (target.code < 0 || target.code > 6 ||
      (target.code == ARNOLDI_TARGET_NEAREST_SET && target.count < 1)) {
    error("native Krylov-Schur Arnoldi target code is out of range");
  }
  const int n = static_cast<int>(n64);
  if (D == nullptr || dcols < 0) {
    dcols = 0;
  }
  // Dimension of the space the iteration runs in (the complement of D).
  const int n_eff = n - dcols;
  if (n_eff < 1) {
    error("native Krylov-Schur Arnoldi deflation leaves an empty complement");
  }
  int m = std::min(max_subspace, n_eff);
  if (k > m) {
    error("native Krylov-Schur Arnoldi requires k <= max_subspace");
  }
  // Adaptive subspace growth (step 6 below): the subspace may grow from m
  // up to m_limit when the wanted values stall.
  int m_limit = std::max(m, std::min(subspace_limit, n_eff));
  if (!eigencore_int_indexable(n64 * (static_cast<int64_t>(m_limit) + 1))) {
    m_limit = m;
  }
  max_iterations = std::max(1, max_iterations);
  int lds = m + 1;
  const size_t n_sz = static_cast<size_t>(n);

  // Store [D, V] together to combine the two projections on each pass
  // when the copy is small and the BLAS work justifies it.
  const bool joint = dcols > 0 && dcols <= 32 && n >= 384 &&
    eigencore_int_indexable(n64 * (static_cast<int64_t>(m_limit) + 1 + dcols));
  const int extra = joint ? dcols : 0;
  // All workspace through R_alloc so an R error (including one raised by a
  // matrix-free callback) cannot leak it.
  auto allocate_basis = [&](int size) {
    const size_t width = static_cast<size_t>(size) + 1 + extra;
    double* base = reinterpret_cast<double*>(R_alloc(n_sz * width, sizeof(double)));
    if (joint) std::copy_n(D, n_sz * dcols, base);
    return base + n_sz * extra;
  };
  // For a few short sparse Krylov vectors the blocked loops cost less
  // than two Accelerate calls per pass. Keep BLAS for wider projections.
  int local_width = 0;
  if ((trial || apply == krylov::apply_arnoldi_csc) &&
      n >= 384 && n <= 4096 && krylov::arm_accelerate()) {
    local_width = std::min(40, 65536 / n);
  }
  double* V = allocate_basis(m);
  double* projected = nullptr;
  double* S = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(lds) * m, sizeof(double)));
  double* Wbuf = reinterpret_cast<double*>(R_alloc(n_sz * m, sizeof(double)));
  double* w = reinterpret_cast<double*>(R_alloc(n_sz, sizeof(double)));
  double* dcoeff = reinterpret_cast<double*>(
    R_alloc(static_cast<size_t>(std::max(dcols, 1)), sizeof(double)));
  std::memset(V, 0, sizeof(double) * n_sz * (static_cast<size_t>(m) + 1));
  std::memset(S, 0, sizeof(double) * static_cast<size_t>(lds) * m);

  // Projected-problem workspace for subspace size m (reallocated on growth).
  const char jobvs = 'V';
  const char sort = 'N';
  int sdim = 0;
  int info = 0;
  int lwork = 0;
  double* T = nullptr;
  double* Q = nullptr;
  double* Y = nullptr;
  double* coeff = nullptr;
  double* tmp = nullptr;
  double* wr = nullptr;
  double* wi = nullptr;
  double* b = nullptr;
  double* bq = nullptr;
  double* res = nullptr;
  double* trevc_work = nullptr;
  int* order = nullptr;
  int* select = nullptr;
  int* bwork = nullptr;
  double* gees_work = nullptr;
  auto alloc_projected = [&](int size) {
    const size_t sz = static_cast<size_t>(size);
    T = reinterpret_cast<double*>(R_alloc(sz * sz, sizeof(double)));
    Q = reinterpret_cast<double*>(R_alloc(sz * sz, sizeof(double)));
    Y = reinterpret_cast<double*>(R_alloc(sz * sz, sizeof(double)));
    coeff = reinterpret_cast<double*>(R_alloc(sz + 1, sizeof(double)));
    tmp = reinterpret_cast<double*>(R_alloc(sz + 1 + extra, sizeof(double)));
    if (joint) {
      projected = reinterpret_cast<double*>(R_alloc(sz + 1 + extra, sizeof(double)));
    }
    wr = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
    wi = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
    b = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
    bq = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
    res = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
    trevc_work = reinterpret_cast<double*>(R_alloc(3 * sz + 1, sizeof(double)));
    order = reinterpret_cast<int*>(R_alloc(sz, sizeof(int)));
    select = reinterpret_cast<int*>(R_alloc(sz, sizeof(int)));
    bwork = reinterpret_cast<int*>(R_alloc(sz, sizeof(int)));
    // dgees workspace query for this size.
    int query = -1;
    double work_query = 0.0;
    F77_CALL(dgees)(&jobvs, &sort, nullptr, &size, T, &size, &sdim, wr, wi, Q, &size,
                    &work_query, &query, bwork, &info FCONE FCONE);
    if (info != 0) {
      error("LAPACK dgees workspace query failed for native Krylov-Schur Arnoldi with info=%d", info);
    }
    lwork = std::max(std::max(1, 3 * size), static_cast<int>(work_query));
    gees_work = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(lwork), sizeof(double)));
  };
  alloc_projected(m);

  arnoldi_normalize_start(n, start, V);
  if (dcols > 0) {
    arnoldi_deflate(n, dcols, D, V, dcoeff);
    const double vnorm = arnoldi_norm2(n, V);
    if (!(vnorm > 1e-8) || !std::isfinite(vnorm)) {
      error("native Krylov-Schur Arnoldi start vector lies in the deflated subspace");
    }
    for (int i = 0; i < n; ++i) {
      V[i] /= vnorm;
    }
  }

  EigencoreWorkspace workspace = {0, 0, nullptr, 0};
  ArnoldiKrylovSchurResult state = {0, 0, 0, 0, 0, 0, 0, 0.0, 0.0, 0.0, 0.0};
  int start_columns = 0;
  double start_growth = NA_REAL;
  bool start_used = false;
  if (start_steps) {
    const auto tm = native_timer_now();
    start_used = arnoldi_panel::filtered_start(
      impl, apply, n, dcols, D, V, Wbuf, dcoeff, &workspace, start_columns,
      start_edge, start_steps, target.code, start_growth);
    state.matvecs += start_columns;
    state.apply_seconds += native_timer_elapsed(tm);
  }
  // Restrict grouped expansions to adaptive dense searches and loose
  // complement probes. A fixed primary budget must not spend extra products.
  // T, Q and Y each have m*m entries, enough for the panel coefficients.
  constexpr int width = arnoldi_panel::width;
  const bool eligible = dcols ? (joint && tol >= 1e-4)
                              : (m_limit > m && k >= 4 && k <= 12 && tol >= 1e-12);
  bool panels = allow_panels && eligible && n >= 512 && n <= 2048 &&
    m >= 28 && m_limit <= 96 && m_limit < n_eff &&
    arnoldi_panel_target(target) &&
    (m + extra + 1) * width <= m * m && krylov::arm_accelerate();
  int grouped = 0, discarded = 0;
  ArnoldiOrthogonality monitor;
  int max_keep = (m < n_eff) ? m - 1 : m;
  int restarts_at_size = 0;
  int l = 0;
  double scale = 0.0;
  int p = 0;
  bool converged = false;

  for (int iter = 0; iter < max_iterations; ++iter) {
    eigencore_check_interrupt();
    // 1. Expand A V_j = V_{j+1} S_j from size l to size m.
    int j = l;
    for (; panels && !monitor.two_passes && j + width <= m; j += width) {
      eigencore_check_interrupt();
      double scales[width];
      double* base = V - n_sz * extra;
      const int q = j + 1 + extra;
      const int before = state.matvecs;
      auto begin = native_timer_now();
      const bool finite = arnoldi_panel::powers(
        impl, apply, n, extra, base, base + n_sz * q, scales, &workspace, state.matvecs, scale);
      state.apply_seconds += native_timer_elapsed(begin);
      begin = native_timer_now();
      if (!finite || !arnoldi_panel::orthogonalize(n, q, base, T, Q, Y, Wbuf)) {
        // Keep the valid prefix. Retry the current column with DGKS and
        // charge every discarded product. No further speculative panels.
        discarded = state.matvecs - before;
        panels = false;
        state.orthogonalization_seconds += native_timer_elapsed(begin);
        break;
      }
      arnoldi_panel::extend(j, l, extra, scales, Q, S, lds, scale);
      monitor.observe(n, extra + j + width, base, tmp, width, j + width == m);
      state.orthogonalization_seconds += native_timer_elapsed(begin);
      state.reorthogonalization_passes += width;
      grouped += width;
    }
    for (; j < m; ++j) {
      eigencore_check_interrupt();
      auto stage_start = native_timer_now();
      arnoldi_apply_column(impl, apply, n, V + static_cast<int64_t>(j) * n, w,
                           &workspace, "native Krylov-Schur Arnoldi operator apply");
      state.apply_seconds += native_timer_elapsed(stage_start);
      stage_start = native_timer_now();
      ++state.matvecs;
      const double wnorm = arnoldi_norm2(n, w);
      double* scol = S + static_cast<int64_t>(j) * lds;
      double beta = 0.0;
      state.reorthogonalization_passes +=
        arnoldi_cgs2(n, j + 1 + extra, V - n_sz * extra, w,
                     joint ? projected : scol, tmp, monitor.two_passes ? -1.0 : wnorm, &beta,
                     j + 1 + extra <= local_width, D, joint ? 0 : dcols, dcoeff);
      if (joint) std::copy_n(projected + extra, j + 1, scol);
      if (dcols > 0) {
        // The breakdown scale is ||(I-DD') A v||. Exclude the
        // coefficients along D even when they dominate ||A v||.
        scale = std::max(scale, std::hypot(arnoldi_norm2(j + 1, scol), beta));
      } else {
        scale = std::max(scale, wnorm);
      }
      if (!std::isfinite(beta)) {
        error("native Krylov-Schur Arnoldi produced a non-finite residual norm");
      }
      double* vnext = V + static_cast<int64_t>(j + 1) * n;
      const bool full_space = (j + 1 == n_eff);
      if (full_space || beta <= kArnoldiBreakdownFactor * DBL_EPSILON * scale) {
        // Invariant subspace: the factorization is exact in this column.
        scol[j + 1] = 0.0;
        if (j + 1 < m) {
          ++state.breakdowns;
          if (!arnoldi_random_orthonormal(n, j + 1, V, vnext, coeff, tmp,
                                          D, dcols, dcoeff)) {
            error("native Krylov-Schur Arnoldi could not extend an exhausted Krylov space");
          }
        } else {
          std::fill(vnext, vnext + n, 0.0);
        }
      } else {
        scol[j + 1] = beta;
        for (int row = 0; row < n; ++row) {
          vnext[row] = w[row] / beta;
        }
      }
      monitor.observe(n, extra + j + 1, V - n_sz * extra, tmp, 1, j + 1 == m);
      state.orthogonalization_seconds += native_timer_elapsed(stage_start);
    }

    // 2. Real Schur form of the m x m projected matrix.
    auto schur_start = native_timer_now();
    double tnorm2 = 0.0;
    for (int col = 0; col < m; ++col) {
      for (int row = 0; row < m; ++row) {
        const double value = S[row + static_cast<int64_t>(col) * lds];
        T[row + static_cast<int64_t>(col) * m] = value;
        tnorm2 += value * value;
      }
      b[col] = S[m + static_cast<int64_t>(col) * lds];
    }
    // Keep the projected Schur problem in range through block swaps and
    // eigenvector recovery. The residual row b and convergence floor stay
    // in operator units, including for an adjoint solve against given roots.
    double tnorm = std::sqrt(tnorm2);
    int shift = 0;
    if (tnorm2 < DBL_MIN / DBL_EPSILON || !std::isfinite(tnorm2)) {
      const int64_t length = static_cast<int64_t>(m) * m;
      tnorm = real_norm::vector(length, T);
      if (!std::isfinite(tnorm)) {
        error("native Krylov-Schur Arnoldi produced a non-finite projected norm");
      }
      if (tnorm > 0.0) {
        shift = -std::ilogb(tnorm);
        for (int64_t i = 0; i < length; ++i) T[i] = std::scalbn(T[i], shift);
      }
    }
    const auto restore_values = [&](int count) {
      if (shift) {
        for (int j = 0; j < count; ++j) {
          wr[j] = std::scalbn(wr[j], -shift);
          wi[j] = std::scalbn(wi[j], -shift);
        }
      }
    };
    bool schur_ok = false;
    if (m <= 96 && l < m && n >= 256 &&
        (shift || (tnorm >= 1e-60 && tnorm <= 1e60))) {
      // Y is not needed for residuals until after reordering.
      std::copy_n(T, m * m, Y);
      schur_ok = arnoldi_schur::arrow_reduce(m, l, T, Q, tmp, coeff) &&
                 arnoldi_schur::schur(m, T, Q, wr, wi);
      if (!schur_ok) std::copy_n(Y, m * m, T);
    }
    if (!schur_ok) {
      F77_CALL(dgees)(&jobvs, &sort, nullptr, &m, T, &m, &sdim, wr, wi, Q, &m,
                      gees_work, &lwork, bwork, &info FCONE FCONE);
      if (info != 0) {
        error("LAPACK dgees failed for native Krylov-Schur Arnoldi with info=%d", info);
      }
    }

    // 3. Carry a small guard band through the restart so that poorly
    // separated directions just outside the current window can compete.
    // Reserve at least half the free space for expansion before completing
    // conjugate pairs. Only the retained block needs eigenvectors.
    const int guard = std::min(m / 4, 16);
    int want = k + std::min(guard, (m - k) / 2);
    if (k == 1 && m >= 6) {
      want = std::max(want, m / 2);
    } else if (k == 1 && m > 2) {
      want = std::max(want, 2);
    }
    want = std::min(want, max_keep);
    // The adjoint solve ranks against right eigenvalues in input units.
    // DTRSEN takes T and writes a fresh set of reordered eigenvalues.
    if (target.code == ARNOLDI_TARGET_NEAREST_SET) restore_values(m);
    arnoldi_rank(target, m, wr, wi, order, coeff);
    int chosen = arnoldi_select(m, wi, order, want, max_keep, select);
    if (chosen < 1) {
      chosen = arnoldi_select(m, wi, order, 1, m, select);
    }
    const char job = 'N';
    const char compq = 'V';
    int msel = 0;
    double s_cond = 0.0;
    double sep = 0.0;
    int liwork = 1;
    int iwork = 0;
    F77_CALL(dtrsen)(&job, &compq, select, &m, T, &m, Q, &m, wr, wi, &msel,
                     &s_cond, &sep, gees_work, &lwork, &iwork, &liwork,
                     &info FCONE FCONE);
    if (info < 0) {
      error("LAPACK dtrsen failed for native Krylov-Schur Arnoldi with info=%d", info);
    }
    // A failed swap leaves a valid but only partly ordered Schur form.
    // On a complete complement retain all roots in that case. Truncating
    // at msel could hide a wanted root from an exhaustive search.
    p = info == 1 && m == n_eff ? m : std::max(1, std::min(msel, max_keep));
    if (p < m && T[p + static_cast<int64_t>(p - 1) * m] != 0.0) {
      p = (p + 1 <= max_keep) ? p + 1 : p - 1;
    }
    if (p < 1) {
      p = (m >= 2 && T[1] != 0.0) ? 2 : 1;
    }

    // 4. Residual estimates for the leading p Ritz pairs.
    const char trans = 'T';
    const double one = 1.0;
    const double zero = 0.0;
    const int inc = 1;
    F77_CALL(dgemv)(&trans, &m, &p, &one, Q, &m, b, &inc, &zero, bq, &inc FCONE);
    info = arnoldi_schur_residuals(p, T, m, bq, Y, trevc_work, res);
    if (info != 0) {
      error("LAPACK dtrevc failed for native Krylov-Schur Arnoldi with info=%d", info);
    }
    // DTRSEN has replaced wr and wi with the reordered roots of T.
    restore_values(p);
    if (shift) {
      for (int j = 0; j < p; ++j) {
        double* col = T + static_cast<int64_t>(j) * m;
        for (int i = 0; i < p; ++i) col[i] = std::scalbn(col[i], -shift);
      }
    }
    arnoldi_rank(target, p, wr, wi, order, coeff);
    const int nconv = arnoldi_count_converged(std::min(k, p), order, wr, wi, res,
                                              tol, tnorm);
    state.nconv = nconv;
    converged = (nconv >= k) || (m == n_eff);

    // A power preserves modulus order. Once converged, only project
    // the leading Schur blocks needed for extraction on A. Keep all
    // roots within 5% of the powered cutoff (including possible aliases)
    // and require the whole prefix to meet the coupling tolerance.
    // Taylor magnitudes need not preserve real-part order.
    if (trial && !trial->taylor && nconv >= k && p > k) {
      const double edge = coeff[order[k - 1]];
      int keep = p;
      while (keep > k && coeff[keep - 1] < .95 * edge) --keep;
      if (keep < p && T[keep + static_cast<int64_t>(keep - 1) * m] != 0.) ++keep;
      if (keep < p && arnoldi_norm2(keep, bq) <= tol * edge) p = keep;
    }

    state.schur_seconds += native_timer_elapsed(schur_start);
    auto restart_start = native_timer_now();
    // 5. Truncate to the leading p Schur vectors: V_p <- V_m Q_p, keep the
    //    residual vector, S_p <- [T_p; bq_p^T].
    krylov::combine(n, m, p, V, Q, Wbuf);
    std::memcpy(V, Wbuf, sizeof(double) * n_sz * static_cast<size_t>(p));
    // A full complement can retain every Schur vector. In that case the
    // residual column is already in place and memcpy would overlap itself.
    if (p < m) {
      std::memcpy(V + static_cast<int64_t>(p) * n, V + static_cast<int64_t>(m) * n,
                  sizeof(double) * n_sz);
    }
    std::memset(S, 0, sizeof(double) * static_cast<size_t>(lds) * m);
    for (int col = 0; col < p; ++col) {
      for (int row = 0; row < p; ++row) {
        S[row + static_cast<int64_t>(col) * lds] = T[row + static_cast<int64_t>(col) * m];
      }
      S[p + static_cast<int64_t>(col) * lds] = bq[col];
    }
    l = p;
    state.restart_seconds += native_timer_elapsed(restart_start);
    if (converged) {
      break;
    }
    ++state.restarts;
    ++restarts_at_size;
    // 6. Adaptive growth: when the wanted values have not converged after
    //    kKrylovSchurGrowAfter restarts at this size (a clustered wanted
    //    edge, where the fixed ARPACK-size subspace stalls), double the
    //    subspace up to m_limit. The kept decomposition A V_p = V_{p+1} S_p
    //    carries over unchanged; only the workspace is enlarged.
    // Do not replace the final Schur values and residual estimates with
    // uninitialized work arrays when no expansion remains.
    if (iter + 1 < max_iterations && m < m_limit &&
        restarts_at_size >= kKrylovSchurGrowAfter) {
      const int m_new = std::min(m_limit, 2 * m);
      const int lds_new = m_new + 1;
      double* V_new = allocate_basis(m_new);
      std::memset(V_new, 0, sizeof(double) * n_sz * (static_cast<size_t>(m_new) + 1));
      std::memcpy(V_new, V, sizeof(double) * n_sz * static_cast<size_t>(p + 1));
      double* S_new = reinterpret_cast<double*>(
        R_alloc(static_cast<size_t>(lds_new) * m_new, sizeof(double)));
      std::memset(S_new, 0, sizeof(double) * static_cast<size_t>(lds_new) * m_new);
      for (int col = 0; col < p; ++col) {
        for (int row = 0; row <= p; ++row) {
          S_new[row + static_cast<int64_t>(col) * lds_new] =
            S[row + static_cast<int64_t>(col) * lds];
        }
      }
      V = V_new;
      S = S_new;
      Wbuf = reinterpret_cast<double*>(R_alloc(n_sz * m_new, sizeof(double)));
      m = m_new;
      lds = lds_new;
      max_keep = (m < n_eff) ? m - 1 : m;
      alloc_projected(m);
      restarts_at_size = 0;
      ++state.growths;
    }
  }
  state.size = p;

  const int cols = trial ? p : p + 1;
  SEXP V_ = PROTECT(allocMatrix(REALSXP, n, cols));
  SEXP H_ = PROTECT(allocMatrix(REALSXP, trial ? 2 * p : p + 1, p));
  std::copy_n(V, n_sz * cols, REAL(V_));
  if (trial) {
    arnoldi_project_original(trial->original_t, n, p, V, Wbuf, REAL(H_), tmp, gees_work, lwork);
  } else {
    for (int col = 0; col < p; ++col) {
      std::copy_n(S + static_cast<size_t>(col) * lds, p + 1,
                  REAL(H_) + static_cast<size_t>(col) * (p + 1));
    }
  }
  SEXP res_ = PROTECT(allocVector(REALSXP, p));
  std::memcpy(REAL(res_), res, sizeof(double) * static_cast<size_t>(p));
  // Both arrays describe the retained Schur blocks in the same order.
  // The complement check needs these pairs, not another eigenvector solve.
  SEXP theta_ = PROTECT(allocVector(CPLXSXP, p));
  for (int j = 0; j < p; ++j) {
    COMPLEX(theta_)[j].r = wr[j];
    COMPLEX(theta_)[j].i = wi[j];
  }

  SEXP stage_ = PROTECT(allocVector(REALSXP, 4));
  REAL(stage_)[0] = state.apply_seconds;
  REAL(stage_)[1] = state.orthogonalization_seconds;
  REAL(stage_)[2] = state.schur_seconds;
  REAL(stage_)[3] = state.restart_seconds;
  SEXP stage_names_ = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(stage_names_, 0, mkChar("apply"));
  SET_STRING_ELT(stage_names_, 1, mkChar("orthogonalization"));
  SET_STRING_ELT(stage_names_, 2, mkChar("projected_schur"));
  SET_STRING_ELT(stage_names_, 3, mkChar("restart"));
  setAttrib(stage_, R_NamesSymbol, stage_names_);

  const int n_out = (allow_panels ? 17 : 15) + (start_steps ? 3 : 0);
  SEXP out_ = PROTECT(allocVector(VECSXP, n_out));
  SEXP names_ = PROTECT(allocVector(STRSXP, n_out));
  int slot = 0;
  auto put = [&](const char* name, SEXP value) {
    SET_VECTOR_ELT(out_, slot, value);
    SET_STRING_ELT(names_, slot, mkChar(name));
    ++slot;
  };
  put("V", V_);
  put("H", H_);
  put("iterations", ScalarInteger(p));
  put("matvecs", ScalarInteger(state.matvecs));
  put("reorthogonalization_passes", ScalarInteger(state.reorthogonalization_passes));
  put("native_workspace_bytes", ScalarInteger(static_cast<int>(workspace.bytes_allocated)));
  put("krylov_schur_restarts", ScalarInteger(state.restarts));
  put("nconv", ScalarInteger(state.nconv));
  put("converged", ScalarLogical(converged ? TRUE : FALSE));
  put("residual_estimates", res_);
  put("schur_values", theta_);
  put("max_subspace", ScalarInteger(m));
  put("breakdowns", ScalarInteger(state.breakdowns));
  put("subspace_growths", ScalarInteger(state.growths));
  put("stage_seconds", stage_);
  if (allow_panels) {
    put("panel_columns", ScalarInteger(grouped));
    put("discarded_columns", ScalarInteger(discarded));
  }
  if (start_steps) {
    put("start_columns", ScalarInteger(start_columns));
    put("start_growth", ScalarReal(start_growth));
    put("start_used", ScalarLogical(start_used));
  }
  setAttrib(out_, R_NamesSymbol, names_);
  UNPROTECT(8);
  return out_;
}

extern "C" SEXP eigencore_arnoldi_refined_ritz(SEXP V_, SEXP H_,
                                                SEXP iterations_,
                                                SEXP values_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isReal(V_) || !isReal(H_) || !isComplex(values_)) {
    error("native Arnoldi refined extraction requires real V/H and complex values");
  }
  SEXP dimV = getAttrib(V_, R_DimSymbol);
  SEXP dimH = getAttrib(H_, R_DimSymbol);
  if (dimV == R_NilValue || dimH == R_NilValue ||
      LENGTH(dimV) != 2 || LENGTH(dimH) != 2) {
    error("native Arnoldi refined extraction requires matrix inputs");
  }

  const int n = INTEGER(dimV)[0];
  const int v_cols = INTEGER(dimV)[1];
  const int h_rows = INTEGER(dimH)[0];
  const int h_cols = INTEGER(dimH)[1];
  const int m = asInteger(iterations_);
  const int k = LENGTH(values_);
  if (n < 1 || m < 1 || k < 1 ||
      v_cols < m || h_rows <= m || h_cols < m) {
    error("invalid native Arnoldi refined extraction dimensions");
  }
  if (!eigencore_int_indexable(static_cast<int64_t>(n) * k) ||
      !eigencore_int_indexable(static_cast<int64_t>(h_rows) * m)) {
    error("native Arnoldi refined extraction dimensions exceed LP64 BLAS/R integer range");
  }

  SEXP vectors_ = PROTECT(allocMatrix(CPLXSXP, n, k));
  SEXP residuals_ = PROTECT(allocVector(REALSXP, k));
  Rcomplex* vectors = COMPLEX(vectors_);
  double* residuals = REAL(residuals_);
  const double* V = REAL(V_);
  const double* H = REAL(H_);
  const Rcomplex* values = COMPLEX(values_);
  // Ordinary Arnoldi has one residual row. An independently projected
  // subspace can have a triangular residual block instead.
  const int rows = h_rows;

  // All workspace sizes depend only on the loop-invariant m and rows, so
  // allocate once and run the zgesvd workspace query once, outside the loop.
  std::vector<Rcomplex> z(static_cast<size_t>(rows) * static_cast<size_t>(m));
  std::vector<double> s(static_cast<size_t>(m));
  std::vector<Rcomplex> vt(static_cast<size_t>(m) * static_cast<size_t>(m));
  Rcomplex u_dummy;
  int ldu = 1;
  int ldvt = m;
  int info = 0;
  int lwork = -1;
  Rcomplex work_query;
  const int rwork_len = std::max(1, 5 * m);
  std::vector<double> rwork(static_cast<size_t>(rwork_len));
  char jobu = 'N';
  char jobvt = 'A';
  F77_CALL(zgesvd)(&jobu, &jobvt, &rows, &m, z.data(), &rows, s.data(),
                   &u_dummy, &ldu, vt.data(), &ldvt,
                   &work_query, &lwork, rwork.data(), &info FCONE FCONE);
  if (info != 0) {
    error("LAPACK zgesvd workspace query failed for native Arnoldi refined extraction with info=%d", info);
  }
  lwork = std::max(1, static_cast<int>(work_query.r));
  std::vector<Rcomplex> work(static_cast<size_t>(lwork));
  // Real and imaginary coefficient parts split out so the Ritz vector can be
  // formed with two real dgemv calls against the real basis V.
  std::vector<double> coeff_r(static_cast<size_t>(m));
  std::vector<double> coeff_i(static_cast<size_t>(m));
  std::vector<double> ritz_r(static_cast<size_t>(n));
  std::vector<double> ritz_i(static_cast<size_t>(n));
  const char notrans = 'N';
  const double one = 1.0;
  const double zero = 0.0;
  const int inc_one = 1;

  for (int col = 0; col < k; ++col) {
    // H and V are real. Conjugating the minimizing singular vector
    // solves the conjugate least-squares problem with the same residual.
    if (col && values[col].i != 0.0 && values[col].r == values[col - 1].r &&
        values[col].i == -values[col - 1].i) {
      Rcomplex* v = vectors + static_cast<int64_t>(col) * n;
      for (int i = 0; i < n; ++i) v[i] = complex_conj(v[i - n]);
      residuals[col] = residuals[col - 1];
      continue;
    }
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < rows; ++i) {
        Rcomplex entry;
        entry.r = H[i + static_cast<int64_t>(j) * h_rows];
        entry.i = 0.0;
        if (i == j) {
          entry.r -= values[col].r;
          entry.i -= values[col].i;
        }
        z[i + static_cast<int64_t>(j) * rows] = entry;
      }
    }

    F77_CALL(zgesvd)(&jobu, &jobvt, &rows, &m, z.data(), &rows, s.data(),
                     &u_dummy, &ldu, vt.data(), &ldvt,
                     work.data(), &lwork, rwork.data(), &info FCONE FCONE);
    if (info != 0) {
      error("LAPACK zgesvd failed for native Arnoldi refined extraction with info=%d", info);
    }
    residuals[col] = s[static_cast<size_t>(m - 1)];

    for (int j = 0; j < m; ++j) {
      const Rcomplex c = complex_conj(vt[(m - 1) + static_cast<int64_t>(j) * m]);
      coeff_r[static_cast<size_t>(j)] = c.r;
      coeff_i[static_cast<size_t>(j)] = c.i;
    }

    F77_CALL(dgemv)(&notrans, &n, &m, &one, V, &n,
                    coeff_r.data(), &inc_one,
                    &zero, ritz_r.data(), &inc_one FCONE);
    F77_CALL(dgemv)(&notrans, &n, &m, &one, V, &n,
                    coeff_i.data(), &inc_one,
                    &zero, ritz_i.data(), &inc_one FCONE);

    double norm2 = 0.0;
    for (int row = 0; row < n; ++row) {
      const double zr = ritz_r[static_cast<size_t>(row)];
      const double zi = ritz_i[static_cast<size_t>(row)];
      Rcomplex out;
      out.r = zr;
      out.i = zi;
      vectors[row + static_cast<int64_t>(col) * n] = out;
      norm2 += zr * zr + zi * zi;
    }

    const double norm = std::sqrt(norm2);
    if (std::isfinite(norm) && norm > DBL_EPSILON) {
      for (int row = 0; row < n; ++row) {
        Rcomplex* out = vectors + row + static_cast<int64_t>(col) * n;
        out->r /= norm;
        out->i /= norm;
      }
    }
  }

  SEXP out_ = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out_, 0, vectors_);
  SET_VECTOR_ELT(out_, 1, residuals_);
  SEXP names_ = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(names_, 0, mkChar("vectors"));
  SET_STRING_ELT(names_, 1, mkChar("refined_residual_estimates"));
  setAttrib(out_, R_NamesSymbol, names_);
  UNPROTECT(4);
  return out_;
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_arnoldi_dense_cycle(SEXP A_, SEXP start_,
                                               SEXP max_subspace_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isReal(A_) || !isReal(start_)) {
    error("A and start must be double");
  }
  SEXP dimA = getAttrib(A_, R_DimSymbol);
  if (dimA == R_NilValue || LENGTH(dimA) != 2 ||
      INTEGER(dimA)[0] != INTEGER(dimA)[1]) {
    error("A must be a square double matrix");
  }
  const int n = INTEGER(dimA)[0];
  if (LENGTH(start_) != n) {
    error("start length must equal matrix dimension");
  }
  DenseColumnMajorOperator impl = {n, n, REAL(A_)};
  return native_arnoldi_cycle_impl(
    &impl, eigencore_dense_apply, n, REAL(start_), asInteger(max_subspace_)
  );
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_arnoldi_csc_cycle(SEXP i_, SEXP p_, SEXP x_,
                                             SEXP dim_, SEXP start_,
                                             SEXP max_subspace_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isInteger(i_) || !isInteger(p_) || !isReal(x_) || !isInteger(dim_) ||
      LENGTH(dim_) != 2 || !isReal(start_)) {
    error("invalid CSC Arnoldi inputs");
  }
  eigencore_validate_csc_structure(i_, p_, x_, dim_, "Arnoldi");
  const int nrow = INTEGER(dim_)[0];
  const int ncol = INTEGER(dim_)[1];
  if (nrow != ncol) {
    error("A must be a square dgCMatrix");
  }
  if (LENGTH(start_) != nrow) {
    error("start length must equal matrix dimension");
  }
  CSCOperator impl = {nrow, ncol, INTEGER(i_), INTEGER(p_), REAL(x_)};
  return native_arnoldi_cycle_impl(
    &impl, eigencore_csc_apply, nrow, REAL(start_), asInteger(max_subspace_)
  );
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_arnoldi_r_operator_cycle(SEXP dim_, SEXP apply_,
                                                    SEXP start_,
                                                    SEXP max_subspace_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isInteger(dim_) || LENGTH(dim_) != 2 || TYPEOF(apply_) != CLOSXP ||
      !isReal(start_)) {
    error("invalid matrix-free Arnoldi inputs");
  }
  const int nrow = INTEGER(dim_)[0];
  const int ncol = INTEGER(dim_)[1];
  if (nrow != ncol) {
    error("A must be a square matrix-free operator");
  }
  if (LENGTH(start_) != nrow) {
    error("start length must equal operator dimension");
  }
  RApplyOperator impl = {nrow, ncol, apply_, R_NilValue};
  return native_arnoldi_cycle_impl(
    &impl, eigencore_r_operator_apply, nrow, REAL(start_), asInteger(max_subspace_)
  );
  EIGENCORE_ENTRY_END
}

static ArnoldiTarget arnoldi_target_or_error(SEXP target_, SEXP target_values_) {
  const int code = asInteger(target_);
  if (code == NA_INTEGER || code < 0 || code > 5) {
    error("invalid native Krylov-Schur Arnoldi target code");
  }
  ArnoldiTarget target = {code, nullptr, 0};
  if (target_values_ != R_NilValue) {
    if (!isComplex(target_values_) || LENGTH(target_values_) < 1) {
      error("native Krylov-Schur Arnoldi target values must be a non-empty complex vector");
    }
    target.code = ARNOLDI_TARGET_NEAREST_SET;
    target.values = COMPLEX(target_values_);
    target.count = LENGTH(target_values_);
  }
  return target;
}

// maxit_ is the restart cap, optionally followed by the subspace growth limit
// (c(maxit, limit); absent or <= max_subspace: fixed subspace).
static int arnoldi_subspace_limit(SEXP maxit_) {
  if (!isInteger(maxit_) || LENGTH(maxit_) < 2 || INTEGER(maxit_)[1] == NA_INTEGER) {
    return 0;
  }
  return INTEGER(maxit_)[1];
}

// On Apple silicon with OpenBLAS, stream a strip of adjacent output
// rows. Each input supplies a single vector weight for the whole strip.
// The matrix is packed once, within the original transpose budget.
namespace arnoldi_rows {
constexpr int width = 16;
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

// The screen always converts both vectors. A double product needs a
// separate input only if the dot products themselves have zero tails.
template <class T>
struct Rows {
  T* data = nullptr;
  int ld, inner;
  size_t count;

  Rows(int n, const double* A, double inv, bool strips) {
    constexpr bool screen = std::is_same<T, float>::value;
    constexpr int line = 256 / sizeof(T);
    ld = screen && !strips ? krylov::packed_stride(n) : n;
    inner = n;
    size_t slack = 0;
    count = static_cast<size_t>(ld) * n + (screen ? 2 * n : 0);
    // Align the start and length of every Accelerate dot product. Avoid
    // power-of-two strides and keep larger copies in their original layout.
    if (krylov::arm_accelerate()) {
      const int length = (n + line - 1) & ~(line - 1);
      const int stride = length + (length % 256 == 0 ? line : 0);
      const size_t padded = static_cast<size_t>(stride) * n + line - 1 +
                            (screen || length > n ? length : 0) + (screen ? n : 0);
      if (padded * sizeof(T) <= 12 * 1024 * 1024) {
        ld = stride;
        inner = length;
        count = padded;
        slack = line - 1;
      }
    }
    void* buffer = R_alloc(count, sizeof(T));
    size_t bytes = count * sizeof(T);
    if (slack && !std::align(256, (count - slack) * sizeof(T), buffer, bytes)) return;
    data = static_cast<T*>(buffer);
    pack(n, A, inv, data, ld, strips);
    if (inner > n) {
      // Include the input tail. The leading n entries are set at each apply.
      for (int j = 0; j <= n; ++j) std::fill(data + j * ld + n, data + j * ld + inner, T(0));
    }
  }
};

template <class T>
inline void apply(int n, const T* __restrict__ p, const T* __restrict__ x,
                  T* __restrict__ y) {
  int j = 0;
  for (; j <= n - width; j += width) {
    T even[width] = {}, odd[width] = {};
    int i = 0;
    for (; i <= n - 2; i += 2) {
      for (int r = 0; r < width; ++r) {
        even[r] += p[r] * x[i];
        odd[r] += p[width + r] * x[i + 1];
      }
      p += 2 * width;
    }
    for (int r = 0; r < width; ++r) y[j + r] = even[r] + odd[r];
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

// Long searches amortize a row-contiguous layout. Bound the scratch copy
// to 16 MiB per Krylov-Schur call.
// The probe and the primary search have separate bases and scratch space.
struct ArnoldiDense {
  int n;
  const double* values;
  int ld = n;
  int before_copy = 40;
  bool transposed = false;
  const double* strips = nullptr;
  int inner = n;
  double* padded = nullptr;
};

static int arnoldi_dense_apply(void* impl, EigencoreTranspose op,
                               int64_t cols, const double* x, int64_t ldx,
                               double alpha, double beta, double* y, int64_t ldy,
                               EigencoreWorkspace* workspace) {
  auto* A = static_cast<ArnoldiDense*>(impl);
  const int n = A->n;
  if (cols != 1 || ldx < n || ldy < n) return -1;
  const int64_t entries = static_cast<int64_t>(n) * n;
  constexpr int64_t max_entries = (16 * 1024 * 1024) / sizeof(double);
  if (!A->strips && !A->transposed && n >= 384 && entries <= max_entries &&
      A->before_copy-- == 0) {
    const bool strips = krylov::products() == krylov::Products::arm_openblas;
    const arnoldi_rows::Rows<double> rows(n, A->values, 1., strips);
    if (!rows.data) return -1;
    if (strips) {
      A->strips = rows.data;
    } else {
      A->values = rows.data;
      A->ld = rows.ld;
      A->inner = rows.inner;
      if (rows.inner > n) A->padded = rows.data + rows.ld * n;
      A->transposed = true;
    }
    if (workspace) {
      ++workspace->allocation_count;
      workspace->bytes_allocated += rows.count * sizeof(double);
    }
  }
  if (A->strips && op == EIGENCORE_TRANSPOSE_NONE && alpha == 1.0 && beta == 0.0) {
    arnoldi_rows::apply(n, A->strips, x, y);
    return 0;
  }
  const char trans = A->transposed != (op == EIGENCORE_TRANSPOSE_ADJOINT) ? 'T' : 'N';
  if (alpha == 1.0 && beta == 0.0 && krylov::use_local_vectors(n)) {
    if (trans == 'T') {
      krylov::project(n, n, A->values, x, y);
    } else {
      std::fill_n(y, n, 0.0);
      krylov::add(n, n, 1.0, A->values, x, y);
    }
    return 0;
  }
  const int inc = 1;
  int m = n;
  if (A->padded && trans == 'T') {
    std::copy_n(x, n, A->padded);
    x = A->padded;
    m = A->inner;
  }
  F77_CALL(dgemv)(&trans, &m, &n, &alpha, A->values, &A->ld, x, &inc, &beta, y, &inc FCONE);
  return 0;
}

extern "C" SEXP eigencore_arnoldi_ks_dense(SEXP A_, SEXP start_, SEXP k_,
                                            SEXP max_subspace_, SEXP target_,
                                            SEXP target_values_,
                                            SEXP tol_, SEXP maxit_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isReal(A_) || !isReal(start_)) {
    error("A and start must be double");
  }
  SEXP dimA = getAttrib(A_, R_DimSymbol);
  if (dimA == R_NilValue || LENGTH(dimA) != 2 ||
      INTEGER(dimA)[0] != INTEGER(dimA)[1]) {
    error("A must be a square double matrix");
  }
  const int n = INTEGER(dimA)[0];
  if (LENGTH(start_) != n) {
    error("start length must equal matrix dimension");
  }
  ArnoldiDense impl = {n, REAL(A_)};
  // A sizeable adaptive search can use the transposed layout from the
  // first product. Keep the delayed copy for short and fixed budgets.
  const int m = asInteger(max_subspace_), limit = arnoldi_subspace_limit(maxit_);
  const ArnoldiTarget target = arnoldi_target_or_error(target_, target_values_);
  const bool adaptive = n >= 512 && asInteger(k_) >= 4 && m >= 32 && limit > m;
  if (adaptive) impl.before_copy = 0;
  return native_krylov_schur_impl(
    &impl, arnoldi_dense_apply, n, REAL(start_), asInteger(k_), m, target,
    asReal(tol_), asInteger(maxit_), nullptr, 0, limit, nullptr,
    adaptive && arnoldi_panel_target(target)
  );
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_arnoldi_ks_csc(SEXP i_, SEXP p_, SEXP x_, SEXP dim_,
                                          SEXP transposed_,
                                          SEXP start_, SEXP k_,
                                          SEXP max_subspace_, SEXP target_,
                                          SEXP target_values_,
                                          SEXP tol_, SEXP maxit_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isInteger(i_) || !isInteger(p_) || !isReal(x_) || !isInteger(dim_) ||
      LENGTH(dim_) != 2 || !isReal(start_)) {
    error("invalid CSC Krylov-Schur Arnoldi inputs");
  }
  eigencore_validate_csc_structure(i_, p_, x_, dim_, "Krylov-Schur Arnoldi");
  const int nrow = INTEGER(dim_)[0];
  const int ncol = INTEGER(dim_)[1];
  if (nrow != ncol) {
    error("A must be a square dgCMatrix");
  }
  if (LENGTH(start_) != nrow || LENGTH(p_) != ncol + 1 ||
      LENGTH(i_) != LENGTH(x_)) {
    error("start length must equal matrix dimension");
  }
  const bool transposed = asLogical(transposed_) == TRUE;
  CSCOperator impl = {nrow, ncol, INTEGER(i_), INTEGER(p_), REAL(x_)};
  krylov::ArnoldiRows rows{&impl, transposed};
  return native_krylov_schur_impl(
    &rows, krylov::apply_arnoldi_csc,
    nrow, REAL(start_), asInteger(k_),
    asInteger(max_subspace_), arnoldi_target_or_error(target_, target_values_),
    asReal(tol_), asInteger(maxit_), nullptr, 0, arnoldi_subspace_limit(maxit_)
  );
  EIGENCORE_ENTRY_END
}

// A bounded search for a trial space on very sparse matrices. The
// polynomial is applied one product at a time, never assembled. Its
// roots and residuals are discarded before extraction on the original A.
static int arnoldi_filtered_apply(void* impl, EigencoreTranspose op, int64_t cols,
                                  const double* x, int64_t ldx, double alpha,
                                  double beta, double* y, int64_t ldy,
                                  EigencoreWorkspace* workspace) {
  auto* filter = static_cast<SparseArnoldiFilter*>(impl);
  const int n = static_cast<int>(filter->rows.matrix->cols);
  if (op != EIGENCORE_TRANSPOSE_NONE || cols != 1 || ldx < n || ldy < n ||
      alpha != 1.0 || beta != 0.0) return -1;
  // In a chain of products keep both the matrix and vectors in row
  // order. Scatter just the final result, before any Krylov projections.
  auto& rows = filter->rows;
  double* last = y;
  double* other = filter->scratch;
  if (filter->permuted) {
    if (!rows.order) {
      eigencore_unwind_protect([&]() {
        rows.group(n, workspace, true);
        return R_NilValue;
      });
      ++workspace->allocation_count;
      workspace->bytes_allocated += static_cast<int64_t>(n) * sizeof(double);
    }
    for (int i = 0; i < n; ++i) filter->permuted[i] = x[rows.order[i]];
    x = filter->permuted;
    // Finish in the scratch array to leave the output free for the scatter.
    std::swap(last, other);
  }
  const double* prev = x;
  for (int j = filter->degree; j > 0; --j) {
    double* next = (j % 2) ? last : other;
    if (filter->permuted) {
      rows.product<true>(prev, next);
    } else {
      int rc = krylov::apply_arnoldi_csc(&rows, op, 1, prev, n, 1.0, 0.0,
                                         next, n, workspace);
      if (rc) return rc;
    }
    // Horner evaluation of sum_{j=0}^d M^j / j!, where M is the
    // signed, scaled matrix. For a magnitude search use M^d directly.
    if (filter->taylor) {
      const double weight = 1.0 / j;
      for (int i = 0; i < n; ++i) next[i] = x[i] + weight * next[i];
    }
    prev = next;
  }
  if (filter->permuted) {
    for (int i = 0; i < n; ++i) y[rows.order[i]] = last[i];
  }
  return 0;
}

extern "C" SEXP eigencore_arnoldi_ks_filter(SEXP i_, SEXP p_, SEXP x_, SEXP dim_,
                                              SEXP scale_, SEXP start_, SEXP k_, SEXP m_,
                                              SEXP degree_, SEXP taylor_,
                                              SEXP tol_, SEXP maxit_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isInteger(i_) || !isInteger(p_) || !isReal(x_) || !isInteger(dim_) ||
      LENGTH(dim_) != 2 || !isReal(start_)) {
    error("invalid sparse Arnoldi filter inputs");
  }
  eigencore_validate_csc_structure(i_, p_, x_, dim_, "sparse Arnoldi filter");
  const int n = INTEGER(dim_)[0];
  const int degree = asInteger(degree_);
  const double scale = asReal(scale_);
  if (n < 1 || n != INTEGER(dim_)[1] || LENGTH(start_) != n ||
      degree < 2 || degree > 16 || asLogical(taylor_) == NA_LOGICAL ||
      !std::isfinite(scale) || scale == 0.) {
    error("invalid sparse Arnoldi filter dimensions or degree");
  }
  CSCOperator original = {n, n, INTEGER(i_), INTEGER(p_), REAL(x_)};
  const int nnz = original.col_ptr[n];
  double* scaled = reinterpret_cast<double*>(R_alloc(nnz, sizeof(double)));
  for (int i = 0; i < nnz; ++i) scaled[i] = scale * original.values[i];
  CSCOperator matrix = {n, n, original.row_idx, original.col_ptr, scaled};
  const bool permute = n >= 512 && n <= 4096 && nnz <= 12 * n &&
    eigencore_thread_count() == 1;
  SparseArnoldiFilter filter = {{&matrix, true}, degree, asLogical(taylor_) == TRUE,
    reinterpret_cast<double*>(R_alloc(n, sizeof(double))), &original,
    permute ? reinterpret_cast<double*>(R_alloc(n, sizeof(double))) : nullptr};
  return native_krylov_schur_impl(
    &filter, arnoldi_filtered_apply, n, REAL(start_), asInteger(k_), asInteger(m_),
    {ARNOLDI_TARGET_LARGEST_MAGNITUDE, nullptr, 0}, asReal(tol_), asInteger(maxit_),
    nullptr, 0, 0, &filter
  );
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_arnoldi_ks_r_operator(SEXP dim_, SEXP apply_,
                                                 SEXP start_, SEXP k_,
                                                 SEXP max_subspace_,
                                                 SEXP target_,
                                                 SEXP target_values_,
                                                 SEXP tol_, SEXP maxit_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isInteger(dim_) || LENGTH(dim_) != 2 || TYPEOF(apply_) != CLOSXP ||
      !isReal(start_)) {
    error("invalid matrix-free Krylov-Schur Arnoldi inputs");
  }
  const int nrow = INTEGER(dim_)[0];
  const int ncol = INTEGER(dim_)[1];
  if (nrow != ncol) {
    error("A must be a square matrix-free operator");
  }
  if (LENGTH(start_) != nrow) {
    error("start length must equal operator dimension");
  }
  RApplyOperator impl = {nrow, ncol, apply_, R_NilValue};
  return native_krylov_schur_impl(
    &impl, eigencore_r_operator_apply, nrow, REAL(start_), asInteger(k_),
    asInteger(max_subspace_), arnoldi_target_or_error(target_, target_values_),
    asReal(tol_), asInteger(maxit_), nullptr, 0, arnoldi_subspace_limit(maxit_)
  );
  EIGENCORE_ENTRY_END
}

// A loose complement screen can search a rounded copy. Only the real
// span survives: R rebuilds the entire projection and measures residuals
// against the original deflated operator before considering a verdict.
struct ArnoldiScreen {
  int n, ld, inner;
  float* rows;
  double scale;
  krylov::Sgemv gemv;
  bool strips;
};

static int arnoldi_screen_apply(void* impl, EigencoreTranspose op,
                                int64_t cols, const double* x, int64_t ldx,
                                double alpha, double beta, double* y, int64_t ldy,
                                EigencoreWorkspace*) {
  auto* A = static_cast<ArnoldiScreen*>(impl);
  const int n = A->n;
  if (cols != 1 || op == EIGENCORE_TRANSPOSE_ADJOINT || ldx < n || ldy < n ||
      alpha != 1 || beta != 0) return -1;
  float* u = A->rows + A->ld * n;
  float* v = u + A->inner;
  for (int i = 0; i < n; ++i) u[i] = static_cast<float>(x[i]);
  if (A->strips) {
    arnoldi_rows::apply(n, A->rows, u, v);
  } else {
    const int inc = 1;
    const float one = 1.f, zero = 0.f;
    const char trans = 'T';
    A->gemv(&trans, &A->inner, &n, &one, A->rows, &A->ld, u, &inc, &zero, v, &inc FCONE);
  }
  for (int i = 0; i < n; ++i) y[i] = A->scale * static_cast<double>(v[i]);
  return 0;
}

// Deflated Krylov-Schur for the nonsymmetric target-completeness probe
// (R/completeness_nonsym.R): Krylov-Schur on (I - D D^T) A (I - D D^T)
// restricted to the orthogonal complement of the orthonormal columns of D.
// op_ is list(kind, ...): list("dense" or "dense_screen", A), list("csc", i, p, x, dim,
// transposed) or list("r", dim, apply). A materialized kernel can
// append TRUE to allow grouped expansions during a loose magnitude probe.
// Dense and transposed CSC kernels can then supply c(edge, steps) for
// a power start. Only CSC supports a Taylor start for real-part targets.
extern "C" SEXP eigencore_arnoldi_ks_deflated(SEXP op_, SEXP start_, SEXP k_,
                                               SEXP max_subspace_, SEXP target_,
                                               SEXP tol_, SEXP maxit_,
                                               SEXP D_) {
  EIGENCORE_ENTRY_BEGIN
  if (TYPEOF(op_) != VECSXP || LENGTH(op_) < 2 ||
      TYPEOF(VECTOR_ELT(op_, 0)) != STRSXP || LENGTH(VECTOR_ELT(op_, 0)) != 1 ||
      !isReal(start_)) {
    error("invalid deflated Krylov-Schur Arnoldi inputs");
  }
  if (!isReal(D_) || !isMatrix(D_)) {
    error("deflation basis must be a double matrix");
  }
  const int n = LENGTH(start_);
  SEXP dimD = getAttrib(D_, R_DimSymbol);
  if (INTEGER(dimD)[0] != n) {
    error("deflation basis must have one row per operator row");
  }
  const int dcols = INTEGER(dimD)[1];
  const ArnoldiTarget target = arnoldi_target_or_error(target_, R_NilValue);
  const char* kind = CHAR(STRING_ELT(VECTOR_ELT(op_, 0), 0));
  const bool screen = std::strcmp(kind, "dense_screen") == 0;
  double edge = 0.;
  int steps = 0;
  auto read_start = [&](int index, bool supported) {
    if (LENGTH(op_) <= index) return;
    SEXP spec = VECTOR_ELT(op_, index);
    // powers() needs a bounded deflation basis and five scratch columns.
    if (!supported || !isReal(spec) || XLENGTH(spec) != 2 ||
        n < 512 || n > 2048 || dcols < 1 || dcols > 24 ||
        asInteger(max_subspace_) < arnoldi_panel::width + 1 ||
        asInteger(max_subspace_) >= n - dcols) {
      error("invalid %s complement power start", kind);
    }
    edge = REAL(spec)[0];
    const double count = REAL(spec)[1];
    if (!(edge > 0. && std::isfinite(edge) && count > 0. && count <= 4096. &&
          std::fmod(count, arnoldi_panel::width) == 0.)) {
      error("invalid %s complement power start scale or length", kind);
    }
    if (target.code != ARNOLDI_TARGET_LARGEST_MAGNITUDE &&
        (edge < 1e-100 || edge > 1e100 || count > 256. ||
         std::fmod(count, arnoldi_panel::degree) != 0.)) {
      error("invalid CSC complement power start for a real edge");
    }
    steps = static_cast<int>(count);
  };
  if (screen || std::strcmp(kind, "dense") == 0) {
    SEXP A_ = VECTOR_ELT(op_, 1);
    SEXP dimA = getAttrib(A_, R_DimSymbol);
    if (!isReal(A_) || dimA == R_NilValue || LENGTH(dimA) != 2 ||
        INTEGER(dimA)[0] != n || INTEGER(dimA)[1] != n) {
      error("A must be a square double matrix matching the start vector");
    }
    const bool panel = LENGTH(op_) >= 3 && asLogical(VECTOR_ELT(op_, 2)) == TRUE;
    read_start(3, target.code == ARNOLDI_TARGET_LARGEST_MAGNITUDE);
    if (screen) {
      // Reject unsupported providers, scales and full complements before
      // allocating anything. The caller then runs the double probe.
      const auto gemv = krylov::single_product();
      double peak = 0;
      if (!gemv || n < 512 || n > 2048 || asInteger(max_subspace_) >= n - dcols ||
          !real_norm::finite_scale(REAL(A_), XLENGTH(A_), peak) ||
          peak < 1e-90 || peak > 1e90) return R_NilValue;
      const bool strips = krylov::products() == krylov::Products::arm_openblas;
      const double scale = std::scalbn(1., std::ilogb(peak));
      const arnoldi_rows::Rows<float> rows(n, REAL(A_), 1. / scale, strips);
      if (!rows.data) return R_NilValue;
      ArnoldiScreen impl = {n, rows.ld, rows.inner, rows.data, scale, gemv, strips};
      return native_krylov_schur_impl(
        &impl, arnoldi_screen_apply, n, REAL(start_), asInteger(k_),
        asInteger(max_subspace_), target, asReal(tol_), asInteger(maxit_),
        REAL(D_), dcols, 0, nullptr, panel, edge, steps);
    }
    ArnoldiDense impl = {n, REAL(A_)};
    if (n >= 512 && n <= 2048 && asInteger(max_subspace_) >= 32 &&
        target.code == ARNOLDI_TARGET_LARGEST_MAGNITUDE &&
        asInteger(maxit_) > 1 && asReal(tol_) >= 1e-4) impl.before_copy = 0;
    return native_krylov_schur_impl(
      &impl, arnoldi_dense_apply, n, REAL(start_), asInteger(k_),
      asInteger(max_subspace_), target, asReal(tol_), asInteger(maxit_),
      REAL(D_), dcols, 0, nullptr, panel, edge, steps);
  }
  if (std::strcmp(kind, "csc") == 0 && LENGTH(op_) >= 6) {
    SEXP i_ = VECTOR_ELT(op_, 1);
    SEXP p_ = VECTOR_ELT(op_, 2);
    SEXP x_ = VECTOR_ELT(op_, 3);
    SEXP dim_ = VECTOR_ELT(op_, 4);
    if (!isInteger(i_) || !isInteger(p_) || !isReal(x_) || !isInteger(dim_) ||
        LENGTH(dim_) != 2) {
      error("invalid CSC deflated Krylov-Schur Arnoldi inputs");
    }
    eigencore_validate_csc_structure(i_, p_, x_, dim_, "deflated Krylov-Schur Arnoldi");
    if (INTEGER(dim_)[0] != n || INTEGER(dim_)[1] != n) {
      error("A must be a square dgCMatrix matching the start vector");
    }
    const bool transposed = asLogical(VECTOR_ELT(op_, 5)) == TRUE;
    CSCOperator impl = {n, n, INTEGER(i_), INTEGER(p_), REAL(x_)};
    krylov::ArnoldiRows rows{&impl, transposed};
    const bool panel = LENGTH(op_) >= 7 && asLogical(VECTOR_ELT(op_, 6)) == TRUE;
    read_start(7, transposed && arnoldi_panel_target(target));
    return native_krylov_schur_impl(
      &rows, krylov::apply_arnoldi_csc,
      n, REAL(start_), asInteger(k_), asInteger(max_subspace_), target,
      asReal(tol_), asInteger(maxit_), REAL(D_), dcols,
      arnoldi_subspace_limit(maxit_), nullptr, panel, edge, steps);
  }
  if (std::strcmp(kind, "r") == 0 && LENGTH(op_) >= 3) {
    SEXP dim_ = VECTOR_ELT(op_, 1);
    SEXP apply_ = VECTOR_ELT(op_, 2);
    if (!isInteger(dim_) || LENGTH(dim_) != 2 || TYPEOF(apply_) != CLOSXP ||
        INTEGER(dim_)[0] != n || INTEGER(dim_)[1] != n) {
      error("invalid matrix-free deflated Krylov-Schur Arnoldi inputs");
    }
    RApplyOperator impl = {n, n, apply_, R_NilValue};
    return native_krylov_schur_impl(
      &impl, eigencore_r_operator_apply, n, REAL(start_), asInteger(k_),
      asInteger(max_subspace_), target, asReal(tol_), asInteger(maxit_),
      REAL(D_), dcols);
  }
  error("unknown deflated Krylov-Schur Arnoldi operator kind");
  EIGENCORE_ENTRY_END
}

// Eigen-decomposition of the leading m x m block of H (leading dimension
// h_rows). Writes eigenvalues and complex Ritz coefficient vectors (unit
// Euclidean norm, dgeev convention) split into real/imaginary parts.
static void arnoldi_projected_eigen(const double* H, int h_rows, int m,
                                    double* wr, double* wi,
                                    double* coeff_re, double* coeff_im) {
  double* Hm = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * m, sizeof(double)));
  double* vr = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * m, sizeof(double)));
  for (int col = 0; col < m; ++col) {
    for (int row = 0; row < m; ++row) {
      Hm[row + static_cast<int64_t>(col) * m] = H[row + static_cast<int64_t>(col) * h_rows];
    }
  }
  double vl_dummy = 0.0;
  int ldvl = 1;
  int info = 0;
  int lwork = -1;
  double work_query = 0.0;
  const char jobvl = 'N';
  const char jobvr = 'V';
  F77_CALL(dgeev)(&jobvl, &jobvr, &m, Hm, &m, wr, wi, &vl_dummy, &ldvl, vr, &m,
                  &work_query, &lwork, &info FCONE FCONE);
  if (info != 0) {
    error("LAPACK dgeev workspace query failed for native Arnoldi Ritz extraction with info=%d", info);
  }
  lwork = std::max(std::max(1, 4 * m), static_cast<int>(work_query));
  double* work = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(lwork), sizeof(double)));
  F77_CALL(dgeev)(&jobvl, &jobvr, &m, Hm, &m, wr, wi, &vl_dummy, &ldvl, vr, &m,
                  work, &lwork, &info FCONE FCONE);
  if (info != 0) {
    error("LAPACK dgeev failed for native Arnoldi Ritz extraction with info=%d", info);
  }
  for (int col = 0; col < m; ++col) {
    double* cr = coeff_re + static_cast<int64_t>(col) * m;
    double* ci = coeff_im + static_cast<int64_t>(col) * m;
    if (wi[col] > 0.0 && col + 1 < m) {
      for (int row = 0; row < m; ++row) {
        cr[row] = vr[row + static_cast<int64_t>(col) * m];
        ci[row] = vr[row + static_cast<int64_t>(col + 1) * m];
      }
    } else if (wi[col] < 0.0 && col > 0) {
      for (int row = 0; row < m; ++row) {
        cr[row] = vr[row + static_cast<int64_t>(col - 1) * m];
        ci[row] = -vr[row + static_cast<int64_t>(col) * m];
      }
    } else {
      for (int row = 0; row < m; ++row) {
        cr[row] = vr[row + static_cast<int64_t>(col) * m];
        ci[row] = 0.0;
      }
    }
  }
}

// Form Z = V[, 1:m] %*% (C_re + i C_im) for `cols` coefficient columns with a
// single dgemm on the stacked [C_re | C_im] block, then normalize each column.
static SEXP arnoldi_form_ritz_vectors(const double* V, int n, int m,
                                      const double* coeff_re, int ld_re,
                                      const double* coeff_im, int ld_im,
                                      int cols) {
  SEXP vectors_ = PROTECT(allocMatrix(CPLXSXP, n, cols));
  if (cols == 0) {
    UNPROTECT(1);
    return vectors_;
  }
  const int two_cols = 2 * cols;
  double* B = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * two_cols, sizeof(double)));
  double* Z = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(n) * two_cols, sizeof(double)));
  for (int col = 0; col < cols; ++col) {
    for (int row = 0; row < m; ++row) {
      B[row + static_cast<int64_t>(col) * m] = coeff_re[row + static_cast<int64_t>(col) * ld_re];
      B[row + static_cast<int64_t>(cols + col) * m] = coeff_im[row + static_cast<int64_t>(col) * ld_im];
    }
  }
  const char notrans = 'N';
  const double one = 1.0;
  const double zero = 0.0;
  F77_CALL(dgemm)(&notrans, &notrans, &n, &two_cols, &m, &one, V, &n, B, &m,
                  &zero, Z, &n FCONE FCONE);
  Rcomplex* vectors = COMPLEX(vectors_);
  for (int col = 0; col < cols; ++col) {
    const double* zr = Z + static_cast<int64_t>(col) * n;
    const double* zi = Z + static_cast<int64_t>(cols + col) * n;
    const double nr = arnoldi_norm2(n, zr);
    const double ni = arnoldi_norm2(n, zi);
    const double norm = std::sqrt(nr * nr + ni * ni);
    const double inv = (std::isfinite(norm) && norm > 0.0) ? 1.0 / norm : 1.0;
    Rcomplex* out = vectors + static_cast<int64_t>(col) * n;
    for (int row = 0; row < n; ++row) {
      out[row].r = zr[row] * inv;
      out[row].i = zi[row] * inv;
    }
  }
  UNPROTECT(1);
  return vectors_;
}

static void arnoldi_check_vh(SEXP V_, SEXP H_, int m, int* n_out, int* h_rows_out,
                             const char* context) {
  if (!isReal(V_) || !isReal(H_)) {
    error("%s requires real V and H matrices", context);
  }
  SEXP dimV = getAttrib(V_, R_DimSymbol);
  SEXP dimH = getAttrib(H_, R_DimSymbol);
  if (dimV == R_NilValue || dimH == R_NilValue ||
      LENGTH(dimV) != 2 || LENGTH(dimH) != 2) {
    error("%s requires matrix inputs", context);
  }
  const int n = INTEGER(dimV)[0];
  const int v_cols = INTEGER(dimV)[1];
  const int h_rows = INTEGER(dimH)[0];
  const int h_cols = INTEGER(dimH)[1];
  if (n < 1 || m < 1 || v_cols < m || h_rows < m || h_cols < m) {
    error("invalid %s dimensions", context);
  }
  if (!eigencore_int_indexable(static_cast<int64_t>(n) * m * 2)) {
    error("%s dimensions exceed LP64 BLAS/R integer range", context);
  }
  *n_out = n;
  *h_rows_out = h_rows;
}

// Projected Ritz values and complex Ritz coefficient vectors (m x m, unit
// norm columns) of the leading m x m block of H. Cheap: no n-length work.
extern "C" SEXP eigencore_arnoldi_ritz_coefficients(SEXP H_, SEXP iterations_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isReal(H_)) {
    error("native Arnoldi Ritz coefficients require a real H matrix");
  }
  SEXP dimH = getAttrib(H_, R_DimSymbol);
  const int m = asInteger(iterations_);
  if (dimH == R_NilValue || LENGTH(dimH) != 2 || m == NA_INTEGER || m < 1 ||
      INTEGER(dimH)[0] < m || INTEGER(dimH)[1] < m) {
    error("invalid native Arnoldi Ritz coefficient dimensions");
  }
  const int h_rows = INTEGER(dimH)[0];
  double* wr = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m), sizeof(double)));
  double* wi = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m), sizeof(double)));
  double* cre = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * m, sizeof(double)));
  double* cim = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * m, sizeof(double)));
  arnoldi_projected_eigen(REAL(H_), h_rows, m, wr, wi, cre, cim);
  SEXP values_ = PROTECT(allocVector(CPLXSXP, m));
  SEXP coeff_ = PROTECT(allocMatrix(CPLXSXP, m, m));
  Rcomplex* values = COMPLEX(values_);
  Rcomplex* coeff = COMPLEX(coeff_);
  for (int col = 0; col < m; ++col) {
    values[col].r = wr[col];
    values[col].i = wi[col];
    for (int row = 0; row < m; ++row) {
      coeff[row + static_cast<int64_t>(col) * m].r = cre[row + static_cast<int64_t>(col) * m];
      coeff[row + static_cast<int64_t>(col) * m].i = cim[row + static_cast<int64_t>(col) * m];
    }
  }
  SEXP out_ = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out_, 0, values_);
  SET_VECTOR_ELT(out_, 1, coeff_);
  SEXP names_ = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(names_, 0, mkChar("values"));
  SET_STRING_ELT(names_, 1, mkChar("coefficients"));
  setAttrib(out_, R_NamesSymbol, names_);
  UNPROTECT(4);
  return out_;
  EIGENCORE_ENTRY_END
}

// Ritz vectors V[, 1:m] %*% C for a complex m x c coefficient block, formed
// with one real dgemm and normalized to unit 2-norm.
extern "C" SEXP eigencore_arnoldi_ritz_vectors(SEXP V_, SEXP iterations_,
                                                SEXP coefficients_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isReal(V_) || !isComplex(coefficients_)) {
    error("native Arnoldi Ritz vectors require real V and complex coefficients");
  }
  SEXP dimV = getAttrib(V_, R_DimSymbol);
  SEXP dimC = getAttrib(coefficients_, R_DimSymbol);
  const int m = asInteger(iterations_);
  if (dimV == R_NilValue || dimC == R_NilValue || LENGTH(dimV) != 2 ||
      LENGTH(dimC) != 2 || m == NA_INTEGER || m < 1 ||
      INTEGER(dimV)[1] < m || INTEGER(dimC)[0] != m) {
    error("invalid native Arnoldi Ritz vector dimensions");
  }
  const int n = INTEGER(dimV)[0];
  const int cols = INTEGER(dimC)[1];
  if (!eigencore_int_indexable(static_cast<int64_t>(n) * (2 * static_cast<int64_t>(cols) + 1))) {
    error("native Arnoldi Ritz vector dimensions exceed LP64 BLAS/R integer range");
  }
  const size_t sz = static_cast<size_t>(m) * static_cast<size_t>(std::max(cols, 1));
  double* cre = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
  double* cim = reinterpret_cast<double*>(R_alloc(sz, sizeof(double)));
  const Rcomplex* coeff = COMPLEX(coefficients_);
  for (size_t i = 0; i < static_cast<size_t>(m) * static_cast<size_t>(cols); ++i) {
    cre[i] = coeff[i].r;
    cim[i] = coeff[i].i;
  }
  return arnoldi_form_ritz_vectors(REAL(V_), n, m, cre, m, cim, m, cols);
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_arnoldi_ritz(SEXP V_, SEXP H_, SEXP iterations_) {
  EIGENCORE_ENTRY_BEGIN
  const int m = asInteger(iterations_);
  int n = 0;
  int h_rows = 0;
  arnoldi_check_vh(V_, H_, m, &n, &h_rows, "native Arnoldi Ritz extraction");
  double* wr = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m), sizeof(double)));
  double* wi = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m), sizeof(double)));
  double* cre = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * m, sizeof(double)));
  double* cim = reinterpret_cast<double*>(R_alloc(static_cast<size_t>(m) * m, sizeof(double)));
  arnoldi_projected_eigen(REAL(H_), h_rows, m, wr, wi, cre, cim);
  SEXP values_ = PROTECT(allocVector(CPLXSXP, m));
  Rcomplex* values = COMPLEX(values_);
  for (int col = 0; col < m; ++col) {
    values[col].r = wr[col];
    values[col].i = wi[col];
  }
  SEXP vectors_ = PROTECT(arnoldi_form_ritz_vectors(REAL(V_), n, m, cre, m, cim, m, m));
  SEXP out_ = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out_, 0, values_);
  SET_VECTOR_ELT(out_, 1, vectors_);
  SEXP names_ = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(names_, 0, mkChar("values"));
  SET_STRING_ELT(names_, 1, mkChar("vectors"));
  setAttrib(out_, R_NamesSymbol, names_);
  UNPROTECT(4);
  return out_;
  EIGENCORE_ENTRY_END
}

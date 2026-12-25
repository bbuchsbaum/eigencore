#ifndef EIGENCORE_ARNOLDI_PANEL_H
#define EIGENCORE_ARNOLDI_PANEL_H

// Included after the scalar Arnoldi helpers. This is an unfiltered
// expansion of C = (I-DD')A, with D empty on the primary solve. Keep every
// power, including the intermediate ones, in the search space.
namespace arnoldi_panel {
constexpr int width = 4;

inline bool available() {
#if defined(__APPLE__) && defined(__aarch64__) && !defined(EIGENCORE_REFERENCE_BLAS)
  static const bool accelerated = []() {
    Dl_info info{};
    return dladdr(reinterpret_cast<const void*>(&F77_CALL(dgemm)), &info) &&
           info.dli_fname && std::strstr(info.dli_fname, "/Accelerate.framework/");
  }();
  return accelerated;
#else
  return false;
#endif
}

// V has j+1 active columns. Its preceding d columns hold D. Generate
// K = [C v_j, C^2 v_j, ...] with per-column scales in the unused part of
// the basis. The scalar expansion can overwrite that part on any failure.
inline bool powers(void* impl, EigencoreApplyFn apply, int n, int d, const double* base,
                   double* K, double* scales, EigencoreWorkspace* workspace,
                   int& products, double scale) {
  for (int c = 0; c < width; ++c) {
    double* v = K + c * n;
    arnoldi_apply_column(impl, apply, n, v - n, v, workspace, "Arnoldi panel product");
    ++products;
    // Remove D at each step. A small invariance defect in D would
    // otherwise propagate through every later power.
    double coeff[32];
    int k = 0;
    for (; k <= d - 4; k += 4) krylov::dots<4, 12>(n, base + k * n, v, coeff + k);
    for (; k < d; ++k) krylov::dots<1, 12>(n, base + k * n, v, coeff + k);
    k = 0;
    for (; k <= d - 4; k += 4) {
      const double* a = base + k * n;
      const double a0 = coeff[k], a1 = coeff[k + 1], a2 = coeff[k + 2], a3 = coeff[k + 3];
      for (int i = 0; i < n; ++i) {
        v[i] -= (a0 * a[i] + a1 * a[i + n]) + (a2 * a[i + 2 * n] + a3 * a[i + 3 * n]);
      }
    }
    for (; k < d; ++k) {
      const double c = coeff[k];
      for (int i = 0; i < n; ++i) v[i] -= c * base[i + k * n];
    }
    const double norm = arnoldi_norm2(n, v);
    // With a unit input and a new component >= 1/4, leave a safety
    // margin for the scalar breakdown test. Let DGKS resolve small steps.
    if (!(norm > DBL_MIN && std::isfinite(norm) &&
          norm > 16 * kArnoldiBreakdownFactor * DBL_EPSILON * scale)) return false;
    scale = std::max(scale, norm);
    scales[c] = norm;
    const double inv = 1. / norm;
    for (int i = 0; i < n; ++i) v[i] *= inv;
  }
  return true;
}

// Bias a fresh complement start toward the outer circle. Only the start
// changes. The following Schur iteration still applies C, never C^steps.
// work has at least width + 1 columns. Leave the original start intact on
// breakdown or excessive scaling and charge every attempted product.
inline bool power_start(void* impl, EigencoreApplyFn apply, int n, int d,
                        const double* D, double* start, double* work, double* coeff,
                        EigencoreWorkspace* workspace, int& products,
                        double edge, int steps, double& growth) {
  double scales[width];
  growth = 1.;
  std::copy_n(start, n, work);
  for (int j = 0; j < steps; j += width) {
    if (j % 32 == 0) eigencore_check_interrupt();
    if (!powers(impl, apply, n, d, D, work + n, scales, workspace, products, 0.)) {
      growth = NA_REAL;
      return false;
    }
    // The product of the normalizers is ||C^(j+width) start|| / edge^(j+width).
    for (double s : scales) growth *= s / edge;
    if (!(growth > 1e-5 && growth < 1e3)) return false;
    std::copy_n(work + width * n, n, work);
  }
  // Keep a component of the original direction. For |lambda| >= edge,
  // the magnitude of the normalized power multiplier is at least 1e-3.
  for (int i = 0; i < n; ++i) work[i] += 1e-7 * start[i];
  arnoldi_deflate(n, d, D, work, coeff);
  const double norm = arnoldi_norm2(n, work);
  if (!(norm > .75 && norm < 1.5)) return false;
  for (int i = 0; i < n; ++i) start[i] = work[i] / norm;
  return true;
}

// K = [D V Z] R, Z = [D V K] Y. Compute R and the change of basis Y
// from one block of inner products. Only use this Cholesky QR step for
// well-conditioned powers. Require a new component of at least 1/4 in
// each unit column and limit the squared coefficient norm of each new
// direction. Nothing in the existing decomposition changes on rejection.
inline bool orthogonalize(int n, int q, double* base, double* gram, double* R,
                          double* Y, double* work) {
  const int ld = q + width;
  const char t = 'T', normal = 'N';
  const double unit = 1., zero = 0.;
  double* K = base + q * n;
  F77_CALL(dgemm)(&t, &normal, &ld, &width, &n, &unit, base, &n, K, &n,
                  &zero, gram, &ld FCONE FCONE);
  for (int c = 0; c < width; ++c) {
    double* r = R + c * ld;
    double* y = Y + c * ld;
    std::copy_n(gram + c * ld, q, r);
    for (int i = 0; i < q; ++i) y[i] = -r[i];
    std::fill(y + q, y + ld, 0.);
    y[q + c] = 1.;
    for (int k = 0; k < c; ++k) {
      double a = gram[q + k + c * ld];
      for (int i = 0; i < q + k; ++i) a -= R[k * ld + i] * r[i];
      a /= R[k * ld + q + k];
      r[q + k] = a;
      for (int i = 0; i <= q + k; ++i) y[i] -= a * Y[k * ld + i];
    }
    double square = gram[q + c + c * ld];
    for (int i = 0; i < q + c; ++i) square -= r[i] * r[i];
    if (!(square > 1. / 16)) return false;
    r[q + c] = std::sqrt(square);
    const double inv = 1. / r[q + c];
    double growth = 0.;
    for (int i = 0; i <= q + c; ++i) {
      y[i] *= inv;
      growth += y[i] * y[i];
    }
    if (!(growth < 20.)) return false;
  }
  F77_CALL(dgemm)(&normal, &normal, &n, &width, &ld, &unit, base, &n, Y, &ld,
                  &zero, work, &n FCONE FCONE);
  std::copy_n(work, n * width, K);
  return true;
}

// Recover the Arnoldi columns one at a time using C K_(c-1) = a_c K_c.
// Solve for the last unknown column of S after subtracting its known
// predecessors. The retained real Schur block has a dense residual row.
inline void extend(int j, int keep, int d, const double* scales, const double* R,
                   double* S, int lds, double& scale) {
  const int ld = d + j + 1 + width;
  for (int c = 0; c < width; ++c) {
    const int col = j + c;
    const double* r = R + d + c * ld;
    double* h = S + col * lds;
    for (int i = 0; i <= col + 1; ++i) h[i] = scales[c] * r[i];
    if (c) {
      const double* prev = r - ld;
      for (int k = 0; k < col; ++k) {
        for (int i = 0; i <= std::max(k + 1, keep); ++i) h[i] -= prev[k] * S[k * lds + i];
      }
      const double inv = 1. / prev[col];
      for (int i = 0; i <= col + 1; ++i) h[i] *= inv;
    }
    scale = std::max(scale, arnoldi_norm2(col + 2, h));
  }
}
}  // namespace arnoldi_panel
#endif

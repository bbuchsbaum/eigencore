#ifndef EIGENCORE_DEFLATED_CHOLESKY_H
#define EIGENCORE_DEFLATED_CHOLESKY_H

// Factor sign * A - s * I + gamma * X X' into a caller-owned lower
// triangle. The count and scalar Lanczos refinement use exactly the same
// formation, diagonal positivity diagnostic and Frobenius error bound.
namespace deflated_cholesky {

inline int stride(int n) {
  int ld = n;
#if defined(__APPLE__) && defined(__aarch64__)
  // Keep the same alignment across columns of the Cholesky workspace
  // on Apple silicon. Avoid a multiple of 2 KiB, where columns compete
  // for the same cache sets. Only the workspace has a padded stride.
  if (n >= 512 && n <= INT_MAX - 31) {
    ld = (n + 15) & ~15;
    if (ld % 256 == 0) ld += 16;
  }
#endif
  return ld;
}

inline void form(int n, const double* A, int k, const double* X, double sign,
                 double s, double gamma, double* H, int ld) {
  const double* x = (k == 1 && gamma > 0.0) ? X : nullptr;
  for (int j = 0; j < n; ++j) {
    const size_t col = static_cast<size_t>(j) * static_cast<size_t>(ld);
    const double* src = A + static_cast<size_t>(j) * n;
    if (x) {
      const double weight = gamma * x[j];
      for (int i = j; i < n; ++i) H[col + i] = sign * src[i] + weight * x[i];
    } else {
      for (int i = j; i < n; ++i) H[col + i] = sign * src[i];
    }
  }
  const char uplo = 'L';
  if (k > 1 && gamma > 0.0) {
    const char trans = 'N';
    const double one = 1.0;
    F77_CALL(dsyrk)(&uplo, &trans, &n, &k, &gamma, X, &n, &one,
                    H, &ld FCONE FCONE);
  }
  for (int i = 0; i < n; ++i) {
    const size_t ii = static_cast<size_t>(i) * (static_cast<size_t>(ld) + 1);
    H[ii] -= s;
  }
}

inline void inspect(int n, const double* H, int ld, int info, double* out) {
  out[0] = static_cast<double>(info);
  if (info == 0) {
    double squares[8] = {};
    double min_diag = R_PosInf;
    for (int j = 0; j < n; ++j) {
      const size_t col = static_cast<size_t>(j) * static_cast<size_t>(ld);
      const double d = H[col + static_cast<size_t>(j)];
      if (d * d < min_diag) min_diag = d * d;
      int i = j;
      for (; i <= n - 8; i += 8) {
        for (int r = 0; r < 8; ++r) {
          const double v = H[col + i + r];
          squares[r] += v * v;
        }
      }
      for (; i < n; ++i) squares[0] += H[col + i] * H[col + i];
    }
    double frob2 = 0.0;
    for (double value : squares) frob2 += value;
    if (!R_FINITE(frob2)) {
      out[0] = static_cast<double>(n + 1);
    }
    out[1] = frob2;
    out[2] = min_diag;
  }
}

inline void factor(int n, const double* A, int k, const double* X, double sign,
                   double s, double gamma, double* H, int ld, double* out) {
  form(n, A, k, X, sign, s, gamma, H, ld);
  const char uplo = 'L';
  int info = 0;
  F77_CALL(dpotrf)(&uplo, &n, H, &ld, &info FCONE);
  if (info < 0) {
    error("LAPACK dpotrf failed with info=%d", info);
  }
  inspect(n, H, ld, info, out);
}

}  // namespace deflated_cholesky
#endif

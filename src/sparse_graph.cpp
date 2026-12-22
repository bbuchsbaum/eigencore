#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include "eigencore_common.h"

// The caller verifies exact symmetry before using these labels. Read the stored
// columns as adjacency lists, ignoring structural zeros. Return component
// labels and off-diagonal degrees only when a scaled row bound is useful.
extern "C" SEXP eigencore_csc_edge_components(SEXP i_, SEXP p_, SEXP x_, SEXP sign_) {
  EIGENCORE_ENTRY_BEGIN
  if (TYPEOF(i_) != INTSXP || TYPEOF(p_) != INTSXP ||
      TYPEOF(x_) != REALSXP || XLENGTH(p_) < 2 || XLENGTH(p_) > INT_MAX ||
      XLENGTH(i_) != XLENGTH(x_) || XLENGTH(i_) > INT_MAX) {
    error("invalid CSC component inputs");
  }
  const int n = LENGTH(p_) - 1;
  const int* p = INTEGER(p_);
  const int* i = INTEGER(i_);
  const double* x = REAL(x_);
  const int sign = asInteger(sign_);
  if (p[0] != 0 || p[n] != LENGTH(x_) || (sign != 1 && sign != -1)) {
    error("invalid CSC component pointers or sign");
  }
  bool off_band = false;
  for (int j = 0; j < n; ++j) {
    if ((j & 4095) == 0) eigencore_check_interrupt();
    if (p[j+1] < p[j] || p[j+1] > p[n]) error("invalid CSC component pointers");
    for (int h = p[j]; h < p[j+1]; ++h) {
      if (i[h] < 0 || i[h] >= n) error("invalid CSC component row");
      if (!R_FINITE(x[h]) || (i[h] != j && sign * x[h] < 0)) return R_NilValue;
      if (x[h] != 0 && std::abs(i[h] - j) > 1) off_band = true;
    }
  }
  // Split tridiagonals have a separate indexed LAPACK path.
  if (!off_band) return R_NilValue;

  SEXP out = PROTECT(allocMatrix(INTSXP, n, 2));
  int* group = INTEGER(out);
  int* degree = group + n;
  int* queue = reinterpret_cast<int*>(R_alloc(n, sizeof(int)));
  std::fill(group, group + n, 0);
  int count = 0;
  for (int start = 0; start < n; ++start) {
    if (group[start]) continue;
    group[start] = ++count;
    queue[0] = start;
    int tail = 1;
    for (int head = 0; head < tail; ++head) {
      if ((head & 8191) == 8191) eigencore_check_interrupt();
      const int j = queue[head];
      degree[j] = 0;
      for (int h = p[j]; h < p[j+1]; ++h) {
        if (i[h] == j || x[h] == 0) continue;
        ++degree[j];
        if (!group[i[h]]) {
          group[i[h]] = count;
          queue[tail++] = i[h];
        }
      }
    }
  }
  UNPROTECT(1);
  return count > 1 ? out : R_NilValue;
  EIGENCORE_ENTRY_END
}

// Detect a connected stochastic matrix with positive, balanced transitions.
extern "C" SEXP eigencore_csc_reversible(SEXP i_, SEXP p_, SEXP x_, SEXP form_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isInteger(i_) || !isInteger(p_) || !isReal(x_) ||
      XLENGTH(p_) < 2 || XLENGTH(p_) > INT_MAX || XLENGTH(i_) != XLENGTH(x_) ||
      XLENGTH(x_) > INT_MAX) error("invalid reversible CSC inputs");
  const int n = LENGTH(p_) - 1, nnz = LENGTH(x_);
  const int* p = INTEGER(p_);
  const int* row = INTEGER(i_);
  const double* x = REAL(x_);
  if (p[0] != 0 || p[n] != nnz) error("invalid reversible CSC pointers");
  if (nnz < n) return R_NilValue;
  const double eps = 64 * DBL_EPSILON;
  double* sums = reinterpret_cast<double*>(R_alloc(n, sizeof(double)));
  std::fill(sums, sums + n, 0.0);
  bool columns = true, rows = true;
  for (int j = 0; j < n; ++j) {
    if ((j & 4095) == 0) eigencore_check_interrupt();
    if (p[j+1] < p[j] || p[j+1] > nnz) error("invalid reversible CSC pointers");
    int prev = -1;
    double sum = 0.0;
    for (int h = p[j]; h < p[j+1]; ++h) {
      const int i = row[h];
      if (i <= prev || i >= n) error("invalid reversible CSC row");
      prev = i;
      if (!(x[h] > 0.0 && x[h] <= 1.0 + eps)) return R_NilValue;
      sums[i] += x[h];
      sum += x[h];
    }
    if (std::abs(sum - 1.0) > eps) columns = false;
  }
  for (int i = 0; i < n; ++i)
    if (std::abs(sums[i] - 1.0) > eps) rows = false;
  if (!rows && !columns) return R_NilValue;

  // Each column's incoming row indices arrive in sorted order.
  int* next = reinterpret_cast<int*>(R_alloc(n, sizeof(int)));
  int* reverse = reinterpret_cast<int*>(R_alloc(nnz, sizeof(int)));
  std::copy(p, p + n, next);
  for (int j = 0; j < n; ++j) {
    if ((j & 4095) == 0) eigencore_check_interrupt();
    for (int h = p[j]; h < p[j+1]; ++h) {
      const int i = row[h], t = next[i];
      if (t >= p[i+1] || row[t] != j) return R_NilValue;
      reverse[h] = t;
      ++next[i];
    }
  }
  // Propagate a positive diagonal D from D[i] A[i,j] = D[j] A[j,i].
  // Test every edge, including edges outside the spanning tree.
  int* queue = next;
  double* mass = sums;
  std::fill(mass, mass + n, 0.0);
  mass[0] = 1.0;
  queue[0] = 0;
  int end = 1;
  double lo = 1.0, hi = 1.0;
  for (int pos = 0; pos < end; ++pos) {
    if ((pos & 4095) == 0) eigencore_check_interrupt();
    const int j = queue[pos];
    for (int h = p[j]; h < p[j+1]; ++h) {
      const int i = row[h];
      const double candidate = mass[j] * (x[reverse[h]] / x[h]);
      if (!(candidate > 0.0) || !std::isfinite(candidate)) return R_NilValue;
      if (mass[i] == 0.0) {
        lo = std::min(lo, candidate);
        hi = std::max(hi, candidate);
        // Avoid an ill-conditioned change of coordinates.
        if (lo < std::sqrt(DBL_EPSILON) * hi) return R_NilValue;
        mass[i] = candidate;
        queue[end++] = i;
      } else if (std::abs(mass[i] - candidate) > eps * mass[i]) {
        return R_NilValue;
      }
    }
  }
  if (end != n) return R_NilValue;
  SEXP out = PROTECT(allocVector(VECSXP, 3));
  SEXP weights = PROTECT(allocVector(REALSXP, n));
  for (int j = 0; j < n; ++j) REAL(weights)[j] = std::sqrt(mass[j] / hi);
  SET_VECTOR_ELT(out, 0, weights);
  SET_VECTOR_ELT(out, 1, ScalarLogical(rows));
  if (asLogical(form_) == TRUE) {
    SEXP values = PROTECT(allocVector(REALSXP, nnz));
    for (int h = 0; h < nnz; ++h) {
      const int t = reverse[h];
      if (h <= t) {
        // Both entries of D^(1/2) A D^(-1/2) are their geometric mean.
        REAL(values)[t] = REAL(values)[h] =
          h == t ? x[h] : std::sqrt(x[h]) * std::sqrt(x[t]);
      }
    }
    SET_VECTOR_ELT(out, 2, values);
    UNPROTECT(1);
  }
  UNPROTECT(2);
  return out;
  EIGENCORE_ENTRY_END
}

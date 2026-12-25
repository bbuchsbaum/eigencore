#ifndef EIGENCORE_DENSE_SYMMETRY_H
#define EIGENCORE_DENSE_SYMMETRY_H

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <limits>
#include "real_norm.h"
#include <Rinternals.h>

// Compare each tile with its transpose, checking both the diagonal and
// off-diagonal entries for finiteness. A mismatch falls through to the
// relative-tolerance test, resuming at the start of the current panel.
template<int64_t tile>
inline bool dense_exact_panel(const double* A, int64_t n, int64_t jb) {
  constexpr int64_t width = 8;
  constexpr int rows = 2;
  static_assert(tile % width == 0 && width % rows == 0, "Incomplete row group");
  const int64_t je = std::min(jb + tile, n);
  for (int64_t ib = 0; ib <= jb; ib += tile) {
    std::uint64_t mismatch[rows][width] = {};
    int64_t j = jb;
    // Read consecutive entries of the transpose together. Subtraction
    // rejects nonfinite matching entries too (Inf - Inf gives NaN).
    for (; j <= je - width; j += width) {
      const int64_t ie = ib == jb ? j + width : ib + tile;
      for (int64_t i = ib; i < ie; i += rows) {
        for (int w = 0; w < width; ++w) {
          for (int r = 0; r < rows; ++r) {
            const double d = A[i + r + (j + w) * n] - A[j + w + (i + r) * n];
            // Accumulate independent pairs without a comparison per entry.
            // Ignore the sign bit of binary64 so both zeros count as equal.
            std::uint64_t bits;
            if constexpr (sizeof(d) == sizeof(bits) && std::numeric_limits<double>::is_iec559) {
              std::memcpy(&bits, &d, sizeof(bits));
            } else {
              bits = d != 0.0;
            }
            mismatch[r][w] |= bits;
          }
        }
      }
    }
    std::uint64_t bad = 0;
    for (const auto& row : mismatch)
      for (auto bits : row) bad |= bits << 1;
    if (bad) return false;
    for (; j < je; ++j) {
      const int64_t ie = ib == jb ? j + 1 : ib + tile;
      for (int64_t i = ib; i < ie; ++i) {
        if (A[i + j * n] - A[j + i * n] != 0.0) return false;
      }
    }
  }
  return true;
}

// verified is the number of leading columns whose upper triangles
// were already checked exactly. The relative tolerance still uses the
// largest entry of the entire matrix, including the verified columns.
inline SEXP dense_symmetry_flags(const double* A, R_xlen_t len, bool square,
                                 int64_t n, double tol, int64_t verified) {
  bool finite = true;
  bool symmetric = false;
  bool exact = false;
  if (square && verified == n) {
    symmetric = exact = true;
  } else {
    double scale = 0.0;
    finite = real_norm::finite_scale(A, len, scale);
    if (square && finite) {
      symmetric = exact = true;
      const double threshold = tol * scale;
      for (int64_t j = std::max<int64_t>(1, verified); j < n && symmetric; ++j) {
        for (int64_t i = 0; i < j; ++i) {
          const double diff = std::abs(A[i + j * n] - A[j + i * n]);
          if (diff != 0.0) exact = false;
          if (diff > threshold) {
            symmetric = false;
            break;
          }
        }
      }
    }
  }
  SEXP out = PROTECT(Rf_allocVector(LGLSXP, 3));
  LOGICAL(out)[0] = finite ? TRUE : FALSE;
  LOGICAL(out)[1] = symmetric ? TRUE : FALSE;
  LOGICAL(out)[2] = exact ? TRUE : FALSE;
  UNPROTECT(1);
  return out;
}

#endif

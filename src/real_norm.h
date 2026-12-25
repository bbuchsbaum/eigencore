#ifndef EIGENCORE_REAL_NORM_H
#define EIGENCORE_REAL_NORM_H

#include <cfloat>
#include <cmath>
#include <cstdint>

namespace real_norm {

// Find the global scale before testing a relative symmetry tolerance.
// A single differing pair can disprove symmetry, but even then a late
// NA/Inf (or an entry setting the scale) must not escape inspection.
inline bool finite_scale(const double* A, int64_t len, double& scale) {
  double peak[8] = {};
  int bad = 0;
  int64_t i = 0;
  for (; i <= len - 8; i += 8) {
    for (int j = 0; j < 8; ++j) {
      const double x = std::abs(A[i + j]);
      bad |= !std::isfinite(x);
      peak[j] = x > peak[j] ? x : peak[j];
    }
  }
  for (; i < len; ++i) {
    const double x = std::abs(A[i]);
    if (!std::isfinite(x)) return false;
    if (x > peak[0]) peak[0] = x;
  }
  for (double x : peak) if (x > scale) scale = x;
  return !bad;
}

// Use the same reduction order for a separate norm and for the column
// statistics computed while streaming a dense operator's identity.
inline void add_block(const double* lanes, double& sum, double& correction) {
  const double block = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3])) +
                       ((lanes[4] + lanes[5]) + (lanes[6] + lanes[7]));
  const double adjusted = block - correction;
  const double next = sum + adjusted;
  correction = (next - sum) - adjusted;
  sum = next;
}

// Accumulate short independent sums, then compensate when combining the
// blocks. The loop over rows can vectorize even with strict FP semantics.
template<class Term>
inline double sum_blocks(int64_t n, Term term) {
  double sum = 0.0, correction = 0.0;
  int64_t i = 0;
  while (i < n) {
    const int64_t end = n - i > 128 ? i + 128 : n;
    double lanes[8] = {};
    for (; i <= end - 8; i += 8) {
      for (int r = 0; r < 8; ++r) {
        lanes[r] += term(i + r);
      }
    }
    for (int r = 0; i < end; ++i, ++r) {
      lanes[r] += term(i);
    }
    add_block(lanes, sum, correction);
  }
  return sum;
}

template<class Entry>
inline double squares(int64_t n, Entry at) {
  return sum_blocks(n, [&](int64_t i) {
    const double v = at(i);
    return v * v;
  });
}

// A finite norm can have a square outside the range of double. Rescale
// only in that case or near underflow. Divide directly for subnormal scales.
template<class Entry>
inline double norm(int64_t n, Entry at) {
  const double ss = squares(n, at);
  if (ss >= DBL_MIN / DBL_EPSILON && std::isfinite(ss)) return std::sqrt(ss);
  double scale = 0.0;
  for (int64_t i = 0; i < n; ++i) {
    const double x = std::abs(at(i));
    if (std::isnan(x)) return x;
    if (x > scale) scale = x;
  }
  if (scale == 0.0 || !std::isfinite(scale)) return scale;
  return scale * std::sqrt(squares(n, [&](int64_t i) { return at(i) / scale; }));
}

inline double vector(int64_t n, const double* x) {
  return norm(n, [=](int64_t i) { return x[i]; });
}

inline double residual(int n, const double* av, const double* v, double theta) {
  return norm(n, [=](int64_t i) { return av[i] - theta * v[i]; });
}

}  // namespace real_norm
#endif

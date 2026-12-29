#ifndef EIGENCORE_SHORT_MOMENTS_H
#define EIGENCORE_SHORT_MOMENTS_H

#include <algorithm>
#include <cmath>
#include <cfloat>
#include <cfenv>
#include <limits>

namespace short_moments {

// On Linux arm64, long double arithmetic on IEEE binary128 values
// normally uses software. Keep the original calculation everywhere
// else. Check the current rounding mode once per matrix.
inline bool enabled() {
#if defined(__linux__) && defined(__aarch64__) && defined(FE_TONEAREST) && \
    !defined(__FAST_MATH__) && !defined(__ASSOCIATIVE_MATH__) && \
    !defined(__RECIPROCAL_MATH__) && !defined(__NO_SIGNED_ZEROS__) && \
    (!defined(__FINITE_MATH_ONLY__) || !__FINITE_MATH_ONLY__) && \
    FLT_EVAL_METHOD == 0 && FLT_RADIX == 2 && DBL_MANT_DIG == 53 && LDBL_MANT_DIG == 113
  return std::numeric_limits<double>::is_iec559 && std::fegetround() == FE_TONEAREST;
#else
  return false;
#endif
}

// TwoSum. The ordinary, rounded sum and the exact roundoff.
struct Pair { double hi, lo; };
inline Pair add(double a, double b) {
  const double s = a + b;
  const double t = s - a;
  return {s, (a - (s - t)) + (b - t)};
}

// An ordinary product also needs to round before computing its error.
inline Pair product(double a, double b) {
  const double p = std::fma(a, b, 0.);
  return {p, std::fma(a, b, -p)};
}

// If both endpoints round to the same double, so does the ordinary
// long double result inside this interval. Retry near a rounding tie.
inline bool unique(double a, double b, double guard, double& result) {
  const double lower = a + (b - guard);
  const double upper = a + (b + guard);
  if (lower != upper) return false;
  result = lower;
  return true;
}

// Accumulate the lost terms of the two sums separately. The scale and
// length checks keep all nonzero intermediates in normal range. On
// failure the caller recomputes all four results in long double.
// See docs/sparse-column-moments.md for the error allowances.
inline bool try_sparse(const double* x, int n, int m,
                       double& sum, double& square, double& mean, double& centered) {
  if (n < 1 || n > 64 || n > m / 2) return false;
  double a = 0., b = 0., q = 0., r = 0., scale = 0.;
  for (int i = 0; i < n; ++i) {
    const double y = x[i];
    const double mag = std::abs(y);
    if (!(mag >= 0x1p-128 && mag <= 0x1p128)) return false;
    scale = std::max(mag, scale);
    const Pair s = add(a, y);
    const Pair p = product(y, y);
    const Pair t = add(q, p.hi);
    a = s.hi;
    b += s.lo;
    q = t.hi;
    r += t.lo + p.lo;
  }

  // Bound the error between each pair and the extended precision
  // calculation. In particular, this is an absolute bound on a sum
  // that might nearly cancel.
  const double ds = scale * 0x1p-72;
  const double dq = ds * scale;
  const Pair s = add(a, b);
  const double mu = s.hi / m;
  // Retain the division remainder when subtracting sum^2 / m.
  const double dmu = (std::fma(-mu, m, s.hi) + s.lo) / m;
  const Pair f = product(s.hi, mu);
  const Pair t = add(q, -f.hi);
  const double tail = (r + t.lo) - (f.lo + (s.lo * mu + s.hi * dmu));
  if (!unique(s.hi, s.lo, ds, sum)) {
    // At a rounding boundary the sum can still be exact before its
    // final rounding. Within 38 binary exponents, every low term and
    // their partial sums fit the same binary64 lattice. The reference
    // sum fits binary128. The other three results need their own checks.
    for (int i = 0; i < n; ++i)
      if (std::abs(x[i]) < scale * 0x1p-38) return false;
    sum = s.hi;
  }
  return unique(q, r, dq, square) &&
         unique(mu, dmu, ds / m, mean) && unique(t.hi, tail, dq, centered);
}

// The stored squares are already rounded to double. If they are
// nonnegative and close in scale, every sum (including the reference
// sequential sum) fits binary128. Combine exact chunks of 64 terms.
inline bool total(const double* x, int n, double& out) {
  if (n <= 0 || n > 65536 || !enabled()) return false;
  long double total = 0.;
  double largest = 0., smallest = 0x1p400;
  for (int j = 0; j < n; j += 64) {
    const int end = std::min(j + 64, n);
    double hi = 0., lo = 0.;
    for (int i = j; i < end; ++i) {
      const double v = x[i];
      if (v == 0.) continue;
      if (!(v >= 0x1p-400 && v <= 0x1p400)) return false;
      largest = std::max(largest, v);
      smallest = std::min(smallest, v);
      const Pair t = add(hi, v);
      hi = t.hi;
      lo += t.lo;
    }
    total += static_cast<long double>(hi) + lo;
  }
  if (smallest < largest * 0x1p-38) return false;
  out = static_cast<double>(total);
  return true;
}

}  // namespace short_moments
#endif

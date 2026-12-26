// Compare the accelerated path against the original extended-precision
// expressions on Linux arm64. No R installation is required.
// c++ -std=c++17 -O2 benchmarks/check-short-moments.cpp -o check && ./check
#include <algorithm>
#include <array>
#include <climits>
#include <cstdio>
#include <cstring>
#include <random>
#include <stdexcept>
#include <vector>
#include "../src/short_moments.h"

namespace {
using Moments = std::array<double, 4>;
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

Moments reference(const double* x, int n, int m) {
  long double sum = 0., square = 0.;
  for (int i = 0; i < n; ++i) {
    const long double v = x[i];
    sum += v;
    square += v * v;
  }
  const long double mean = sum / m;
  return {double(sum), double(square), double(mean), double(square - mean * sum)};
}

[[maybe_unused]] bool check(const double* x, int n, int m) {
  Moments result;
  if (!short_moments::try_sparse(x, n, m, result[0], result[1], result[2], result[3]))
    return false;
  const auto expected = reference(x, n, m);
  require(!std::memcmp(result.data(), expected.data(), 4 * sizeof(double)),
          "A retained statistic differs from its long double reference");
  return true;
}
[[maybe_unused]] void check_totals() {
  std::mt19937_64 gen(378219);
  std::vector<double> x(65537, 0.);
  double out = 0.;
  require(!short_moments::total(x.data(), 0, out) &&
          !short_moments::total(x.data(), 65537, out), "Invalid length accepted");
  for (double v : {-1., 0x1p-401, 0x1p401, std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::quiet_NaN()}) {
    x.back() = v;
    require(!short_moments::total(x.data() + 1, 65536, out), "Invalid tail accepted");
  }
  int tested = 0;
  for (int n : {1, 2, 63, 64, 65, 127, 128, 129, 521, 4096, 65535, 65536}) {
    for (int trial = 0; trial < 64; ++trial) {
      const int e = trial == 0 ? -362 : trial == 1 ? 399 : int(gen() % 762) - 362;
      for (int i = 0; i < n; ++i) {
        const int shift = int(gen() % 38);
        const double fraction = std::generate_canonical<double, 53>(gen);
        x[i] = trial % 8 == 4 || gen() % 13 == 0 ? 0. :
            std::ldexp(1. + fraction, e - shift);
      }
      if (n > 2 && trial % 8 == 3) {
        // Long stretches of tiny addends, at the permitted limit.
        std::fill_n(x.data(), n, std::ldexp(1., e - 38));
        x[0] = std::ldexp(1., e);
        x[n - 1] += std::ldexp(trial % 16 == 3 ? 1. : 3., e - 53);
      }
      long double ref = 0.;
      for (int i = 0; i < n; ++i) ref += x[i];
      const double expected = static_cast<double>(ref);
      require(short_moments::total(x.data(), n, out), "Eligible total retried");
      require(!std::memcmp(&expected, &out, sizeof(double)), "Total rounded differently");
      ++tested;
    }
  }
  x[0] = 0x1p-38;
  x[1] = 1.;
  require(short_moments::total(x.data(), 2, out), "Exact exponent bound rejected");
  x[0] = std::nextafter(x[0], 0.);
  require(!short_moments::total(x.data(), 2, out), "Overly wide total accepted");
  std::printf("matched %d sums of column squares\n", tested);
}
}  // namespace

int main() {
#if defined(__linux__) && defined(__aarch64__) && LDBL_MANT_DIG == 113 && \
    !defined(__FAST_MATH__) && !defined(__ASSOCIATIVE_MATH__) && \
    !defined(__RECIPROCAL_MATH__) && !defined(__NO_SIGNED_ZEROS__) && \
    (!defined(__FINITE_MATH_ONLY__) || !__FINITE_MATH_ONLY__)
  require(short_moments::enabled(), "Expected binary128 reference arithmetic");
  for (int mode : {FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO}) {
    require(!std::fesetround(mode), "Could not change rounding");
    require(!short_moments::enabled(), "Directed rounding accepted");
  }
  require(!std::fesetround(FE_TONEAREST) && short_moments::enabled(),
          "Failed to restore rounding");
  check_totals();
  double x[65] = {1., 2., -1., 4.};
  require(check(x, 4, 16), "Expected to retain a simple column");
  // Round both ways at exact half-ULPs, changing sign and scale.
  // Exercise the last allowed exponent and the first excluded one.
  for (double u : {-0x1p-90, 1., 0x1p128}) {
    for (double k : {1., 3.}) {
      double edge[] = {u, u * 0x1p-38, u * (0x1p-38 + k * 0x1p-53)};
      require(check(edge, 3, 7), "Exact sum at exponent limit retried");
      std::reverse(edge, edge + 3);
      require(check(edge, 3, 7), "Reverse exact sum retried");
      const double wide[] = {u, u * 0x1p-39, u * (0x1p-39 + k * 0x1p-53)};
      require(!check(wide, 3, 7), "Ambiguous wide sum accepted");
    }
  }
  x[1] = 0x1p-53;
  require(!check(x, 2, 4), "Ambiguous sum accepted");
  x[1] = -1.;
  require(!check(x, 2, 4), "Unresolved cancellation accepted");
  // Each column reaches a different boundary with earlier statistics
  // away from a midpoint. The original loop must decide these ties.
  const double q_tie[] = {1., 0x1p-27, 0x1p-27};
  const double mean_tie[] = {3., 3. * 0x1p-53};
  const double centered_tie[] = {1., 0x1p-26};
  require(!check(q_tie, 3, 6), "Halfway sum of squares accepted");
  require(!check(mean_tie, 2, 6), "Halfway mean accepted");
  require(!check(centered_tie, 2, 4), "Halfway centered sum accepted");
  for (double v : {-0., 0., 0x1p-129, 0x1p129, 1e153,
                   std::numeric_limits<double>::infinity(),
                   std::numeric_limits<double>::quiet_NaN()}) {
    x[0] = v;
    require(!check(x, 1, 2), "An ineligible entry passed");
  }
  std::fill_n(x, 65, 1.);
  require(!check(x, 0, 0) && !check(x, 65, 130) && !check(x, 64, 127),
          "Ineligible length or density accepted");
  require(check(x, 64, 128), "Half occupancy rejected");

  // Fill short and long columns with exactly cancelling pairs across
  // the eligible exponent range. Add a signed halfway sum last or first.
  std::mt19937_64 signs(35993);
  int tied = 0;
  for (int r = 0; r < 20000; ++r) {
    const int n = 4 + 2 * (r % 31);
    const double base = std::ldexp(r % 2 ? -1. : 1., r % 217 - 89);
    x[0] = .5 * base;
    x[1] = base * (.5 + (r % 4 < 2 ? 1. : 3.) * 0x1p-53);
    for (int j = 2; j < n; j += 2) {
      x[j] = std::ldexp(base, -int(signs() % 39));
      x[j + 1] = -x[j];
    }
    std::shuffle(x, x + n, signs);
    if (check(x, n, 7 * n + 1)) ++tied;
  }
  require(tied > 10000, "Too few retained halfway sums");
  std::printf("matched %d of 20000 shuffled halfway sums, retried the rest\n", tied);

  std::mt19937_64 gen(78998321);
  std::uniform_real_distribution<double> draw(-1., 1.);
  constexpr int runs = 60000;
  int kept = 0;
  for (int family = 0; family < 10; ++family) {
    int count = 0;
    for (int r = 0; r < runs; ++r) {
      const int n = 1 + gen() % (family < 2 ? 12 : 64);
      const int m = r % 5 == 0 ? 2 * n : r % 5 == 1 ? INT_MAX
          : std::max(2 * n, 1 + int(gen() % INT_MAX));
      const int exponent = int(gen() % 255) - 127;
      for (int j = 0; j < n; ++j) {
        double y = draw(gen);
        switch (family) {
        case 0: if (j) y = std::round(y * 100.) * .0015; break;
        case 1: break;
        case 2: y = std::ldexp(y, exponent); break;
        case 3: y = std::ldexp(y, int(gen() % 255) - 127); break;
        case 4: if (j % 2) y = -x[j - 1]; break;
        case 5: if (j % 2) y = std::nextafter(-x[j - 1], 0.); break;
        case 6: {
          const int power = int(gen() % 32);
          y = std::ldexp(gen() % 2 ? 1. : -1., power);
          break;
        }
        case 7: y = 1. + std::ldexp(int(gen() % 9) - 4, -52); break;
        case 8: y = std::ldexp(j % 4 ? y : 1., exponent); break;
        case 9: {
          const int power = gen() % 2 ? 128 : -128;
          y = std::ldexp(gen() % 2 ? 1. : -1., power);
          break;
        }
        }
        x[j] = y;
      }
      if (check(x, n, m)) ++count;
    }
    require(count > runs / 4, "Too few columns exercised the shortcut");
    kept += count;
    std::printf("family %d retained %d of %d\n", family, count, runs);
  }
  std::printf("matched %d retained columns, retried %d\n", kept, 10 * runs - kept);
#else
  require(!short_moments::enabled(), "Unexpected platform for this shortcut");
  std::puts("Long double path selected");
#endif
}

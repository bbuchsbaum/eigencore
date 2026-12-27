// Standalone check of the production kernel, independent of BLAS selection.
// c++ -std=c++17 -O2 -I"$(R RHOME)/include" benchmarks/check-packed-cholesky.cpp -o check-packed
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

static void eigencore_check_interrupt() {}
#include "../src/rounded_cholesky.h"

namespace {
void require(bool ok, const char* why) {
  if (!ok) throw std::runtime_error(why);
}

// Construct each right-hand side from its known solution. All products
// and sums here are exactly representable, including with FMA disabled.
// Check both destinations, unaligned starts, and every stride gap.
void check_solve() {
  constexpr int w = guarded_cholesky::width, t = guarded_cholesky::tile;
  constexpr float sentinel = -701.f;
  std::mt19937 rng(817743);
  std::uniform_int_distribution<int> draw(-63, 63);
  for (int ld : {t, t + 1, 2 * t - 1, 4 * t, 129}) {
    float d[w][w] = {};
    std::vector<float> panel(2 + ld * w, sentinel), packed(2 + t * w, sentinel);
    auto expected = panel, values = packed;
    for (int k = 0; k < w; ++k) {
      d[k][k] = std::ldexp(1.f, k % 5 - 2);
      for (int q = 0; q < k; ++q) d[k][q] = draw(rng) / 128.f;
      for (int r = 0; r < t; ++r) {
        const float x = draw(rng) / 8.f;
        expected[1 + k * ld + r] = values[1 + k * t + r] = x;
        float y = x / d[k][k];
        for (int q = 0; q < k; ++q) y += d[k][q] * values[1 + q * t + r];
        panel[1 + k * ld + r] = y;
      }
    }
    guarded_cholesky::solve(d, panel.data() + 1, ld, packed.data() + 1);
    require(panel == expected && packed == values, "incorrect panel solve or padding");
  }
}

#ifdef EIGENCORE_LINUX_NEON
// Compare every output lane with a scalar dot accumulated in panel
// order. A nonzero destination distinguishes a single subtraction from
// accumulating into the triangle. Neither input nor output is aligned.
void check_update() {
  constexpr int w = guarded_cholesky::width, t = guarded_cholesky::tile, ld = t + 3;
  std::mt19937 rng(77429);
  std::uniform_real_distribution<float> draw(-1.f, 1.f);
  std::vector<float> a(1 + w * t), b(a.size()), z(1 + ld * t);
  for (auto* v : {&a, &b, &z})
    for (float& x : *v) x = draw(rng);
  auto expected = z;
  for (int j = 0; j < t; ++j) {
    for (int i = 0; i < t; ++i) {
      float dot = 0;
      for (int k = 0; k < w; ++k)
        dot = std::fma(a[1 + k * t + i], b[1 + k * t + j], dot);
      expected[1 + j * ld + i] -= dot;
    }
  }
  guarded_cholesky::update(a.data() + 1, b.data() + 1, z.data() + 1, ld);
  require(z == expected, "incorrect NEON update or overwritten padding");
  std::puts("NEON tile matches ordered scalar products");
}
#endif

double check(int n, int ld, int kind) {
  constexpr int w = guarded_cholesky::width;
  std::mt19937 rng(39713 + n * 5 + kind);
  std::uniform_real_distribution<double> draw(-1., 1.);
  std::vector<double> A(n * n), scale(n), x(n), rows(n), error(n);
  for (int j = 0; j < n; ++j) {
    // Exercise early, central and final columns within each panel.
    const int t = j % w;
    scale[j] = kind == 1 ? std::ldexp(1., (j * 19) % 49 - 36) : 1.;
    x[j] = (t == 0 || t == 16 || t == 31) ? draw(rng) : 0.;
  }
  // Before diagonal scaling the perturbation has norm below 1/4.
  // Adding a positive rank-one term leaves the input positive definite.
  for (int j = 0; j < n; ++j) {
    for (int i = j; i < n; ++i) {
      const double v = (i == j ? 1. : 0.) + draw(rng) / (4 * n) + .2 * x[i] * x[j];
      A[j * n + i] = scale[i] * scale[j] * v;
    }
  }
  if (kind == 2) {
    // Products and solve right-hand sides at and below the normal range.
    for (int j = 0; j < n - 1; ++j) A[j * n + n - 1] = std::ldexp(draw(rng), -122 - j % 26);
    A[n * n - 1] = 1e-22;
  }
  const float poison = std::numeric_limits<float>::quiet_NaN();
  std::vector<float> L(ld * n, poison), work(ld * w, poison);
  rounded_cholesky::form(n, A.data(), nullptr, 1., 0., 0., 0., L.data(), ld);
  require(guarded_cholesky::factor(n, L.data(), ld, work.data()), "positive factor failed");
  double norm2 = 0., bound = 0.;
  require(rounded_cholesky::inspect(n, w, L.data(), ld, rows.data(), norm2, bound),
          "valid factor failed inspection");
  require(std::isfinite(bound) && bound > 0., "invalid bound");

  // Each product of two stored floats is exact in double. Reconstruct
  // the lower triangle with compensated summation, including the cast error.
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < ld; ++i) {
      if (i < j || i >= n) {
        require(std::isnan(L[j * ld + i]), "upper triangle or padding modified");
        continue;
      }
      double sum = -A[j * n + i], low = 0.;
      for (int k = 0; k <= j; ++k) {
        const double product = static_cast<double>(L[k * ld + i]) * L[k * ld + j];
        const double next = sum + product;
        low += std::abs(sum) >= std::abs(product) ? (sum - next) + product
                                                : (product - next) + sum;
        sum = next;
      }
      const double e = std::abs(sum + low);
      require(std::isfinite(e), "nonfinite reconstruction");
      error[i] += e;
      if (i != j) error[j] += e;
    }
  }
  double ratio = *std::max_element(error.begin(), error.end()) / bound;
  require(ratio <= 1., "observed error exceeds bound");
  if (kind == 0) {
    // Solve the original well-conditioned problem, including the input
    // cast and factor errors. The unused half and stride remain poisoned.
    std::vector<float> rhs(n);
    std::vector<double> truth(n);
    for (double& v : truth) v = draw(rng);
    for (int i = 0; i < n; ++i) {
      double s = 0.;
      for (int j = 0; j < n; ++j)
        s += A[std::min(i, j) * n + std::max(i, j)] * truth[j];
      rhs[i] = static_cast<float>(s);
    }
    guarded_cholesky::substitute(n, L.data(), ld, rhs.data());
    for (int i = 0; i < n; ++i)
      require(std::abs(rhs[i] - truth[i]) < 2e-5, "inaccurate packed inverse");
  }
  for (float bad : {0.f, -1.f, 1e-14f, 1e9f, poison}) {
    L[(ld + 1) * (n - 1)] = bad;
    require(!rounded_cholesky::inspect(n, w, L.data(), ld, rows.data(), norm2, bound),
            "accepted invalid pivot");
  }
  A[n * n - 1] = -1.;
  rounded_cholesky::form(n, A.data(), nullptr, 1., 0., 0., 0., L.data(), ld);
  require(!guarded_cholesky::factor(n, L.data(), ld, work.data()), "accepted negative last pivot");
  return ratio;
}

void sweep(const char* label) {
  double worst = 0.;
  int count = 0;
  for (int n = 63; n <= 130; ++n) {
    for (int k = 0; k < 3; ++k) {
      for (int ld : {n, n + 11}) {
        worst = std::max(worst, check(n, ld, k));
        ++count;
      }
    }
  }
  for (int n : {511, 512, 513, 767, 768, 769, 799, 800, 801}) {
    worst = std::max(worst, check(n, n, n % 3));
    ++count;
  }
  std::printf("%s: %d reconstructions, maximum error / bound %.9g\n", label, count, worst);
}
}  // namespace

int main() {
  require(std::fesetenv(FE_DFL_ENV) == 0, "cannot set the default FP environment");
#ifdef EIGENCORE_LINUX_NEON
  check_update();
#endif
  check_solve();
  sweep("default");
#ifdef FE_DFL_DISABLE_DENORMS_ENV
  require(std::fesetenv(FE_DFL_DISABLE_DENORMS_ENV) == 0, "cannot enable subnormal flushing");
  sweep("flush to zero");
#endif
}

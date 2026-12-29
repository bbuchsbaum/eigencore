// Linux arm64. From the package root:
// c++ -O2 -std=c++17 -I"$(R RHOME)/include" benchmarks/check-arnoldi-projection.cpp -o projection
// ./projection
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>
#include "../src/arnoldi_projection.h"

#ifdef EIGENCORE_LINUX_NEON
namespace {
template<int width>
void check_panel(int n, const double* v, const double* x) {
  std::array<double, width> out, expected;
  arnoldi_projection::panel<width>(n, v, x, out.data());
  krylov::dots<width, 12>(n, v, x, expected.data());
  if (out != expected) throw std::runtime_error("The twelve-lane reduction changed");
}

void check_scalar(int n, const double* v, const double* x) {
  double out[8];
  arnoldi_projection::eight(n, v, x, out);
  for (int j = 0; j < 8; ++j) {
    double even = 0., odd = 0.;
    int i = 0;
    for (; i <= n - 2; i += 2) {
      even += v[i] * x[i];
      odd += v[i + 1] * x[i + 1];
    }
    if (i < n) even += v[i] * x[i];
    if (out[j] != even + odd) throw std::runtime_error("The even-odd reduction changed");
    v += n;
  }
}
}  // namespace
#endif

int main() {
#ifdef EIGENCORE_LINUX_NEON
  std::mt19937 rng(1409338);
  std::uniform_real_distribution<double> unif(-1., 1.);
  int count = 0;
  for (int base : {1, 377, 1024, 1985, 4087, 8132}) {
    for (int n = base; n < base + 24; ++n) {
      for (int scale : {-500, 0, 500}) {
        std::vector<double> v(n * 8), x(n);
        for (double& a : v) a = std::scalbn(unif(rng), scale);
        for (double& a : x) a = std::scalbn(unif(rng), -scale);
        check_scalar(n, v.data(), x.data());
        // The last columns end at the allocation boundary.
        check_panel<4>(n, v.data() + 4 * n, x.data());
        check_panel<1>(n, v.data() + 7 * n, x.data());
        count += 13;
      }
    }
  }
  std::printf("%d Arnoldi products matched the original reductions\n", count);
#else
  std::puts("Linux arm64 Neon required");
  return 77;
#endif
}

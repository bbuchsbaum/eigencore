// Linux arm64. Build at the root from the same headers as the package.
// c++ -std=c++17 -O2 -I"$(R RHOME)/include" benchmarks/check-arnoldi-rows.cpp -lopenblas -ldl -o rows
// OPENBLAS_NUM_THREADS=1 ./rows
// OPENBLAS_NUM_THREADS=4 ./rows fallback
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "../src/arnoldi_rows.h"

namespace {
void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

template <class T>
void check(int n, int exponent) {
  // Allocate exactly the number of elements charged by the solver.
  const double scale = std::scalbn(1., exponent);
  std::mt19937 gen(93291 + n);
  std::uniform_real_distribution<double> unif(-1., 1.);
  std::vector<double> A(n * n);
  std::vector<T> rows(n * n), x(n), y(n);
  for (int pass = 0; pass < 2; ++pass) {
    // In the first pass even the largest partial sum is an exactly
    // representable multiple of 1/256. The second uses rounded values.
    auto sample = [&]() { return pass ? unif(gen) : (int(gen() % 33) - 16) / 16.; };
    for (double& v : A) v = scale * sample();
    for (T& v : x) v = static_cast<T>(sample());
    std::fill(y.begin(), y.end(), std::numeric_limits<T>::quiet_NaN());
    arnoldi_rows::pack(n, A.data(), 1. / scale, rows.data(), n, true);
    arnoldi_rows::apply(n, rows.data(), x.data(), y.data());
    for (int i = 0; i < n; ++i) {
      T even = 0., odd = 0.;
      double ref = 0., bound = 0.;
      for (int j = 0; j < n; ++j) {
        const T entry = static_cast<T>(A[i + j * n] / scale);
        const double term = static_cast<double>(entry) * x[j];
        ref += term;
        bound += std::abs(term);
        if (j % 2) odd = std::fma(entry, x[j], odd);
        else if (j + 1 < n) even = std::fma(entry, x[j], even);
      }
      require(pass || y[i] == ref, "Wrong entry, ordering or scale");
      require(std::abs(ref - y[i]) <= 3 * n * std::numeric_limits<T>::epsilon() * bound,
              "Product outside the forward error bound");
#ifdef EIGENCORE_LINUX_NEON
      if (i < n - n % 16) {
        const T pair = even + odd;
        const T last = n % 2 ? static_cast<T>(A[i + (n - 1) * n] / scale) : T(0);
        const volatile T term = last * x[n - 1];
        require(y[i] == pair + term || y[i] == std::fma(last, x[n - 1], pair),
                "Unexpected order of the two fused dot products");
      }
#endif
    }
  }
}
// Compare the untransposed product with ordered scalar FMA. Exercise
// every final row length, the odd trailing column and changes of units.
void check_direct(int n) {
  std::mt19937 gen(730823 + n);
  std::uniform_real_distribution<double> unif(-1., 1.);
  const int exponent = (n % 3 - 1) * 500;
  std::vector<double> A(n * n), x(n), y(n);
  for (double& v : A) v = std::scalbn(unif(gen), exponent);
  for (double& v : x) v = std::scalbn(unif(gen), -exponent);
  std::fill(y.begin(), y.end(), std::numeric_limits<double>::quiet_NaN());
  arnoldi_rows::column_pairs(n, A.data(), x.data(), y.data());
  for (int i = 0; i < n; ++i) {
    double ref = 0.;
    for (int j = 0; j < n; ++j) ref = std::fma(A[i + j * n], x[j], ref);
    require(y[i] == ref, "Original column pair product differs from the scalar sum");
  }
}
}  // namespace

int main(int argc, char** argv) {
  if (argc == 2 && std::string(argv[1]) == "fallback") {
    require(!arnoldi_rows::supported(), "Unexpected use of packed rows");
    std::puts("BLAS fallback selected");
    return 0;
  }
  require(arnoldi_rows::supported(), "Use single-threaded arm64 OpenBLAS");
  int products = 0;
  for (int n = 512; n <= 527; ++n) {
    check<double>(n, 0);
    check<float>(n, (n % 3 - 1) * 230);
    products += 4;
  }
  for (int n : {384, 511, 819, 1024, 1237, 1448, 1449, 2047, 2048}) {
    if (n <= 1448) {
      check<double>(n, 0);
      products += 2;
    }
    if (n >= 512) {
      check<float>(n, (n % 3 - 1) * 230);
      products += 2;
    }
  }
  for (int n = 1449; n <= 1460; ++n) {
    check_direct(n);
    ++products;
  }
  for (int n : {1729, 2047, 2048}) {
    check_direct(n);
    ++products;
  }
  std::printf("Checked %d Arnoldi products on original rows\n", products);
}

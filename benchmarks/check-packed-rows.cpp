// c++ -std=c++17 -O2 -I"$(R RHOME)/include" benchmarks/check-packed-rows.cpp -o rows
// This tests the row layout and product directly, without starting R.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <random>
#include <vector>
#include "../src/krylov_sparse.h"

namespace {
std::vector<std::unique_ptr<char[]>> space;
size_t bytes;
int products;
void require(bool passed, const char* msg) {
  if (!passed) {
    std::fprintf(stderr, "%s\n", msg);
    std::exit(1);
  }
}
}  // namespace

// Stand in for the transient R allocator. Leave each allocation separate
// so a sanitizer can detect even a single padding overrun.
extern "C" char* R_alloc(size_t n, int size) {
  bytes += n * size;
  space.emplace_back(new char[n * size]);
  return space.back().get();
}

namespace {
template<class Rows, bool permute>
void check(CSCOperator& op, const std::vector<double>& input, bool exact) {
  const int n = static_cast<int>(op.cols);
  space.clear();
  bytes = 0;
  EigencoreWorkspace w{};
  Rows rows{&op, true};
  rows.group(n, &w, permute);
  require(w.allocation_count == static_cast<int64_t>(space.size()), "allocation count");
  require(w.bytes_allocated == static_cast<int64_t>(bytes), "byte count");
  const size_t limit = (1 + permute) * n * sizeof(int) +
    op.col_ptr[n] * (sizeof(double) + sizeof(int));
  require(bytes <= limit, "padding exceeded the original storage");
  std::vector<int> seen(n);
  std::vector<double> x(n), y(n);
  for (int i = 0; i < n; ++i) {
    const int j = rows.order[i];
    require(j >= 0 && j < n && ++seen[j] == 1, "row permutation");
    if (permute) require(rows.inverse[j] == i, "inverse permutation");
    x[permute ? i : j] = input[j];
  }
  for (int step = 0; step < 13; ++step) {
    std::fill(y.begin(), y.end(), std::numeric_limits<double>::quiet_NaN());
    rows.template product<permute>(x.data(), y.data());
    for (int j = 0; j < n; ++j) {
      // Read the original sparse columns in their original order. The
      // exact case uses signed powers of two and short integer inputs.
      double value = 0.;
      double size = 0.;
      for (int p = op.col_ptr[j]; p < op.col_ptr[j + 1]; ++p) {
        const int ix = permute ? rows.inverse[op.row_idx[p]] : op.row_idx[p];
        const double term = op.values[p] * x[ix];
        value += term;
        size += std::abs(term);
      }
      const double got = y[permute ? rows.inverse[j] : j];
      require(std::isfinite(got), "missing or non-finite result");
      const double eps = std::numeric_limits<double>::epsilon();
      require((exact && step == 0) ? got == value :
              std::abs(got - value) <= 32 * eps * size, "wrong packed product");
    }
    x.swap(y);
    ++products;
  }
}

void run(int n, int pattern, std::mt19937_64& gen) {
  std::vector<int> p(n + 1), idx;
  std::vector<double> values, input(n);
  const bool exact = pattern % 2 == 0;
  std::uniform_real_distribution<double> draw(-.5, .5);
  for (int j = 0; j < n; ++j) {
    input[j] = exact ? static_cast<int>(gen() % 129) - 64 : draw(gen);
    const int len = std::min(n, pattern == 0 ? 0 : pattern == 1 ? j % 24 :
      pattern == 2 ? (j % 7 ? 1 : 0) : pattern == 3 ? 7 :
      pattern == 6 ? 24 + (j % 2) : static_cast<int>(gen() % 23));
    const int first = static_cast<int>(gen() % (n - len + 1));
    for (int k = 0; k < len; ++k) {
      idx.push_back(first + k);
      values.push_back(exact ? ((gen() & 1) ? .125 : -.125) : draw(gen));
    }
    p[j + 1] = static_cast<int>(values.size());
  }
  CSCOperator op{n, n, idx.data(), p.data(), values.data(), {}};
  check<krylov::ShortRows, false>(op, input, exact);
  check<krylov::ArnoldiRows, false>(op, input, exact);
  check<krylov::ArnoldiRows, true>(op, input, exact);
}
}  // namespace

int main() {
  std::mt19937_64 gen(673911);
  for (int n : {1, 3, 4, 7, 8, 15, 16, 17, 31, 47, 255, 512, 513, 547, 1025, 2047, 4099})
    for (int pattern = 0; pattern < 7; ++pattern) run(n, pattern, gen);
  std::printf("Checked %d packed products including empty rows and unpadded tails\n", products);
}

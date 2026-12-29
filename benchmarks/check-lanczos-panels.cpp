// Linux or macOS arm64 with OpenBLAS. Exercise the production dispatch and layout.
// c++ -std=c++17 -O2 -I"$(R RHOME)/include" benchmarks/check-lanczos-panels.cpp -lopenblas -ldl -o panels
// OPENBLAS_NUM_THREADS=1 ./panels
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>
#include "../src/eigencore_operator.h"
#include "../src/lanczos_panels.h"

namespace {
void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

// Read a row of the original matrix. Group the entries before its
// diagonal square into four partial sums, then add the diagonal square
// and remaining columns. This never reads the packed triangle.
float reference(int n, int row, const double* A, double scale, const double* x) {
  auto entry = [&](int j) { return static_cast<float>(A[row + j * n] / scale); };
  const int start = row - row % 4;
  float sums[4] = {};
  int j = 0;
  for (; j < start; ++j)
    sums[j % 4] = std::fma(entry(j), static_cast<float>(x[j]), sums[j % 4]);
  float dot = 0;
  for (float s : sums) dot += s;
  // The four diagonal products follow the original reduction on the
  // selected provider, independently of compiler contraction flags.
  for (; j < std::min(start + 4, n); ++j) {
#if defined(__APPLE__) && defined(__aarch64__)
    dot = std::fma(entry(j), static_cast<float>(x[j]), dot);
#else
    const volatile float term = entry(j) * static_cast<float>(x[j]);
    dot += term;
#endif
  }
  for (; j < n; ++j)
    dot = std::fma(entry(j), static_cast<float>(x[j]), dot);
  return dot;
}

void check(int n, int exponent) {
  const double scale = std::scalbn(1., exponent);
  std::mt19937 rng(48297 + n);
  std::uniform_real_distribution<double> draw(-.5, .5);
  std::vector<double> A(n * n), x(n), y(n);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i <= j; ++i)
      A[i + j * n] = A[j + i * n] = scale * draw(rng);
  EigencoreWorkspace workspace{};
  lanczos_edge::Panels panels;
  const bool extended = n > 3452;
  require(panels.prepare(n, A.data(), scale, true, workspace, extended) && panels.fused,
          "expected a packed search");
  const int m = (n + 3) / 4 * 4;
  const int bytes = 4 * m * (m + 4) / 2;
  require(workspace.allocation_count == 1 && workspace.bytes_allocated == bytes &&
          bytes <= (extended ? 67 : 48) * 512 * 1024, "incorrect packed workspace");
  for (int rep = 0; rep < 2; ++rep) {
    for (double& value : x) value = draw(rng);
    panels.apply(n, x.data(), y.data());
    for (int i = 0; i < n; ++i)
      require(y[i] == scale * reference(n, i, A.data(), scale, x.data()),
              "packed product disagrees with scalar recurrence");
    for (int i = n; i < m; ++i)
      require(panels.x[i] == 0 && panels.y[i] == 0, "last square was not padded");
  }
}
}  // namespace

int main() {
  const bool linux_serial = krylov::linux_arm_serial();
  require(linux_serial || krylov::products() == krylov::Products::arm_openblas ||
          krylov::arm_reference(), "use a supported arm64 provider with one thread");
  // A small overlap at one end is provisional. The other end needs
  // another step, which exposes a nonpositive pivot at the first end.
  lanczos_edge::ShiftProbe upper{1.}, lower{1.};
  require(upper.advance(-.999999, 1e-7) && lower.advance(.999999, 1e-7) &&
          upper.overlap < 1e-7 && lower.overlap > 1e-7, "expected one small overlap");
  require(!upper.advance(1., .2), "a later pivot must override the early overlap");
  int count = 0;
  for (int n : {512, 513, 514, 515, 516, 517, 518, 519, 520, 521, 522, 523,
                767, 768, 769, 770, 771, 772, 773, 774, 775, 1023, 1024, 1025,
                1411, 1939, 2048, 2431, 3072, 3271, 3452, 3453, 3959, 4096}) {
    if (!linux_serial && n < 768) continue;
    check(n, (count % 3 - 1) * 250);
    ++count;
  }
  // No matrix access or allocation for paths below the threshold or over budget.
  static_assert(!lanczos_edge::Panels::needs_extension(3452) &&
                lanczos_edge::Panels::needs_extension(3453),
                "Unexpected 24 MiB boundary");
  static_assert(lanczos_edge::Panels::capacity(4096) * sizeof(float) == 67 * 512 * 1024,
                "Unexpected maximum padded triangle size");
  for (int n : {511, 1023, 3453, 3454, 4097}) {
    EigencoreWorkspace workspace{};
    lanczos_edge::Panels panels;
    require(!panels.prepare(n, nullptr, 1., n != 1023 && n != 3454, workspace, n > 3453) &&
            workspace.allocation_count == 0 && workspace.bytes_allocated == 0,
            "unexpected allocation");
  }
  std::printf("%d searches, %d scalar comparisons, five allocation limits passed\n",
              count, 2 * count);
}

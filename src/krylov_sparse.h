#ifndef EIGENCORE_KRYLOV_SPARSE_H
#define EIGENCORE_KRYLOV_SPARSE_H

#include <algorithm>
#include <cstdint>
#include "eigencore_common.h"
#include "native_operators.h"
#include "krylov_products.h"

namespace krylov {

// Arnoldi usually stores A^T. An exactly symmetric Lanczos input is
// already its own transpose. In either case, pack groups of short rows
// by length once per solve, retaining the summation order within a row.
template<int lanes, int tail, bool pad = false>
struct PackedRows {
  // Eligibility and accounting use the original row groups. On Linux
  // arm64, subdivide a group for two independent pairs of gathers.
#ifdef EIGENCORE_LINUX_NEON
  static constexpr int width = 4;
#else
  static constexpr int width = lanes;
#endif
  static constexpr int max_entries = pad ? 12 : 16;
  static_assert(lanes % width == 0, "Incomplete row group");

  CSCOperator* matrix;
  bool transposed;
  int ends[tail + 1] = {};
  int* order = nullptr;
  int calls = 0;
  double* values = nullptr;
  int* indices = nullptr;
  int* inverse = nullptr;

  void group(int n, EigencoreWorkspace* workspace, bool permute = false) {
    const int* p = matrix->col_ptr;
    order = reinterpret_cast<int*>(R_alloc(n, sizeof(int)));
    ++workspace->allocation_count;
    workspace->bytes_allocated += static_cast<int64_t>(n) * sizeof(int);
    auto bucket = [&](int j) { return std::min(tail, p[j + 1] - p[j]); };
    for (int j = 0; j < n; ++j) ++ends[bucket(j)];
    int start = 0;
    for (int& end : ends) {
      const int count = end;
      end = start;
      start += count;
    }
    for (int j = 0; j < n; ++j) order[ends[bucket(j)]++] = j;
    if (permute) {
      inverse = reinterpret_cast<int*>(R_alloc(n, sizeof(int)));
      for (int i = 0; i < n; ++i) inverse[order[i]] = i;
      ++workspace->allocation_count;
      workspace->bytes_allocated += static_cast<int64_t>(n) * sizeof(int);
    }
    // Carry a partial packet into the next length instead of handling
    // a scalar tail for every length. Each row keeps its original terms.
    if (pad) {
      for (int j = 0; j < tail; ++j) ends[j] -= ends[j] % lanes;
    }
    int count = 0;
    for (int len = 1; len < tail; ++len) {
      count += ((ends[len] - ends[len - 1]) / lanes) * lanes * len;
    }
    if (pad && count > p[n]) {
      // At most lanes-1 rows cross each length boundary. Leaving the
      // last packet scalar pays for all padding, even with empty rows.
      int last = tail - 1;
      while (last > 1 && ends[last] == ends[last - 1]) --last;
      for (int j = last; j < tail; ++j) ends[j] -= lanes;
      count -= last * lanes;
    }
    if (count == 0) return;
    values = reinterpret_cast<double*>(R_alloc(count, sizeof(double)));
    indices = reinterpret_cast<int*>(R_alloc(count, sizeof(int)));
    workspace->allocation_count += 2;
    workspace->bytes_allocated += static_cast<int64_t>(count) * (sizeof(double) + sizeof(int));
    int k = 0;
    for (int len = 1; len < tail; ++len) {
      const int start = ends[len - 1];
      const int stop = ends[len] - (ends[len] - start) % lanes;
      for (int i = start; i < stop; i += width) {
        for (int j = 0; j < len; ++j) {
          for (int r = 0; r < width; ++r) {
            const int row = order[i + r], pos = p[row] + j;
            const bool filled = !pad || pos < p[row + 1];
            const int col = filled ? matrix->row_idx[pos] : 0;
            values[k] = filled ? matrix->values[pos] : 0.;
            indices[k++] = permute ? inverse[col] : col;
          }
        }
      }
    }
  }

  template<bool permuted = false>
  void product(const double* x, double* y) const {
    const int* p = matrix->col_ptr;
    const int* idx = matrix->row_idx;
    const double* a = matrix->values;
    int i = 0, k = 0;
    for (int len = 0; len <= tail; ++len) {
      const int end = ends[len];
      if (len < tail) {
        const int stop = end - (end - i) % lanes;
        for (; i < stop; i += width) {
#ifdef EIGENCORE_LINUX_NEON
          float64x2_t sum[2] = {};
          for (int j = 0; j < len; ++j, k += width) {
            for (int r = 0; r < width; r += 2) {
              const float64x2_t pair = {x[indices[k + r]], x[indices[k + r + 1]]};
              sum[r / 2] += vld1q_f64(values + k + r) * pair;
            }
          }
          for (int r = 0; r < width; ++r)
            y[permuted ? i + r : order[i + r]] = sum[r / 2][r % 2];
#else
          double sum[width] = {};
          for (int j = 0; j < len; ++j, k += width) {
            for (int r = 0; r < width; ++r) {
              sum[r] += values[k + r] * x[indices[k + r]];
            }
          }
          for (int r = 0; r < width; ++r) y[permuted ? i + r : order[i + r]] = sum[r];
#endif
        }
        if (pad) continue;
      }
      for (; i < end; ++i) {
        const int row = order[i];
        double sum = 0.0;
        for (int j = p[row]; j < p[row + 1]; ++j)
          sum += a[j] * x[permuted ? inverse[idx[j]] : idx[j]];
        y[permuted ? i : row] = sum;
      }
    }
  }
};

template <class Rows>
inline int apply_rows(void* impl, EigencoreTranspose op,
                     int64_t block_cols, const double* X,
                     int64_t ldx, double alpha, double beta,
                     double* Y, int64_t ldy, EigencoreWorkspace* workspace) {
  auto* rows = static_cast<Rows*>(impl);
  CSCOperator* mat = rows->matrix;
  const int n = static_cast<int>(mat->cols);
  if (rows->transposed) {
    op = (op == EIGENCORE_TRANSPOSE_NONE)
      ? EIGENCORE_TRANSPOSE_ADJOINT : EIGENCORE_TRANSPOSE_NONE;
  }
  // Limit row indices and packed entries to 16 MiB. Short solves use
  // the ordinary CSC product throughout.
  const int nnz = mat->col_ptr[n];
  const int64_t bytes = static_cast<int64_t>(n) * sizeof(int) +
    static_cast<int64_t>(nnz) * (sizeof(double) + sizeof(int));
  if (op == EIGENCORE_TRANSPOSE_ADJOINT && block_cols == 1 &&
      workspace && ldx >= n && ldy >= n &&
      alpha == 1.0 && beta == 0.0 && n >= 512 && bytes <= (16 << 20) &&
      nnz <= static_cast<int64_t>(Rows::max_entries) * n && eigencore_thread_count() == 1) {
    // A discarded Arnoldi start can leave allocated rows behind.
    // Wait for the same product as on a cold search before using them.
    if (rows->calls < 16) ++rows->calls;
    if (rows->calls == 16) {
      if (!rows->order) {
        // Allocate once on R's transient stack. Unwind the solver's C++
        // buffers if any of the three R allocations fails.
        eigencore_unwind_protect([&]() {
          rows->group(n, workspace);
          return R_NilValue;
        });
      }
      rows->product(X, Y);
      return 0;
    }
  }
  return eigencore_csc_apply(mat, op, block_cols, X, ldx, alpha, beta, Y, ldy, workspace);
}

// Small irregular Arnoldi matrices benefit from shorter, padded packets.
// The two layouts have the same memory cap.
using ShortRows = PackedRows<16, 25>;
using ArnoldiRows = PackedRows<8, 21, true>;
constexpr auto apply_csc = apply_rows<ShortRows>;
constexpr auto apply_arnoldi_csc = apply_rows<ArnoldiRows>;

}  // namespace krylov
#endif

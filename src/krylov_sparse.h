#ifndef EIGENCORE_KRYLOV_SPARSE_H
#define EIGENCORE_KRYLOV_SPARSE_H

#include <algorithm>
#include <cstdint>
#include "eigencore_common.h"
#include "native_operators.h"

namespace krylov {

// Arnoldi usually stores A^T. An exactly symmetric Lanczos input is
// already its own transpose. In either case, pack groups of short rows
// by length once per solve, retaining the summation order within a row.
template<int lanes, int tail>
struct PackedRows {
  CSCOperator* matrix;
  bool transposed;
  int ends[tail + 1] = {};
  int* order = nullptr;
  int calls = 0;
  double* values = nullptr;
  int* indices = nullptr;

  void group(int n, EigencoreWorkspace* workspace) {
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
    // Store each packet in the order in which we read it. Leave long
    // rows and the incomplete last packet in their original locations.
    int count = 0;
    for (int len = 1; len < tail; ++len) {
      count += ((ends[len] - ends[len - 1]) / lanes) * lanes * len;
    }
    if (count == 0) return;
    values = reinterpret_cast<double*>(R_alloc(count, sizeof(double)));
    indices = reinterpret_cast<int*>(R_alloc(count, sizeof(int)));
    workspace->allocation_count += 2;
    workspace->bytes_allocated += static_cast<int64_t>(count) * (sizeof(double) + sizeof(int));
    int k = 0;
    for (int len = 1; len < tail; ++len) {
      for (int i = ends[len - 1]; i <= ends[len] - lanes; i += lanes) {
        for (int j = 0; j < len; ++j) {
          for (int r = 0; r < lanes; ++r) {
            const int pos = p[order[i + r]] + j;
            values[k] = matrix->values[pos];
            indices[k++] = matrix->row_idx[pos];
          }
        }
      }
    }
  }

  void product(const double* x, double* y) const {
    const int* p = matrix->col_ptr;
    const int* idx = matrix->row_idx;
    const double* a = matrix->values;
    int i = 0, k = 0;
    for (int len = 0; len <= tail; ++len) {
      const int end = ends[len];
      if (len < tail) {
        for (; i <= end - lanes; i += lanes) {
          double sum[lanes] = {};
          for (int j = 0; j < len; ++j, k += lanes) {
            for (int r = 0; r < lanes; ++r) {
              sum[r] += values[k + r] * x[indices[k + r]];
            }
          }
          for (int r = 0; r < lanes; ++r) y[order[i + r]] = sum[r];
        }
      }
      for (; i < end; ++i) {
        const int row = order[i];
        double sum = 0.0;
        for (int j = p[row]; j < p[row + 1]; ++j) sum += a[j] * x[idx[j]];
        y[row] = sum;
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
      nnz <= 12LL * n && eigencore_thread_count() == 1) {
    if (!rows->order && ++rows->calls == 16) {
      // Allocate once on R's transient stack. Unwind the solver's C++
      // buffers if any of the three R allocations fails.
      eigencore_unwind_protect([&]() {
        rows->group(n, workspace);
        return R_NilValue;
      });
    }
    if (rows->order) {
      rows->product(X, Y);
      return 0;
    }
  }
  return eigencore_csc_apply(mat, op, block_cols, X, ldx, alpha, beta, Y, ldy, workspace);
}

// Shorter packets leave fewer scalar rows in the small, irregular
// matrices used by Arnoldi. The two layouts have the same memory cap.
using ShortRows = PackedRows<16, 17>;
using ArnoldiRows = PackedRows<8, 21>;
constexpr auto apply_csc = apply_rows<ShortRows>;
constexpr auto apply_arnoldi_csc = apply_rows<ArnoldiRows>;

}  // namespace krylov
#endif

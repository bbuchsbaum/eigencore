// Direct partial eigensolves on real dense and CSC matrices that are block triangular
// after a simultaneous row/column permutation. Solve 1x1 and 2x2 blocks.
// For right vectors an unsolved complement can be excluded by a norm bound.
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <complex>
#include <vector>
#include "eigencore_common.h"
#include "real_norm.h"

namespace {
using Complex = std::complex<double>;

struct Triangular {
  int n;
  const int *row, *ptr;
  const double* x;
  int *order, *mate;
  double *diag, *off;
  int shift = 0;
  int *lo = nullptr, *hi = nullptr;

  // Sparse substitutions retain a scaled copy only for extreme inputs.
  // In dense storage rescale entries on demand to avoid a second matrix.
  template<bool dense, class Visit>
  void column(int j, Visit visit) const {
    if constexpr (dense) {
      const double* col = x + static_cast<R_xlen_t>(j) * n;
      const int end = hi[j];
      for (int i = lo[j]; i < end; ++i) {
        const double z = col[i];
        if (z != 0.) visit(i, shift ? std::scalbn(z, shift) : z);
      }
    } else {
      for (int p = ptr[j]; p < ptr[j + 1]; ++p) visit(row[p], x[p]);
    }
  }
};

// A closed column has no off-diagonal entry or one reciprocal neighbour
// that has no other outgoing arc. Put all such blocks last: the matrix
// then has the form [B 0; C D]. Right eigenvectors of D extend by zeros.
// There is no corresponding shortcut for the left side.
bool closed_columns(Triangular& A, std::vector<int>& roots,
                    std::vector<double>& mass, double& largest, int& width) {
  const int n = A.n;
  for (int j = 0; j < n; ++j) {
    if ((j & 4095) == 0) eigencore_check_interrupt();
    const int start = A.ptr[j], end = A.ptr[j + 1];
    if (end < start || end > A.ptr[n]) error("invalid triangular CSC pointers");
    int prev = -1;
    double sum = 0.0;
    for (int p = start; p < end; ++p) {
      const int i = A.row[p];
      if (i <= prev || i >= n) error("invalid triangular CSC row index");
      prev = i;
      sum += std::abs(A.x[p]);
    }
    if (!std::isfinite(sum)) return false;
    mass[j] = sum;
    largest = std::max(largest, sum);
    width = std::max(width, end - start);
    A.mate[j] = -2;
    if (end - start > 2) continue;
    A.mate[j] = -1;
    for (int p = start; p < end; ++p) {
      if (A.row[p] == j) A.diag[j] = A.x[p];
      else if (A.x[p] != 0) {
        A.mate[j] = A.mate[j] == -1 ? A.row[p] : -2;
        A.off[j] = A.x[p];
      }
    }
  }
  for (int j = 0; j < n; ++j) {
    const int h = A.mate[j];
    if (h == -1 || (h >= 0 && A.mate[h] == j)) {
      roots.push_back(j);
      mass[j] = 0.0;
    }
  }
  return true;
}

// If the absolute bound fails, recover cancellation on the diagonal of
// B^2. For each path j -> i -> j both factors are in B. The triangle
// inequality overcounts these terms by exactly twice the smaller total
// of the positive and negative products. Bound roundoff in the original
// units, even when the subtraction leaves almost nothing.
double signed_return_bound(const Triangular& A, const std::vector<double>& mass,
                           int j, int width, double sum) {
  if (width > 64) return sum;
  double pos = 0, neg = 0;
  for (int p = A.ptr[j]; p < A.ptr[j + 1]; ++p) {
    const int i = A.row[p];
    if (mass[i] == 0.0) continue;
    const int* end = A.row + A.ptr[i + 1];
    const int* back = std::lower_bound(A.row + A.ptr[i], end, j);
    if (back == end || *back != j) continue;
    const double product = A.x[p] * A.x[back - A.row];
    if (product > 0) pos += product;
    else neg -= product;
  }
  const double pad = 16.0 * (width + 1.0) * (DBL_EPSILON * sum + DBL_MIN);
  return std::min(sum, std::max(0., sum - 2 * std::min(pos, neg)) + pad);
}

// For j in B, mass[j] bounds its column sum, including C. If that
// bound is inconclusive, rho(B)^2 <= || |B|^2 ||_1 gives a second try.
// Zero weights on D remove C from the outer sum. Pad both positive sums
// for roundoff and require the same separation as for explicit roots.
double complement_bound(const Triangular& A, const std::vector<double>& mass,
                        int width, double cutoff) {
  const double pad = 1.0 + 8.0 * (width + 1.0) * DBL_EPSILON;
  const double first = *std::max_element(mass.begin(), mass.end()) * pad;
  if (first < cutoff) return first;
  double second = 0;
  for (int j = 0; j < A.n; ++j) {
    if (mass[j] == 0.0) continue;
    double sum = 0;
    for (int p = A.ptr[j]; p < A.ptr[j + 1]; ++p) {
      sum += std::abs(A.x[p]) * mass[A.row[p]];
    }
    if (sum >= cutoff * cutoff)
      sum = signed_return_bound(A, mass, j, width, sum);
    second = std::max(second, sum);
    if (second >= cutoff * cutoff) return first;
  }
  // An individual product may underflow even with an ordinary maximum
  // column mass. The absolute floor covers those lost contributions.
  return std::sqrt(second + (width + 1.0) * DBL_MIN) * pad;
}

// Trim each column at exact zeros. This both proves the orientation
// of ordinary triangular inputs and bounds later products on bands.
bool dense_ranges(Triangular& A, double& largest) {
  const int n = A.n;
  bool lower = true, upper = true;
  auto zeros = [](const double* x) {
    int any = 0;
    for (int k = 0; k < 16; ++k) any |= x[k] != 0.;
    return !any;
  };
  for (int j = 0; j < n; ++j) {
    if ((j & 127) == 0) eigencore_check_interrupt();
    const double* col = A.x + static_cast<R_xlen_t>(j) * n;
    int i = 0, end = n;
    while (i <= n - 16 && zeros(col + i)) i += 16;
    while (i < n && col[i] == 0.) ++i;
    while (end - i >= 16 && zeros(col + end - 16)) end -= 16;
    while (i < end && col[end - 1] == 0.) --end;
    A.lo[j] = i;
    A.hi[j] = end;
    A.diag[j] = col[j];
    if (i == end) continue;
    if (!real_norm::finite_scale(col + i, end - i, largest))
      error("matrix entries must be finite");
    lower &= i >= j - 1;
    upper &= end - j <= 2;
  }
  // The only entries across the diagonal must be isolated, mutual
  // neighbours. If this fails the graph test can still find a permutation.
  if (!lower && !upper) return false;
  std::fill(A.mate, A.mate + n, -1);
  for (int j = 0; j < n; ++j) {
    A.order[j] = lower ? j : n - 1 - j;
    if (j == 0) continue;
    const double* prev = A.x + (j - 1) * (n + 1LL);
    const double across = lower ? prev[n] : prev[1];
    if (across == 0.) continue;
    if (A.mate[j - 1] != -1 || (lower ? prev[1] : prev[n]) == 0.) return false;
    A.mate[j] = j - 1;
    A.mate[j - 1] = j;
  }
  return true;
}

// An off-diagonal entry A(i,j) is an arc j -> i. Peel a vertex with
// no predecessors or a pair whose only predecessors are each other.
// The XOR of the remaining predecessors identifies a sole predecessor
// without a second adjacency list. Larger cycles stop the peel.
template<bool dense>
bool triangular_order(Triangular& A, double& largest) {
  const int n = A.n;
  if constexpr (dense) {
    if (dense_ranges(A, largest)) return true;
  }
  std::vector<int> degree(n, 0);
  std::fill(A.mate, A.mate + n, 0);
  for (int j = 0; j < n; ++j) {
    if ((j & (dense ? 127 : 4095)) == 0) eigencore_check_interrupt();
    if constexpr (!dense) {
      if (A.ptr[j + 1] < A.ptr[j] || A.ptr[j + 1] > A.ptr[n])
        error("invalid triangular CSC pointers");
    }
    if constexpr (dense) {
      const double* col = A.x + static_cast<R_xlen_t>(j) * n;
      const int end = A.hi[j];
      for (int i = A.lo[j]; i < end; ++i) {
        const bool nz = col[i] != 0.;
        degree[i] += nz;
        A.mate[i] ^= nz ? j : 0;
      }
      if (col[j] != 0.) {
        --degree[j];
        A.mate[j] ^= j;
      }
    } else {
      int prev = -1;
      A.column<false>(j, [&](int i, double z) {
        if (i <= prev || i >= n) error("invalid triangular CSC row index");
        prev = i;
        if (!std::isfinite(z)) error("matrix entries must be finite");
        largest = std::max(largest, std::abs(z));
        if (i == j) {
          A.diag[j] = z;
        } else if (z != 0.0) {
          ++degree[i];
          A.mate[i] ^= j;
        }
      });
    }
  }
  int end = 0;
  auto enqueue = [&](int i) {
    if (degree[i] == 0) {
      A.order[end++] = i;
      A.mate[i] = -1;
      degree[i] = -1;
    } else if (degree[i] == 1) {
      const int j = A.mate[i];
      if (degree[j] == 1 && A.mate[j] == i) {
        A.order[end++] = i;
        A.order[end++] = j;
        degree[i] = degree[j] = -1;
      }
    }
  };
  for (int i = 0; i < n; ++i) enqueue(i);
  for (int t = 0; t < end; ++t) {
    const int j = A.order[t];
    if (dense && (t & 127) == 0) eigencore_check_interrupt();
    if constexpr (dense) {
      const double* col = A.x + static_cast<R_xlen_t>(j) * n;
      const int last = A.hi[j];
      // Most rows still have several predecessors. Update a group at
      // a time, revisiting only groups where a row has become eligible.
      constexpr int width = 32;
      for (int first = A.lo[j]; first < last;) {
        const int stop = first + std::min(width, last - first);
        int ready = 0;
        for (int i = first; i < stop; ++i) {
          const bool arc = (col[i] != 0.) & (degree[i] > 0);
          degree[i] -= arc;
          A.mate[i] ^= arc ? j : 0;
          ready |= arc & (degree[i] <= 1);
        }
        if (ready) for (int i = first; i < stop; ++i) {
          if (static_cast<unsigned>(degree[i]) <= 1) enqueue(i);
        }
        first = stop;
      }
    } else {
      A.column<false>(j, [&](int i, double z) {
        if (z == 0.0 || degree[i] < 0) return;
        A.mate[i] ^= j;
        if (--degree[i] <= 1) enqueue(i);
      });
    }
  }
  return end == n;
}

// Compute (a-d)^2/4 + bc. For opposite signs, nearly equal products
// can even give the wrong sign. Preserve the low bits of a-d as well
// by summing the four products exactly before rounding the result.
double block_discriminant(double a, double b, double c, double d) {
  const double half = (a - d) * .5, bc = b * c;
  const double disc = std::fma(half, half, bc);
  if (bc > 0 || std::abs(disc) > .5 * std::abs(bc)) return disc;

  // Grow a non-overlapping expansion with TwoSum. A product is its
  // rounded value plus the exact error recovered by the fused operation.
  double terms[8];
  int count = 0;
  auto add = [&](double x) {
    int kept = 0;
    for (int i = 0; i < count; ++i) {
      const double y = terms[i], s = x + y, z = s - x;
      const double err = (x - (s - z)) + (y - z);
      if (err != 0.) terms[kept++] = err;
      x = s;
    }
    terms[kept++] = x;
    count = kept;
  };
  auto product = [&](double x, double y) {
    const double xy = x * y;
    add(std::fma(x, y, -xy));
    add(xy);
  };
  product(.5 * a, .5 * a);
  product(.5 * d, .5 * d);
  product(-.5 * a, d);
  product(b, c);
  double sum = 0;
  for (int i = 0; i < count; ++i) sum += terms[i];
  return sum;
}

// Only the roots are needed, not a Schur rotation. A backward stable
// rotation can lose most of a small root relative to competing roots
// in other blocks. Compute that root from the compensated determinant.
bool block_roots(double a, double b, double c, double d,
                 double& x, double& y, double& u, double& v) {
  if (b == 0 || c == 0) return false;
  // The matrix has already been scaled below 1e70. For tiny entries
  // balance the off-diagonals and raise this block by a power of two.
  // Keeping nonzero exponents in [-448,448] leaves room for exact
  // product errors even at the bottom of the range.
  int shift = 0;
  if (std::abs(b) < 0x1p-448 || std::abs(c) < 0x1p-448 ||
      (a != 0 && std::abs(a) < 0x1p-448) || (d != 0 && std::abs(d) < 0x1p-448)) {
    const int eb = std::ilogb(b), ec = std::ilogb(c);
    const int balance = (ec - eb) / 2;
    int low = std::min(eb + balance, ec - balance);
    int high = std::max(eb + balance, ec - balance);
    for (double z : {a, d}) if (z != 0) {
      low = std::min(low, std::ilogb(z));
      high = std::max(high, std::ilogb(z));
    }
    shift = std::max(0, -448 - low);
    if (high + shift > 448) return false;
    a = std::scalbn(a, shift);
    b = std::scalbn(b, shift + balance);
    c = std::scalbn(c, shift - balance);
    d = std::scalbn(d, shift);
  }
  const double center = (a + d) * .5, disc = block_discriminant(a, b, c, d);
  if (disc < 0.) {
    x = u = center;
    y = std::sqrt(-disc);
    v = -y;
  } else {
    x = center + std::copysign(std::sqrt(disc), center);
    const double bc = b * c;
    const double det = std::fma(a, d, -bc) + std::fma(-b, c, bc);
    u = disc == 0. ? center : det / x;
    if (u == 0 && det != 0) return false;
    y = v = 0.;
  }
  if (shift) {
    for (double* root : {&x, &y, &u, &v}) {
      const double value = std::scalbn(*root, -shift);
      if (value == 0 && *root != 0) return false;
      *root = value;
    }
  }
  return true;
}

inline Complex read_entry(const Rcomplex& z) { return Complex(z.r, z.i); }

inline void write_entry(Rcomplex& z, Complex value) {
  z.r = value.real();
  z.i = value.imag();
}

// Matrix storage and the newly allocated vector do not alias.
inline void add_dense_column(const double* __restrict__ col, Rcomplex* __restrict__ v,
                             int len, double re, double im) {
  for (int i = 0; i < len; ++i) {
    v[i].r += col[i] * re;
    v[i].i += col[i] * im;
  }
}

// In reverse order v is still zero on the current diagonal block.
// Group products in independent lanes without touching any other RHS.
inline Complex dense_column_dot(const double* col, const Rcomplex* v, int len) {
  double re[8] = {}, im[8] = {};
  int i = 0;
  for (; i <= len - 8; i += 8) {
    for (int r = 0; r < 8; ++r) {
      re[r] += col[i + r] * v[i + r].r;
      im[r] += col[i + r] * v[i + r].i;
    }
  }
  for (int r = 1; r < 8; ++r) {
    re[0] += re[r];
    im[0] += im[r];
  }
  for (; i < len; ++i) {
    re[0] += col[i] * v[i].r;
    im[0] += col[i] * v[i].i;
  }
  return Complex(re[0], im[0]);
}

// In topological order the matrix is lower block triangular. Propagate
// contributions to later rows for A; gather from those rows in reverse
// order for A^T. Each side reads the original column layout.
template<bool dense>
bool substitute(const Triangular& A, int first, Complex lambda, bool left,
                const double* re, const double* im, Rcomplex* v) {
  const int n = A.n;
  std::fill(v, v + n, Rcomplex{});
  auto rhs = [&](int j) {
    if (!left) return read_entry(v[j]);
    if constexpr (dense) {
      if (!A.shift) {
        const int start = A.lo[j];
        const double* col = A.x + static_cast<R_xlen_t>(j) * n;
        return dense_column_dot(col + start, v + start, A.hi[j] - start);
      }
    }
    Complex sum = 0;
    A.column<dense>(j, [&](int i, double z) {
      if (i != j && i != A.mate[j]) sum += z * read_entry(v[i]);
    });
    return sum;
  };
  auto store = [&](int j, Complex z) {
    write_entry(v[j], z);
    if (left || z == Complex(0)) return;
    if constexpr (dense) {
      if (!A.shift) {
        // Apply one contiguous column, including interior zeros. Save
        // the two entries of this block, which are not part of the RHS.
        const double* col = A.x + static_cast<R_xlen_t>(j) * n;
        const int h = A.mate[j] < 0 ? j : A.mate[j];
        const Rcomplex keep = v[h];
        const int start = A.lo[j];
        add_dense_column(col + start, v + start, A.hi[j] - start, z.real(), z.imag());
        v[h] = keep;
        write_entry(v[j], z);
        return;
      }
    }
    A.column<dense>(j, [&](int i, double value) {
      if (i == j || i == A.mate[j]) return;
      v[i].r += value * z.real();
      v[i].i += value * z.imag();
    });
  };

  // The homogeneous recurrence gives zeros up to the source block.
  // Count from the corresponding end of the topological ordering.
  for (int pos = first; pos < n;) {
    if (dense && (pos & 127) < 2) eigencore_check_interrupt();
    const int j = A.order[left ? n - 1 - pos : pos];
    const int h = A.mate[j];
    const bool source = pos == first;
    pos += h < 0 ? 1 : 2;
    const Complex a = lambda - A.diag[j];
    if (h < 0) {
      const Complex q = source ? Complex(1) : rhs(j);
      if (q != Complex(0)) store(j, source ? q : q / a);
      continue;
    }
    // The local shifted system is [a, -b; -c, d].
    const double b = left ? A.off[j] : A.off[h];
    const double c = left ? A.off[h] : A.off[j];
    const Complex d = lambda - A.diag[h];
    if (source) {
      // Use the longer of two null vectors of the singular 2x2 block.
      if (std::max(std::abs(b), std::abs(a)) >= std::max(std::abs(c), std::abs(d))) {
        store(j, b); store(h, a);
      } else {
        store(j, d); store(h, c);
      }
    } else {
      const Complex u = rhs(j), w = rhs(h);
      if (u == Complex(0) && w == Complex(0)) continue;
      // Use the two roots already computed for this block. Evaluating
      // (lambda - a)(lambda - d) - bc can erase a small shift.
      const Complex det = (lambda - Complex(re[j], im[j])) *
                          (lambda - Complex(re[h], im[h]));
      if (det == Complex(0) || !std::isfinite(std::abs(det))) return false;
      store(j, (d * u + b * w) / det);
      store(h, (a * w + c * u) / det);
    }
  }
  // For blocks close to a source or sink most entries must be zero.
  // Keep contiguous access when a substantial part may be nonzero.
  const bool short_tail = n - first < n / 8;
  const int count = short_tail ? n - first : n;
  auto index = [&](int i) { return short_tail ? A.order[left ? i : first + i] : i; };
  const double norm = real_norm::norm(2LL * count, [&](int64_t i) {
    const Rcomplex& z = v[index(static_cast<int>(i / 2))];
    return (i & 1) ? z.i : z.r;
  });
  if (!(norm > 0.0) || !std::isfinite(norm)) return false;
  for (int i = 0; i < count; ++i) {
    Rcomplex& z = v[index(i)];
    z.r /= norm;
    z.i /= norm;
  }
  return true;
}

template<bool dense>
SEXP triangular_solve(int n, const int* row, const int* ptr, const double* x,
                      int k, int target, int sides, bool closed) {
  std::vector<int> order(n), mate(n), selected;
  std::vector<double> diag(n), off(n), mass;
  Triangular A{n, row, ptr, x, order.data(), mate.data(),
               diag.data(), off.data()};
  std::vector<int> lo, hi;
  if constexpr (dense) {
    lo.resize(n);
    hi.resize(n);
    A.lo = lo.data();
    A.hi = hi.data();
  }
  double largest = 0.0;
  int width = 0;
  if (closed) {
    mass.resize(n);
    if (!closed_columns(A, selected, mass, largest, width) ||
        selected.size() < static_cast<size_t>(k) ||
        largest < 1e-70 || largest > 1e70) return R_NilValue;
  } else {
    if (!triangular_order<dense>(A, largest) || largest == 0.0) return R_NilValue;
    selected.resize(n);
    for (int j = 0; j < n; ++j) selected[j] = j;
  }

  // Substitution uses 2x2 determinants. Normalize extreme entries by an
  // exact power of two and reject any loss in a mixed-scale matrix.
  int shift = 0;
  std::vector<double> scaled;
  if (largest < 1e-70 || largest > 1e70) {
    shift = -std::ilogb(largest);
    if constexpr (dense) {
      for (int j = 0; j < n; ++j) {
        if ((j & 127) == 0) eigencore_check_interrupt();
        const double* col = x + static_cast<R_xlen_t>(j) * n;
        for (int i = 0; i < n; ++i)
          if (std::scalbn(std::scalbn(col[i], shift), -shift) != col[i]) return R_NilValue;
      }
      A.shift = shift;
    } else {
      scaled.resize(A.ptr[n]);
      for (int p = 0; p < A.ptr[n]; ++p) {
        scaled[p] = std::scalbn(A.x[p], shift);
        if (std::scalbn(scaled[p], -shift) != A.x[p]) return R_NilValue;
      }
      A.x = scaled.data();
    }
    for (double& value : diag) value = std::scalbn(value, shift);
  }
  if (!closed) {
    for (int j = 0; j < n; ++j) {
      if (A.mate[j] < 0) continue;
      if constexpr (dense) {
        A.off[j] = std::scalbn(x[static_cast<R_xlen_t>(j) * n + A.mate[j]], shift);
      } else {
        for (int p = A.ptr[j]; p < A.ptr[j + 1]; ++p) {
          if (A.row[p] == A.mate[j]) {
            A.off[j] = A.x[p];
            break;
          }
        }
      }
    }
  }

  std::vector<double> re(n), im(n), key(n);
  int pairs = 0;
  for (int j : selected) {
    const int h = A.mate[j];
    if (h < 0) {
      re[j] = A.diag[j]; im[j] = 0;
    } else if (j < h) {
      ++pairs;
      if (!block_roots(A.diag[j], A.off[h], A.off[j], A.diag[h],
                       re[j], im[j], re[h], im[h])) return R_NilValue;
    }
    if (!std::isfinite(re[j]) || !std::isfinite(im[j])) return R_NilValue;
    switch (target) {
    case 0: key[j] = re[j]; break;
    case 1: key[j] = -re[j]; break;
    case 2: key[j] = im[j] == 0.0 ? std::abs(re[j]) : std::hypot(re[j], im[j]); break;
    case 3: key[j] = im[j]; break;
    default: key[j] = -im[j]; break;
    }
  }
  std::partial_sort(selected.begin(), selected.begin() + k, selected.end(), [&](int j, int h) {
    if (key[j] != key[h]) return key[j] > key[h];
    if (std::abs(re[j]) != std::abs(re[h])) return std::abs(re[j]) > std::abs(re[h]);
    return j < h;
  });
  double bound = 0;
  if (closed) {
    const double cutoff = key[selected[k - 1]] - std::sqrt(DBL_EPSILON) * largest;
    if (cutoff < 1e-70) return R_NilValue;
    bound = complement_bound(A, mass, width, cutoff);
    if (!(bound < cutoff)) return R_NilValue;
  }
  // A repeated or nearly coincident root can require a whole invariant
  // subspace. Retain the selected values for checking the Arnoldi solve
  // even when the structure does not permit simple substitution.
  bool separated = true;
  for (int r = 0; separated && r < k; ++r) {
    eigencore_check_interrupt();
    const int j = selected[r];
    const double gap = std::sqrt(DBL_EPSILON) * std::hypot(re[j], im[j]);
    for (int h : selected) {
      if (j != h && std::abs(re[j] - re[h]) + std::abs(im[j] - im[h]) <= gap) {
        separated = false;
        break;
      }
    }
  }
  // The record always contains the selected roots. No counts means
  // a tie. No vectors means planning only or an unsafe substitution.
  SEXP out = PROTECT(allocVector(VECSXP, closed ? 5 : 4));
  SET_VECTOR_ELT(out, 1, allocVector(CPLXSXP, k));
  for (int r = 0; r < k; ++r) {
    const int j = selected[r];
    const Complex value(std::scalbn(re[j], -shift), std::scalbn(im[j], -shift));
    if (!std::isfinite(std::abs(value)) || (value.real() == 0 && re[j] != 0) ||
        (value.imag() == 0 && im[j] != 0)) {
      UNPROTECT(1);
      return R_NilValue;
    }
    write_entry(COMPLEX(VECTOR_ELT(out, 1))[r], value);
  }
  if (!separated) {
    UNPROTECT(1);
    return out;
  }
  SEXP proof = PROTECT(allocVector(INTSXP, closed ? 2 : 1));
  INTEGER(proof)[0] = pairs;
  if (closed) INTEGER(proof)[1] = static_cast<int>(selected.size());
  SET_VECTOR_ELT(out, 0, proof);
  if (closed) SET_VECTOR_ELT(out, 4, ScalarReal(bound));
  if (sides == 0) {
    UNPROTECT(2);
    return out;
  }
  std::vector<int> position;
  if (!closed) {
    position.resize(n);
    for (int t = 0; t < n; ++t) position[order[t]] = t;
  }
  for (int side = 0; side < sides; ++side) {
    SET_VECTOR_ELT(out, side + 2, allocMatrix(CPLXSXP, n, k));
    Rcomplex* V = COMPLEX(VECTOR_ELT(out, side + 2));
    for (int r = 0; r < k; ++r) {
      eigencore_check_interrupt();
      const int j = selected[r];
      const Complex lambda(re[j], im[j]);
      Rcomplex* v = V + static_cast<R_xlen_t>(r) * n;
      if (r && A.mate[j] == selected[r - 1] && im[j] != 0.0) {
        if (closed) {
          // The previous vector is zero outside this same closed pair.
          Rcomplex zero;
          zero.r = 0.;
          zero.i = -0.;
          std::fill_n(v, n, zero);
          for (int i : {j, A.mate[j]}) write_entry(v[i], std::conj(read_entry(v[i - n])));
        } else {
          for (int i = 0; i < n; ++i) write_entry(v[i], std::conj(read_entry(v[i - n])));
        }
      } else {
        int first;
        if (closed) {
          // Only this block can contribute to its right eigenvector.
          first = A.mate[j] < 0 ? n - 1 : n - 2;
          order[first] = j;
          if (A.mate[j] >= 0) order[first + 1] = A.mate[j];
        } else {
          const int a = position[j], b = A.mate[j] < 0 ? a : position[A.mate[j]];
          first = side == 1 ? n - 1 - std::max(a, b) : std::min(a, b);
        }
        if (!substitute<dense>(A, first, lambda, side == 1, re.data(), im.data(), v)) {
          SET_VECTOR_ELT(out, 2, R_NilValue);
          SET_VECTOR_ELT(out, 3, R_NilValue);
          UNPROTECT(2);
          return out;
        }
      }
    }
  }
  UNPROTECT(2);
  return out;
}

SEXP csc_solve(SEXP i_, SEXP p_, SEXP x_, SEXP k_, SEXP target_,
               SEXP sides_, bool closed) {
  if (!isInteger(i_) || !isInteger(p_) || !isReal(x_) ||
      !isInteger(k_) || !isInteger(target_) || !isInteger(sides_) ||
      XLENGTH(k_) != 1 || XLENGTH(target_) != 1 || XLENGTH(sides_) != 1 ||
      XLENGTH(p_) < 2 || XLENGTH(p_) > INT_MAX || XLENGTH(i_) != XLENGTH(x_)) {
    error("invalid triangular CSC input");
  }
  const int n = LENGTH(p_) - 1, k = asInteger(k_);
  const int target = asInteger(target_), sides = asInteger(sides_);
  if (INTEGER(p_)[0] != 0 || INTEGER(p_)[n] != XLENGTH(i_) ||
      k < 1 || k > n || target < 0 || target > 4 || sides < 0 ||
      sides > (closed ? 1 : 2)) {
    error("invalid triangular CSC dimensions or controls");
  }
  return triangular_solve<false>(n, INTEGER(i_), INTEGER(p_), REAL(x_), k, target, sides, closed);
}
} // namespace

extern "C" SEXP eigencore_dense_triangular(SEXP x_, SEXP k_, SEXP target_, SEXP sides_) {
  EIGENCORE_ENTRY_BEGIN
  if (!isReal(x_) || !isMatrix(x_) || nrows(x_) != ncols(x_) ||
      !isInteger(k_) || !isInteger(target_) || !isInteger(sides_) ||
      XLENGTH(k_) != 1 || XLENGTH(target_) != 1 || XLENGTH(sides_) != 1)
    error("invalid dense triangular input");
  const int n = nrows(x_), k = asInteger(k_), target = asInteger(target_), sides = asInteger(sides_);
  if (static_cast<R_xlen_t>(n) * n != XLENGTH(x_) ||
      k < 1 || k > n || target < 0 || target > 4 || sides < 0 || sides > 2)
    error("invalid dense triangular dimensions or controls");
  const double* x = REAL(x_);
  // Two reciprocal neighbours force a block of order at least three.
  // Reject ordinary dense matrices before building any work arrays.
  // Only the full ordering can prove that substitution is possible.
  for (int j = 0; j < std::min(n - 2, 16); ++j) {
    const double* d = x + static_cast<R_xlen_t>(j) * (n + 1LL);
    if (d[1] != 0. && d[n] != 0. && d[2] != 0. && d[2LL * n] != 0.) return R_NilValue;
  }
  return triangular_solve<true>(n, nullptr, nullptr, x, k, target, sides, false);
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_csc_triangular(SEXP i_, SEXP p_, SEXP x_,
                                         SEXP k_, SEXP target_, SEXP sides_) {
  EIGENCORE_ENTRY_BEGIN
  return csc_solve(i_, p_, x_, k_, target_, sides_, false);
  EIGENCORE_ENTRY_END
}

extern "C" SEXP eigencore_csc_closed_blocks(SEXP i_, SEXP p_, SEXP x_,
                                            SEXP k_, SEXP target_, SEXP sides_) {
  EIGENCORE_ENTRY_BEGIN
  return csc_solve(i_, p_, x_, k_, target_, sides_, true);
  EIGENCORE_ENTRY_END
}

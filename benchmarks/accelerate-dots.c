/* macOS arm64 diagnostic for R's LP64 libRlapack. Only linked into the
   private test library created by check-accelerate-dots.R.
   gfortran expects the result in registers. Accelerate's Fortran entry
   points take a leading output pointer. Use the explicit CBLAS interface. */
#define ACCELERATE_NEW_LAPACK 1
#include <Accelerate/Accelerate.h>
#include <complex.h>
#include <stdatomic.h>

_Static_assert(sizeof(__LAPACK_int) == 4, "requires LP64 Accelerate");
typedef double _Complex z;
static atomic_uint conjugated, ordinary;

void eigencore_dot_counts(double *c, double *u) {
  *c = atomic_load(&conjugated);
  *u = atomic_load(&ordinary);
}

z r_dotc(const int *, const z *, const int *, const z *, const int *)
  __asm__("_zdotc_");
z r_dotu(const int *, const z *, const int *, const z *, const int *)
  __asm__("_zdotu_");

z r_dotc(const int *n, const z *x, const int *sx, const z *y, const int *sy) {
  z out = 0.;
  atomic_fetch_add_explicit(&conjugated, 1, memory_order_relaxed);
  if (*n > 0) cblas_zdotc_sub(*n, x, *sx, y, *sy, &out);
  return out;
}

z r_dotu(const int *n, const z *x, const int *sx, const z *y, const int *sy) {
  z out = 0.;
  atomic_fetch_add_explicit(&ordinary, 1, memory_order_relaxed);
  if (*n > 0) cblas_zdotu_sub(*n, x, *sx, y, *sy, &out);
  return out;
}

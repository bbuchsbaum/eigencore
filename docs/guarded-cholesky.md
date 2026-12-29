# Checking one extreme eigenpair with a guarded Cholesky factor

The single-vector Lanczos path can use one factor to refine its vector
and bound the next eigenvalue. For a largest-magnitude request it must
also exclude roots at the opposite end. The two tests use the same shift.
Only the chosen end gets a rank-one update.

[The native search](../src/lanczos_edge.h) can try the guarded calculation
for 512 to 3,072 rows within its existing factorization budget. It supports
Accelerate, OpenBLAS and R's reference BLAS on Apple silicon, and
single-threaded OpenBLAS on Linux arm64 with Neon. The tolerance
must lie between 1e-10 and 1e-6 and the operator norm estimate between
1e-6 and 1e6. The fast path requires
round-to-nearest arithmetic and the package's double matrix-vector and
matrix-matrix BLAS routines to come from the same library.
It changes no BLAS settings. Each unsuccessful test retries that end in
double precision. All other providers use the ordinary double factor.

On Linux, the solver checks that the OpenBLAS thread counter belongs
to the same loaded library as the double Cholesky routine it would replace.
That library can differ from the one providing the matrix products.
The single matrix-vector product must come from the same BLAS as
`DGEMV`, `DSYMV` and `DGEMM`. The [leading-vector search](dense-edge-search.md)
and the factorization use the same binding check. Both read the current
thread count. A missing binding or a count other than one keeps the
ordinary products and the double factor.

## Why the count still holds

Write the test matrix as $H = M - sI + bxx^T$, with $M = A$ or $-A$.
The opposite tail uses $b=0$. For any unit vector perpendicular to $x$
the rank-one term vanishes. If $H$ is positive definite to within an
error $\delta$, at most one eigenvalue of $M$ lies below $s-\delta$.
When $b=0$ the same argument covers every vector and excludes the whole
tail. The final residual on the original matrix must locate the returned
root strictly below this threshold in the chosen ordering.

### Single-precision factors on Accelerate

[The single-precision route](../src/rounded_cholesky.h) uses Apple's
[LP64 LAPACK interface](https://developer.apple.com/documentation/accelerate/lapack-functions)
for diagonal blocks. It requires the single products and triangular solve
to resolve to the same Accelerate BLAS as the double products. Missing
routines leave the double path in charge.

For block width $w$ (128 or 96), let $p=\lceil n/w\rceil$, $u=2^{-24}$
and $c=1.02(w+p+4)u$. The algorithm proposes a positive allowance $g$
from the centered Frobenius norm and estimated edge scale. It tries the
smaller block if the projected gap cannot accommodate twice the first
allowance. If neither fits, or the opposite end appears too close, that
test runs in double. These are scheduling decisions. The test below
determines whether any computed factor is usable.

Form $H-gI$ in double and cast each entry once. Factor a diagonal block,
solve for its panel, and compute each trailing product separately, starting
at zero. Subtract that product from the running triangle once. Accumulating
directly into the running triangle could round its existing entries once
per inner step.

To see the error bound, consider one entry of the lower triangle.
At the block where it is factored or solved, the standard componentwise
backward error is bounded by $\gamma_{w+1}$ times the corresponding
absolute product, where $\gamma_j=ju/(1-ju)$. This uses the conventional
arithmetic model for [triangular solves and Cholesky factorization](https://www.tuhh.de/ti3/paper/rump/JeaRu13a.pdf#page=11).
Earlier blocks each supply a dot product of length at most $w$.
For a stored update $z'=\mathrm{fl}(z-\widehat q)$, recover the input as
$z=\widehat q+z'/(1+\epsilon)$ with $|\epsilon|\le u$.
Expanding backwards multiplies any one contribution by at most $p-1$
such inverse factors and one more for the initial cast. This gives
$\gamma_{w+p+4}$ as a conservative coefficient, with room for the
diagonal operations. Reflecting the computed triangle preserves this
entrywise bound.

Let $L$ be the returned factor and $e$ the vector of ones. Compute in
double the row sums $r=|L|(|L|^T e)$. The symmetric error has spectral
norm bounded by its maximum absolute row sum. The test therefore requires

$$
  \mathtt{rounded\_factor\_bound}
  = c\max_i r_i + 10^{-20} \le g.
$$

The factor 1.02 covers the denominator and double summation errors.
Reject pivots $L_{ii}\le10^{-12}$ and absolute column sums $\ge10^8$.
A flushed single operand in an absolute product can contribute at most
$10^8\cdot 2^{-126}$ per term. Even with two operands and $3072^2$
terms per row, the additive allowance covers these and subnormal
intermediate results. In the triangular equations a flushed quotient
is charged after multiplication by its pivot.

Consequently $LL^T=(H-gI)+E$ with $\|E\|_2\le g$, apart from double
formation errors. Hence $H=LL^T+gI-E$ is positive semidefinite up to
those double errors. The R check also requires the recorded bound to fit
the allowance. Failure at any stage retries that end from the original
matrix in double.

### Packed factor on OpenBLAS and the reference BLAS

The [local kernel](../src/guarded_cholesky.h) keeps the same single-precision
triangle and uses blocks of $w=32$. The panel solve packs eight rows
together so one buffer supplies both sides of each eight by eight product.
A short group gets private zero padding. Only the lower triangle is read
or modified.

On macOS and Linux arm64 with NEON, four consecutive columns of the
panel solve share each previous column of the packed factor. The kernel
finishes them in triangular order. Each entry still has the same
subtractions in sequence, then one multiplication by a reciprocal.
The [standalone check](../benchmarks/check-packed-cholesky.cpp)
reconstructs known right-hand sides at five strides. Both copies of
the answer and the surrounding padding must match exactly.

On Linux arm64, four groups of four vector registers accumulate the
four quadrants of the product. Each fused multiply-add visits the next
column in panel order. The kernel finishes all 32 terms before subtracting
once from the triangle. The test also compares each lane with a scalar
fused dot product and checks the padding.

Inverse iteration uses the single-precision matrix-vector product from
the same BLAS library. When R's reference BLAS lacks that routine,
a local forward and backward substitution supplies the correction.
The acceptance test still measures the residual in double on the
original matrix.

The order of the packed arithmetic lets us count the roundings more
closely. Number the columns of $L$ from zero. For column $j$, write
$b_j=\lfloor j/w\rfloor$, $t=j\bmod w$, and use

$$
m_j=b_j+\max(t,w-t)+4.
$$

Consider any contribution $L_{ij} L_{kj}$ to the reconstructed matrix.

* If both rows are in later blocks, this product entered a sum initialized
  at zero. There are at most $w-t$ rounded additions from its inclusion
  to the end of the sum, plus one rounding of the multiplication.
* If one row is in the block of column $j$, reconstruct the diagonal
  factorization or triangular equation backwards. For an earlier product
  subtracted from a running residual, undo the preceding $t$ subtractions
  and allow one rounding of that product. For the final product,
  undo $t$ subtractions and two roundings. These are the reciprocal and
  multiplication for a solve. For a diagonal entry the rounded square
  root occurs twice in the squared pivot.

In either case, expansion back to the double input crosses $b_j$
earlier panel updates and one cast. A fused multiply-add uses no more
roundings. The coefficient $\gamma_{m_j}$ thus bounds the relative
error on this contribution, apart from underflow. This argument
requires the specified order within each sum. The kernel is disabled
under fast math. A residual flushed before scaling by a reciprocal
contributes its unscaled error when the triangular equation is
reconstructed by multiplying by the pivot. If the result is flushed
after scaling, its error is charged after multiplication by the pivot,
as in the earlier underflow allowance.

The [factor inspection](../src/rounded_cholesky.h) uses the same pivot,
column-sum and underflow checks as above. In double precision it computes

$$
  \mathtt{rounded\_factor\_bound} =
    1.02 u \max_i \sum_j m_j |L_{ij}| \sum_k |L_{kj}| + 10^{-20}.
$$

Again this upper bound on the error must be at most $g$. The preliminary
choice of $g$ uses a typical column position to predict cost. If the
projected gap looks too small for the allowance, the solver can go
straight to double precision. Each tail has to pass its own test.

### Remaining double errors

[The inertia check](../R/completeness_inertia.R) retains the double
formation and triangular factor bounds. It adds an allowance for rounding
up to two double subtractions per update. For $p=\lceil n/w\rceil$
with $w=32$ on OpenBLAS or the reference BLAS, the additional bound is

$$
2\gamma^{(64)}_{2p}\big[
 \sqrt n(\|A\|_1+|s|+d) + b\|x\|_2^2 + 2\|L\|_F^2
\big],
$$

where the double bound uses R's machine epsilon, $d$ is the initial
allowance $g$, and $L$ is the computed factor.
The first two terms cover the input and allowances. The panel products
are bounded in sum by twice the squared Frobenius norm of the factor
because the panels occupy disjoint parts of $L$. For two tails the check
uses the larger bounds. The proof requires the final margin to exceed the
combined error. Otherwise the ordinary count runs.

## Refinement and diagnostics

The guarded factor is a preconditioner. Each correction uses the original
double residual and removes the component of the correction parallel
to the preliminary vector. Anderson acceleration uses up to seven
differences between successive corrections. Two orthogonalization
passes keep the small least-squares problem in QR form. A dependent or
stalled correction retries the ordinary double factor and inverse iteration.

The restart record reports guarded attempts, retained guarded factors,
total factorizations, inverse solves and fresh residual checks. When the
certificate reuses a guarded factor, it also records the diagonal allowance
and the additional double update bound. The [regression test](../tests/testthat/test-lanczos-edge.R)
uses a known cosine basis and nearly tied opposite ends to check the
selected vector, cutoff, fallback and work counts. A separate case puts
the leading eigenvector on the last coordinate for each possible short
tile. [Additional checks](../benchmarks/check-rounded-cholesky.R)
construct known spectra at the panel boundaries and compare the returned
vectors with the assigned eigenvectors. The [storage check](../tests/testthat/test-lanczos-performance.R)
counts the panel, row sums and search workspace separately.

The [standalone reconstruction check](../benchmarks/check-packed-cholesky.cpp)
builds the local kernel even on machines where the solver would use
another route. It reconstructs the error by compensated
summation in double precision and compares the maximum absolute row
sum against the bound. It also checks untouched storage, unusable factors and,
where supported, arithmetic with subnormals flushed to zero. From the
repository root, run

```sh
c++ -std=c++17 -O2 -I"$(R RHOME)/include" benchmarks/check-packed-cholesky.cpp -o /tmp/check-packed
/tmp/check-packed
```

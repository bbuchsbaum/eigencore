# Checking one extreme eigenpair with a guarded Cholesky factor

The single-vector Lanczos path can use one factor to refine its vector
and bound the next eigenvalue. For a largest-magnitude request it must
also exclude roots at the opposite end. The two tests use the same shift.
Only the chosen end gets a rank-one update.

[The native search](../src/lanczos_edge.h) tries the guarded calculation
on Apple silicon with Accelerate or OpenBLAS for 768 to 3,072 rows,
within its existing factorization budget. The tolerance must lie between 1e-10 and 1e-6 and
the operator norm estimate between 1e-6 and 1e6. The fast path requires
round-to-nearest arithmetic and the package's double matrix-vector and
matrix-matrix BLAS routines to come from the same library.
It changes no BLAS settings. Each unsuccessful test retries that end in
double precision. All other providers use the ordinary double factor.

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

### Mixed panel updates on OpenBLAS

[The block update](../src/guarded_cholesky.h) factors each diagonal
block and solves for its rectangular panel $B$ in double precision. It
rounds $B$ to single precision and computes 12 rows by 6 columns of
$BB^T$ at a time. Each dot product starts at zero. The routine subtracts
the resulting entries directly from the lower triangle in double
precision. This requires one 96-column float buffer for the panel.
The last tile reads zero padding and writes only existing entries on
or below the diagonal.
For the lower triangle reflected symmetrically, write the result as
$BB^T+E$. With $w\le96$ panel columns, $u=2^{-24}$ and
$\gamma_j=ju/(1-ju)$, the [standard dot product bound](https://eprints.maths.manchester.ac.uk/2849/1/paper_eprint.pdf#page=16)
gives $|E|\le\gamma_{w+2}|B||B|^T$ apart from underflow. Two of the
roundings cover conversion of the operands.

For each row the implementation subtracts an additional diagonal amount

$$
D_{ii}=1.01(w+2)u\sum_k |B_{ik}|\sum_j |B_{jk}|+10^{-21}.
$$

The factor 1.01 covers the denominator and double summations. The panel
column sums must be below $10^8$. Even if single-precision subnormals
flush to zero, at most $3072\cdot96$ products per row can each lose two
input terms of size at most $10^8\cdot2^{-126}$ and subnormal intermediate
results. The additive allowance covers their sum. Thus $D+E$ is
symmetric diagonally dominant with nonnegative diagonal. It is positive
semidefinite, so the updated trailing matrix is smaller in the
positive semidefinite order. Every local allowance embeds in the original
matrix on its trailing indices. Their sum preserves the same inequality.

### Remaining double errors

[The inertia check](../R/completeness_inertia.R) retains the double
formation and triangular factor bounds. It adds an allowance for rounding
up to two double subtractions per update. For $p=\lceil n/w\rceil$
with $w=96$ on OpenBLAS, the additional bound is

$$
2\gamma^{(64)}_{2p}\big[
 \sqrt n(\|A\|_1+|s|+d) + b\|x\|_2^2 + 2\|L\|_F^2
\big],
$$

where the double bound uses R's machine epsilon, $d$ is the sum of the
largest diagonal allowances across panels or the initial allowance $g$,
and $L$ is the computed factor.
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
counts the panel, row allowances and search workspace separately.

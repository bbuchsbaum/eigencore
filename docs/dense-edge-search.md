# Dense leading-vector search

The automatic scalar Lanczos trial in [lanczos_edge.h](../src/lanczos_edge.h)
is used for an exactly symmetric double matrix and one requested eigenvector.
It keeps the cold random vector generated in
[reference_lanczos.R](../R/reference_lanczos.R). User starts, restart spaces,
explicit methods and requests with certification disabled bypass this trial.

## Step and memory limits

The [automatic plan](../R/problem.R) allows up to 192 basis vectors
below 2,048 rows and 320 from 2,048 through 32,768 rows. Extra basis
columns cost at most 8 MiB per array. For example, at 4,096 rows this
allows 256 columns above the original 23. The ordinary solver uses the
same basis limit if the trial fails.

The scalar recurrence normally shares its step limit across restarts.
At 2,048 to 4,096 rows, an unfactored search with room for at least
256 vectors can switch to a short recurrence for the correction.
Together, the initial search and these corrections can use 384 steps.
The correction stores five work vectors and eight nearby directions.
It does not append a basis vector at each step.

The packed triangle normally costs at most 24 MiB. With no factorization
and room for at least 256 steps, the trial can pack through order 4,096,
up to 33.5 MiB with padding. Two cases can justify the extra space.
A diffuse spectrum can require many products. On Linux arm64, a
concentrated spectrum can also repay the copy even in a short search.
If packing is unavailable the recurrence uses double products.

## Checking the input

For an immediate `eig_partial()` on a plain square double matrix of order
512 or more, the solver can compare each group of 128 columns with its
transpose while [computing the matrix identity](../src/identity_hash.cpp).
The first off-diagonal pair and the first diagonal block can rule this out
early. Only a finite, exactly symmetric matrix keeps the proposed identity
and column statistics. The digest has the same input order and attributes
as the ordinary operator identity. There is no cache shared across inputs.

For every eight rows the scan processes two rounds of four identity
words in their original order. On Linux arm64 with Neon, the [transpose
check](../src/dense_symmetry.h) compares two rows with eight columns
at once. It subtracts each two-by-two square from the transpose of
its partner. Both signs of zero compare equal. Two matching infinities
produce a nonfinite difference and fail the check. The same check
also protects the triangle selected by `eigs_sym()`.

After a mismatch, the [relative test](../src/dense_symmetry.h) skips only
columns already verified exactly. It still takes the largest absolute
entry over the whole matrix. A matrix within the relative tolerance can
be classified as Hermitian, but only exact symmetry enables the scalar
trial. The separate `as_operator()` and `eigen_problem()` constructors
still defer identity resolution.

An unequal first pair can also avoid a separate validation pass.
The identity scan computes the matrix one-norm from absolute column
sums. This bounds the largest absolute entry. If the difference exceeds
twice the one-norm times the ordinary relative tolerance, the matrix
must be general. The factor of two leaves room for rounding. This
decision also requires finite sums for every column. If the bound
does not settle the question, the ordinary global test decides.
When the pair and the first and last diagonal entries already show
that the bound cannot settle it, the solver goes straight to that test.

## When to pack the matrix

The search can multiply a packed triangle in single precision. The ordinary
choice is to take two double products first. They can expose a small invariant
subspace or enough separation to skip packing entirely.

Let $c$ be the mean of the diagonal, $F$ the inflated Frobenius norm of
$A-cI$, and $b$ the maximum Euclidean column norm of $A$. If the following
conditions hold, the search can usually pack from the first product.

- The matrix has at least 1,024 rows and the iteration limit is at least 14.
- $2 F / \sqrt n < b < 0.2 F$.
- $|c| \sqrt n < 0.5 F$.

The largest column is then relatively long compared with the average
column, but accounts for little of the total energy by itself. The shift
test avoids confusing a large scalar shift with a dominant direction.

For largest magnitude without a factorization budget, the first two
products always use double precision. If they have yet to isolate the
edge, there are two reasons to pack.

- Under the three conditions above, require
  $\sqrt{(d_2-c)^2+e_2^2} > 0.35 F$. Here $d_2$ is the second Lanczos
  diagonal and $e_2$ is the next residual norm. This estimates how much
  of the centered matrix the second direction captures, omitting the
  component along the first direction.
- On the longer route, if $b\sqrt n \leq 2 F$ and
  $|c|\sqrt n < 0.5 F$, packing also requires an independent
  [check of both ends](#checking-both-ends-after-a-packed-correction)
  before accepting a pair on probe evidence.

Above the usual 24 MiB limit, a diffuse search requires
$|d_2-c|+e_2 < 0.15 F$ after the first two products. For a concentrated
spectrum at orders 3,453 through 4,096, a largest or smallest algebraic
request on single-threaded Linux arm64 OpenBLAS can take a different
route. It makes three double products, then finds the requested extreme
Ritz value $t$ of the three-by-three tridiagonal. Let $s=1$ for the
largest and $s=-1$ for the smallest. The trial packs from product four
only if that projection succeeds and

$$
\sqrt{2}\,s(t-c) > 1.01 F.
$$

This predicts the cost of the remaining iterations. It cannot certify
the result. A close pair can give the first projection little evidence
of a dominant direction, in which case the same recurrence continues in
double precision. The Rayleigh quotient, residual and any auxiliary
eigenvalue intervals use the original doubles.

On Apple silicon the packed search normally starts at 1,024 rows.
Accelerate, OpenBLAS and R's reference BLAS can pack from 768 rows
if the first two double products suggest a longer search. Accelerate
uses pairs of matrix-vector products on aligned 128-column panels.

On Linux arm64 with [single-threaded OpenBLAS](guarded-cholesky.md),
the trial uses `DSYMV` on the upper triangle for double products. It
can pack from 512 rows if the trial permits at least 14 steps and
$|d_2-c|+e_2 < 0.15 F$. Below 768 rows, a shorter trial stays in
double. The first two products remain in double below 1,024 rows.
Other Linux configurations keep the ordinary BLAS products and the
1,024-row threshold.

On these packed OpenBLAS paths and on Apple silicon with R's reference
BLAS, each 4-by-4 square above the diagonal contributes to both halves
of the product from one set of loads. The [packed layout](../src/lanczos_panels.h)
interleaves adjacent groups of four columns. Two squares at the same
height share the input rows and update the output rows in column order.
Each column keeps four partial sums. The diagonal squares are stored in
full and only the last group can need padding. This uses the same space
as a single group at a time. The [standalone check](../benchmarks/check-lanczos-panels.cpp)
compares the entire product with a scalar calculation, including the
provider's rounding of each diagonal square.

## Counting other roots before factoring

Suppose the leading eigenvalue and a second hypothetical eigenvalue in
the requested tail would have distances of at least $a$ and $b_2$ from
$c$. Each disjoint interval outside that tail that encloses another
eigenvalue contributes a separate lower bound $d_i$ on its distance
from $c$. The identity $\sum_j (\lambda_j-c)^2 = \|A-cI\|_F^2$ rules
out the second extreme if

$$
\sqrt{a^2+b_2^2+\sum_i d_i^2} > 1.01 F.
$$

Here $F$ is the inflated bound used in the final test. For a magnitude
request, $b_2$ covers either sign. The final test uses up to eight
interior intervals. Each radius includes twice the residual on the
original matrix and a rounding allowance. Intervals must be strictly
disjoint, lie outside the counted tail and exclude the center. The
[completeness check](../R/completeness_inertia.R) repeats these tests
independently of the projected spectrum.

The search usually tries the small projected problem after 10 and 14
steps. When the estimated leading distance is between $0.55F$ and
$0.70F$, it can try every four steps up to step 26 within the existing
iteration limit. It projects out the existing Lanczos basis while
searching for distinct interior directions. Since the two calls to
`DSTEVR` can round the leading root differently, the search excludes
the selected endpoint by its index. The projected values guide the
order and amount of work. Only fresh products in double precision
supply intervals. A failed count leaves the ordinary fallback available.

## A weak starting component

Suppose the starting vector barely sees the leading root. Once the
bulk of the spectrum has been suppressed, a unit vector can lie almost
entirely along the second eigenvector. In a mixture of two orthogonal
eigenvectors with coefficients $a$ and $b$, the residual at the
Rayleigh quotient has norm $|ab|$ times the gap. This can be small
even when the wrong component dominates. A short search of the
orthogonal complement can also miss the leading root.

Let $t$ be the requested tolerance and $u$ be double epsilon.
Without a factorization budget the automatic trial first aims for
$t_0 = \min(t, \max(128u, t/64))$. If a norm proof cannot exclude
another extreme, the search target becomes
$\min(t_0, \max(16u,t_0/16384))$, about $9.54\times10^{-15}$ for
$t=10^{-8}$. The ordinary solver uses the same tighter target on
a retry. The public certificate still tests the requested tolerance.
The stricter internal target reduces the risk of reporting the
second root. A finite probe can still miss a leading root.

A packed search can restart from the residual computed on the
original matrix near a relative projected residual of $10^{-6}$ and
again near $5\times10^{-11}$. Each correction requires a sufficiently
separated projected root or a norm bound.

## Reusing directions during the correction

On the longer route the [correction](../src/lanczos_correction.h)
can reuse eight Ritz directions next to the selected end of the
first projection. Take $s=1$ for the upper end or $s=-1$ for the
lower. Given a unit vector $x$ with Rayleigh quotient $\theta$, put
$P=I-xx^T$. On the orthogonal complement of $x$, solve approximately

$$sP(\theta I-A)P z = sP(Ax-\theta x).$$

The other Ritz vectors are projected off $x$ and normalized. For
each such direction $q_i$ with Ritz value $\lambda_i$, add
$\max(0, |\theta-c|/[s(\theta-\lambda_i)]-1)q_iq_i^T$ to the identity
preconditioner. The trial requires every denominator to be positive.
The preconditioner stays positive definite even if the directions
lose mutual orthogonality.

Conjugate gradients uses the packed matrix for the inner products
with $A$. Each pass normalizes $x+z$ and recomputes both $\theta$ and
the residual on the original matrix. At most three passes share the
step allowance. Nonpositive curvature, stagnation or an exhausted
budget returns control to the ordinary solver with the original start.

## Checking both ends after a packed correction

A correction can improve one end while losing sight of the other.
Even two small residuals can miss a third, more extreme eigenvalue.
The additional check takes a private Gaussian start in the orthogonal
complement and runs up to 192 packed Lanczos steps. It examines both
$PAP$ and $-PAP$ at $h=|\theta|-10^{-5}\max(b,|\theta|)$.

For either end let $T$ be its tridiagonal projection with diagonal
$a_j$ and positive off-diagonals $\beta_j$. The check computes

$$p_j = h-a_j-\beta_{j-1}^2/p_{j-1},\qquad
H_m = \prod_{j=1}^m \beta_j/p_j,$$

omitting the quotient at the first step. With positive pivots,
$H_m=\beta_m[(hI-T)^{-1}]_{1m}$. In exact arithmetic a unit eigenvector
with eigenvalue at least $h$ has starting overlap at most $H_m$.
This follows by projecting the eigenvector onto the Lanczos recurrence.
The inverse entry decreases as the shift increases, and the overlap
with the next unit Lanczos vector is at most one.

Both ends must reach $H_m \le 10^{-5}/\sqrt n$ together. A nonpositive
pivot, breakdown or an inconclusive search triggers the ordinary
solver. The packed calculation is a heuristic. The original double
complement checks still apply and the result remains `probed` unless
a separate count proves completeness.

In `restart$edge_trial`, `cg_steps` is included in `steps` and
`single_steps`. The extra check reports `screen_steps` as part of
`probe_columns`. Fresh products for residuals are in `residual_checks`.
All these products count even when the solver has to start over.

## Two close roots

A rounded recurrence can produce nearly duplicate Ritz values. For a single
isolated root, the centered norm can justify a correction even if the
projected gap is unreliable. The norm must still exclude a competitor
within the full requested correction margin.

A different failure occurs when two distinct roots account for almost
the entire squared norm. If a scalar trial failed without attempting
factorization, a small residual and a value of $\sqrt{2}|\theta|$ within
2% of $F$ can trigger a two-dimensional Rayleigh–Ritz calculation. The
residual must be below $0.001 |\theta|$. The initial subspace is spanned by
$Ax$ and $Aq$, where $x$ is the last candidate and $q$ the original start.
In exact arithmetic those images span the range of a rank-two matrix if
they are independent. A small remaining spectrum can be suppressed by up
to five iterations on this two-dimensional subspace in double precision.

Both final vectors get fresh products on $A$. The second vector must
supply a disjoint eigenvalue interval strictly outside the requested
tail. Together the two intervals and the hypothetical second extreme
must exceed the centered norm budget. The final check in
[completeness_inertia.R](../R/completeness_inertia.R) recomputes the
count with its own rounding allowances. Neither a small projected gap
nor a small residual establishes which root is the requested one.
On a failed trial the ordinary solver gets the original start.

The diagnostic `restart$edge_trial$pair_steps` counts the product with
the original start and the two products per subspace iteration. It is
included in `steps` and shares its limit. The two final checks contribute
to `residual_checks`. Rejected work is included in the solve totals.

## Checks

[check-concentrated-edge.R](../benchmarks/check-concentrated-edge.R)
compares both ends against known eigenspaces just inside and outside the
two storage limits. It includes a tie, a narrow gap and a larger root
at the wrong end. The controlled starts check the first packed product.
A separate public call uses its own random start. Use a new output file
and the installed package. Add `--extended` only for the single-threaded
Linux arm64 OpenBLAS configuration.

On Linux arm64 with OpenBLAS, [check-lanczos-panels.cpp](../benchmarks/check-lanczos-panels.cpp)
compares every row against scalar products on the original matrix.
It exercises the 12 possible remainders after groups of three squares,
checks the zero padding after two different inputs and tests both
sides of the ordinary and extended allocation limits.

Run [check-two-roots.R](../benchmarks/check-two-roots.R) against an
installed package. It places the two extremes on disconnected blocks,
varies their separation, signs and overall scale, and adds a perturbation
orthogonal to both known eigenvectors. Exact ties test rejection of a
spurious disjoint count. [check-dense-counts.R](../benchmarks/check-dense-counts.R)
checks the more general interior intervals on the full analytic spectra.

[check-unfactored-magnitude.R](../benchmarks/check-unfactored-magnitude.R)
checks 384 scaled matrices with known largest magnitudes. It checks the
vector against the generating direction for simple roots and rejects a
spurious separation proof on ties. Use an installed package and a new
output path.

```sh
R_LIBS=/path/to/library Rscript --vanilla benchmarks/check-unfactored-magnitude.R magnitude.csv
```

[check-weak-start.R](../benchmarks/check-weak-start.R) places the
leading root in the least visible coordinate of the start in a known
orthogonal basis and the runner-up in the most visible. It checks
720 solves using Walsh and Householder similarities, three scales,
both signs and six gaps. These include 192 cases with a third,
more visible root on the same side as the true leader. It tests a deliberate failure mode and
does not estimate its frequency in ordinary use.

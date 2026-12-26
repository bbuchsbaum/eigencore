# Dense leading-vector search

The automatic scalar Lanczos trial in [lanczos_edge.h](../src/lanczos_edge.h)
is used for an exactly symmetric double matrix and one requested eigenvector.
It keeps the cold random vector generated in
[reference_lanczos.R](../R/reference_lanczos.R). User starts, restart spaces,
explicit methods and requests with certification disabled bypass this trial.

## Checking the input

For an immediate `eig_partial()` on a plain square double matrix of order
512 or more, the solver can compare each group of 128 columns with its
transpose while [computing the matrix identity](../src/identity_hash.cpp).
The first off-diagonal pair and the first diagonal block can rule this out
early. Only a finite, exactly symmetric matrix keeps the proposed identity
and column statistics. The digest has the same input order and attributes
as the ordinary operator identity. There is no cache shared across inputs.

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
products always use double precision. The search must resolve both ends
of the spectrum. Rounding too early can prolong the correction when many
roots are close together. In this case, packing requires all three
conditions above, a second product that has yet to isolate the edge, and
$\sqrt{(d_2-c)^2+e_2^2} > 0.35 F$. Here $d_2$ is the second Lanczos diagonal
and $e_2$ is the norm of the next residual. This estimates how much of the
centered matrix the second direction captures, omitting the component
along the first direction.

These thresholds only schedule work. Packing still requires the usual
tolerance, target, BLAS and 24 MiB workspace checks. The Rayleigh quotient,
residual and any auxiliary eigenvalue intervals use the original doubles.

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
of the product from one set of loads. The diagonal squares are stored
in full and the last square is padded with zeros. On Linux, Neon
instructions accumulate the four columns in parallel. Three successive
squares share the same four partial sums in their original order.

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

On Linux arm64 with OpenBLAS, [check-lanczos-panels.cpp](../benchmarks/check-lanczos-panels.cpp)
compares every row against scalar products on the original matrix.
It exercises the 12 possible remainders after groups of three squares,
checks the zero padding after two different inputs and tests both
sides of the 24 MiB allocation limit.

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

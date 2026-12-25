# Dense leading-vector search

The automatic scalar Lanczos trial in [lanczos_edge.h](../src/lanczos_edge.h)
is used for an exactly symmetric double matrix and one requested eigenvector.
It keeps the cold random vector generated in
[reference_lanczos.R](../R/reference_lanczos.R). User starts, restart spaces,
explicit methods and requests with certification disabled bypass this trial.

## When to pack the matrix

The search can multiply a packed triangle in single precision. The ordinary
choice is to take two double products first. They can expose a small invariant
subspace or enough separation to skip packing entirely.

Let $c$ be the mean of the diagonal, $F$ the inflated Frobenius norm of
$A-cI$, and $b$ the maximum Euclidean column norm of $A$. If the following
conditions hold, try packing from the first product.

- The matrix has at least 1,024 rows and the iteration limit is at least 14.
- $2 F / \sqrt n < b < 0.2 F$.
- $|c| \sqrt n < 0.5 F$.

The largest column is then relatively long compared with the average
column, but accounts for little of the total energy by itself. The shift
test avoids confusing a large scalar shift with a dominant direction.
These thresholds only schedule work. Packing still requires the usual
tolerance, target, BLAS and 24 MiB workspace checks. The Rayleigh quotient,
residual and any auxiliary eigenvalue intervals use the original doubles.

On Apple silicon the packed search normally starts at 1,024 rows.
Accelerate and OpenBLAS can pack from 768 rows if the first two
double products suggest a longer search. On OpenBLAS each 4-by-4
square above the diagonal contributes to both halves of the product.
The diagonal squares are stored in full and the last square is padded
with zeros. Accelerate uses pairs of matrix-vector products on aligned
128-column panels.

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

Run [check-two-roots.R](../benchmarks/check-two-roots.R) against an
installed package. It places the two extremes on disconnected blocks,
varies their separation, signs and overall scale, and adds a perturbation
orthogonal to both known eigenvectors. Exact ties test rejection of a
spurious disjoint count. [check-dense-counts.R](../benchmarks/check-dense-counts.R)
checks the more general interior intervals on the full analytic spectra.

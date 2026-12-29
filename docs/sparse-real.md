# Checking a sparse real-part result

For a real matrix, the rightmost root can be smaller in modulus than a
root far from the requested edge. A power of the matrix alone would
emphasize that other root. The independent check for largest and smallest
real parts uses a Taylor polynomial to choose a starting direction, then
runs Krylov–Schur on the original compression. The residual, rank,
orthogonality, and crowded-boundary checks still apply.

## What changes in the first search

Let $D$ be a real orthonormal basis of the returned subspace, including
both directions of a complex pair. Put $P=I-DD^T$ and restrict $C=PAP$
to the complement of $D$. For largest real part let $s=1$, and for
smallest real part let $s=-1$. Write $r$ for the minimum returned value
of $s\operatorname{Re}\lambda$.

The [planner](../R/problem.R) selects this start for automatic sparse
Taylor trials with at most 2,048 rows. The [trial conditions](../R/arnoldi_filter.R)
include at least 512 rows, 3–12 requested roots, and 3–12 stored entries
per row on average. Explicit probe options disable this choice. Only the
first loose search can use it, with $10^{-100} \le r \le 10^{100}$.
The [native code](../src/arnoldi_panel.h) takes an independent normalized
Gaussian start $q$ in the complement and iterates

$$
E(z) = \sum_{j=0}^{16} z^j/j!, \qquad
u_0=q, \quad v_j=E(12sC/r)u_{j-1}, \quad u_j=v_j/\|v_j\|_2.
$$

Each of 16 Horner evaluations projects out $D$ after every product.
The solver tracks $g_j=\prod_{i=1}^j (\|v_i\|_2/E(12))$. It keeps the
original start if any check fails, including a nonfinite norm or growth
outside $10^{-5}<g_j<10^3$. Otherwise it adds $10^{-7}q$ to $u_{16}$,
projects twice, checks the norm and renormalizes. The solver charges
all attempted products, including those discarded. See
`certificate(fit)$completeness$taylor_start` for the degree, argument,
planned steps, actual columns, growth and use of the new direction.

## Why an exterior component cannot cancel in exact arithmetic

For $s\operatorname{Re}\lambda \ge r$, put $z=12s\lambda/r$.
Expand $|16!E(12+x+iy)|^2$ as a polynomial in $x$ and $y^2$. Its
constant term is $(16!E(12))^2$ and all 289 coefficients are nonnegative.
The [integer expansion](../benchmarks/check-taylor-start.py) checks
every coefficient. With $x=\operatorname{Re}z-12 \ge 0$ this gives
$|E(z)|\ge E(12)$. The normalized multiplier therefore has modulus
at least $1/g_{16}>10^{-3}$, too large for the added $10^{-7}$ to cancel.

This bound concerns a multiplier. It cannot guarantee that the original
random component was large or that a nonnormal operator is well
conditioned. A retry uses an ordinary start. Losing a suspect on retry
leaves the verdict inconclusive unless the entire complement settles it.

## Checks

Run these commands from the repository root with `R_LIBS` set to the
installed build under test.

```sh
python3 benchmarks/check-taylor-start.py
Rscript --vanilla benchmarks/check-sparse-real.R started.csv validate screen
Rscript --vanilla benchmarks/check-sparse-real.R original.csv validate base
```

The `base` run retains the same initial search width of 40 without
biasing the start. The `ordinary` option also removes that width choice.
The development, confirmation and validation samples (`stress`, `confirm`
and `validate`) have 180, 180 and 240 known spectra. Each includes
both signs and ten configurations of real and imaginary parts. The
[shared verifier test](../benchmarks/check-sparse-sets.R) supplies
incomplete and correct sets and checks the returned roots, residuals,
random state, work counts and repairs. A withheld verdict is recorded
separately from a wrong approval or an incorrect rejection.

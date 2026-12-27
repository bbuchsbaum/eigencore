# Higher-rank sparse Lanczos

The [automatic plan](../R/problem.R) can use scalar thick restarts on an
exactly symmetric double matrix in compressed sparse column format. This
route starts at six requested pairs and order 512. It requires enough space
for an initial sweep of $3k+20$ columns and a cheap sparse product. The
targets are the largest or smallest algebraic values or the largest moduli.
An explicit method, a supplied start or a fixed subspace budget keeps its
usual controls.

## Applying the matrix

On one thread, the [row product](../src/krylov_sparse.h) can pack rows on
the sixteenth eligible application. Exact symmetry lets it read each row
from the corresponding column. It groups rows by length and packs complete
groups of 16 rows with 1 through 24 entries. Longer rows and the last
incomplete group of each length use the original entries. Each dot product
adds terms in their original order.

This layout requires at most 16 stored entries per row **on average**. The
order array and packed data together must fit in 16 MiB even if every
entry can be packed. The reported allocation counts include only the
storage actually used. The [Arnoldi layout](sparse-magnitude.md) keeps its
separate limit of twelve entries per row on average.

## Removing projections at roundoff scale

The [expansion](../src/block_lanczos.cpp) first subtracts the previous and
current Lanczos terms. Let $w$ be what remains, $m$ the number of locked
and active columns together, and $u$ the spacing of doubles at one. It
normally measures every projection coefficient. On the first pass it skips
reading a basis column again when its coefficient has magnitude at most

$$\min(8,64/\sqrt m)\,u\,\lVert w\rVert_2.$$

Thus the vector of measured coefficients skipped this way has norm at most
$64u\lVert w\rVert_2$. This is a bound on those coefficients, independent
of the convergence tolerance. The projected matrix retains all
measured active coefficients. The norm-loss test still runs and any second pass applies
all corrections. Nonfinite and very small input norms disable the shortcut.
The ordinary restart and breakdown rules still apply.

## Checking the full basis after a group of steps

For a large sparse problem, rereading all earlier vectors can take longer
than multiplying by the matrix. The automatic scalar solver can use
two full projections followed by up to four steps of the three-term
Lanczos recurrence. In those four steps it still projects against
locked vectors and removes the two local terms. A known restart column
always takes the full projection. So does a second pass after norm loss.

This schedule requires order at least 2,048, rank at least 12, tolerance
at least $10^{-9}$ and one eigencore thread. It runs with Accelerate or
OpenBLAS on macOS arm64 and single-threaded OpenBLAS on Linux arm64.

Before Rayleigh–Ritz, the solver computes $E=V^TV-I$ for **all** active
vectors in one symmetric matrix product. Both measured errors must pass

$$
\max_{ij}|E_{ij}|\le\min(2\times10^{-12},\mathrm{tol}/1024),
\qquad
\lVert E\rVert_F\le\min(10^{-11},\mathrm{tol}/128).
$$

A breakdown ends the trial early. The first full step after each group
can also end it if a coupling to an older column exceeds
$2\times10^{-12}\lVert Av\rVert_2$ for the current vector $v$.

On any failure, the solver discards the new columns and restores the
saved projection and starting indices. It repeats the sweep with full
projections and keeps them for the rest of the solve. Iterations,
operator products and elapsed time include discarded work. The index
used for deterministic continuation ignores discarded steps. No
tentative vector can be locked.

The Gram check controls the search basis. Final certification still
applies the original matrix to the returned vectors and checks the
requested set separately.

## Checking the requested set

The residual certificate measures $e=\max_{ij}|(Y^TY-I)_{ij}|$ for the
returned vectors. Since $\lVert Y^TY-I\rVert_2\le k e$, the first
[independent check](../R/completeness_hermitian.R) can use those vectors
directly if $k e\le\min(10^{-10},\mathrm{tol}/100)$. This requires a
successful certificate in the original coordinates, finite residuals,
no constraints and no detected repeats. The check takes a fresh start in
the complement. Every repair uses a fresh QR. A probe can detect a
missing direction but cannot prove that no direction was missed.
An available inertia count still takes precedence in automatic mode.

## Reproduction

- [The packed-row check](../benchmarks/check-packed-rows.cpp) compares the
  layouts with scalar products and checks the byte accounting.
- [The package tests](../tests/testthat/test-lanczos-performance.R) include
  an omitted leading direction, an imperfect basis and examples on either
  side of the packing limit. They check a single sweep against the nodes of
  Gauss–Chebyshev quadrature and exercise deterministic continuation.
- [The spectrum check](../benchmarks/check-sparse-lanczos.R) applies
  orthogonal similarities and permutations to known spectra at orders
  513 through 4,097. It forces the probe to exercise repeated roots and
  close cutoffs, and independently checks the set, residuals and Gram matrix.
  Pass `--rotations` after the output path to test orders 2,047 through
  32,771 using several rounds of paired plane rotations. The original
  diagonal gives the reference spectrum even after the coordinates mix.

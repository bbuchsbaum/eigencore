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
measures all the projection coefficients. In the first pass it skips
reading a basis column again when its coefficient has magnitude at most

$$\min(8,64/\sqrt m)\,u\,\lVert w\rVert_2.$$

Thus the vector of omitted coefficients has norm at most
$64u\lVert w\rVert_2$. This is a bound on those coefficients, independent
of the convergence tolerance. The projected matrix retains all the active
coefficients. The norm-loss test still runs and any second pass applies
all corrections. Nonfinite and very small input norms disable the shortcut.
The ordinary restart and breakdown rules still apply.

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
  side of the packing limit.
- [The spectrum check](../benchmarks/check-sparse-lanczos.R) applies
  orthogonal similarities and permutations to known spectra at orders
  513 through 4,097. It forces the probe to exercise repeated roots and
  close cutoffs, and independently checks the set, residuals and Gram matrix.

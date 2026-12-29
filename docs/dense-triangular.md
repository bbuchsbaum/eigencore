# Partial eigenpairs of real block triangular matrices

The automatic general solver can use direct substitution with a real
double matrix or a sparse column matrix. This applies to certified standard
problems of order at least 128 when the requested rank is at most a quarter
of the order. Explicit iterative budgets, starting spaces and transforms
keep their existing routes. See [the planner](../R/sparse_triangular.R).

## Why the count is exact

View a nonzero off-diagonal entry in row $i$, column $j$ as an arc
$j \rightarrow i$. A vertex with no predecessors can come first. Two
vertices whose only predecessors are each other can also come first, as
one block. Remove them and repeat. If every vertex is removed, a common
row and column permutation makes the matrix lower block triangular with
diagonal blocks of order one or two. Every accepted arc test uses exact
zero. A larger cycle stops the reduction.

For dense inputs, a scan records the first and last nonzero row of
each column. If the only entries across the diagonal belong to isolated
reciprocal pairs, the existing order or its reverse suffices. Otherwise
the graph calculation updates the predecessor counts for groups of 32
rows. It inspects a group for new blocks whenever a count falls to zero
or one. Substitution reads only the recorded spans of the original
columns, including any zeros between their endpoints.

The characteristic polynomial factors over the diagonal blocks.
[The native solver](../src/sparse_triangular.cpp) selects the requested
roots from this list, with multiplicity. The existing sparse right-vector
shortcut can instead exclude an unsolved complement by a norm bound.
Dense storage uses the full ordering and requires no second dense matrix.
An exact count describes the structural argument. Root values and
vectors still use floating-point arithmetic.

## Comparing small roots

For a real block with rows $(a,b)$ and $(c,d)$, let $h=(a+d)/2$ and
$D=(a-d)^2/4+bc$. If $D<0$, the roots are $h \pm i\sqrt{-D}$. For
$D>0$, first take the sign of the square root that adds to the magnitude
of $h$. Divide the determinant by this larger root to obtain the smaller.
A fused product recovers the rounding error in $bc$. When the two terms
of $D$ nearly cancel, the solver expands the square and retains each
product's error in a short sum. Powers of two bring tiny blocks into the
working range. An unsafe scale prevents a direct solve.

For example, the block with rows $(m,m)$ and $(m,m+1)$ at $m=2^{52}$
has determinant $m$ and a smaller root near $0.5$. A singleton at $0.55$
has zero residual on its own coordinate if that coordinate is isolated.
That residual alone cannot establish that it is the smallest root.

## Vectors and fallback

Right vectors propagate down the block order. Left vectors use the reverse
order on the transpose. In a shifted two-row solve, the determinant is
the product of the distances from the shift to the two computed roots.
The two supports of a matched left and right vector intersect only in
their source block. A small overlap can still be accurate when the sum
of absolute products there is also small. The solver checks the original
matrix residuals and the full matrix of left-right overlaps after scaling.

Immediate solves pass the vectors directly to verification. Reusable
plans retain the selected roots and recompute the vectors. A multiple
or nearly coincident selected root, a failed substitution or an
unsatisfactory residual or overlap leads to the planned Arnoldi solve.
If it claims success, the values must also match the known roots one
copy at a time. A different choice at a tie can be legitimate, so a
disagreement is recorded as inconclusive. A match cannot upgrade a
failed certificate.

## Reproducing the checks

Select an installed candidate with `R_LIBS`. Run
`Rscript --vanilla benchmarks/check-dense-triangular.R output.csv` with
a new output path. This checks five targets on lower, upper, permuted
and banded matrices with known spectra at three scales.
`python3 benchmarks/check-block-roots.py` compares dense and sparse
block roots with an independent 300-digit calculation. Set `RSCRIPT`
to use a particular R installation. Run
`Rscript --vanilla benchmarks/check-block-order.R` to check recognition
against transitive closure on all 4,096 directed graphs on four vertices
and to test both vector bases across scan boundaries.
The [block tests](../tests/testthat/test-block-roots.R)
also cover competing singleton roots and inconsistent fallback results.

# Checking a dense largest-magnitude result

An accurate eigenvector can belong to the wrong part of the spectrum.
For instance, the eight vectors in the
[omitted-pair regression](../tests/testthat/test-completeness-nonsym.R)
solve their eigenvector equations to working precision. The smallest
returned modulus is 1 after rescaling. A missing conjugate pair has
modulus 1.0003. An earlier complement search converged to a different
sector with maximum modulus 0.997533 and approved the incomplete set.

## Reusing the matrix during Arnoldi

Both the primary search and the independent check can reuse a [packed
matrix](../src/arnoldi_rows.h) for successive products. On arm64 with
OpenBLAS, a supported search stores groups of sixteen rows in column
order within each group. Two sets of sums accumulate the even and odd
columns. An unmatched last column is added separately. Rows beyond
the last full group use their actual length, without padding.

On Linux this layout requires the [single-threaded OpenBLAS
bindings](../src/krylov_products.h) used by the packed symmetric search.
The Neon instructions operate on pairs of doubles in the primary
search and on groups of four floats in the optional rounded check.
The double copy is limited to 16 MiB. For example, a matrix of order
1,448 fits and one of order 1,449 does not. From order 1,449 through
2,048 the same OpenBLAS configurations instead use two original
columns per pass over the output vector, in column order and without
a copy. The rounded copy fits through order 2,048. After a rounded
search the independent verifier uses the original double matrix for
the projection and residuals.

When a double copy fits, the tight check uses the original layout
for the first 40 products. A rejected power start resets that count. Even
if the start has already allocated a packed copy, the ordinary
retry waits until product 41 to use it. The two layouts can round
the same dot product differently. A loose check that packs from
the first product keeps that choice on retry. All attempted
products count toward the work, and the copy is allocated at most
once. The [retry tests](../tests/testthat/test-arnoldi-filter.R)
compare the basis and projected matrix with an ordinary start.

The [standalone check](../benchmarks/check-arnoldi-rows.cpp) compares
each row against the unpacked matrix and tests the BLAS fallback with
four threads. The [factorization tests](../tests/testthat/test-arnoldi-performance.R)
also check that the basis solves the projected problem on both sides
of the memory limit.

## The independent start

Let the columns of `D` form a real orthonormal basis for the returned
invariant subspace. Write $P=I-DD^T$ and $C=PAP$ on its complement. The
[verifier](../R/completeness_nonsym.R) begins with an independent
Gaussian direction projected onto this complement. For a dense real
matrix with 512–2,048 rows and up to twelve requested roots, the first
loose magnitude search uses the
[normalized power start](sparse-magnitude.md#starting-the-independent-search).
It tries 192 products through 1,024 rows and 256 above that. The
[native loop](../src/arnoldi_panel.h) projects out `D` after every
product. Unsafe scaling leaves the original direction intact. Explicit
probe controls disable this scheduling policy.

This concentrates the starting direction near the largest remaining
moduli. It costs extra matrix-vector products but can save many basis
projections and Schur factorizations. Only the starting direction is
filtered. The subsequent Krylov–Schur iteration retains the original
spectral ordering.

## When the two precisions disagree

The first search may use a rounded copy. A nearby extra root from the
primary iteration or an unsupported BLAS or input scale keeps the search
in double precision. The verifier can accept a rounded search only after
rebuilding its projection on the original double matrix, measuring the
residuals there and checking agreement and separation from the cutoff.

If that check fails, the double search starts from the same Gaussian
draw and computes the powers again on the original compression. A warning
from a rounded search survives this retry. A Ritz modulus above the
cutoff by more than its residual plus one single-precision relative
spacing can require more work. It cannot by itself reject a returned pair.
An invalid basis or a stalled rounded search also triggers a recheck.

The initial loose search has an eight-cycle limit. A stall, a one-sided
spectrum, an unresolved cutoff or a suspected intruder can trigger a
new double search at the requested tolerance. This search uses an
independent stream, at least 80 basis columns and up to 48 cycles.
It tries 768 starting products when the complement can be spanned in
full and 2,048 otherwise. A sufficiently accurate intruder can go
straight to the existing merge and recertification step.

A partial retry cannot silently clear a suspected intruder. Excessive
growth compared with the resolved roots also withholds a clean verdict.
If the complement fits the full-search budget, the verifier can settle a
conflict by spanning it. Otherwise unresolved evidence makes the result
inconclusive. A clean result near the cutoff still requires a separate
boundary check. A partial probe provides evidence about the requested
set. Only a full search has covered every complementary direction.

The certificate records attempted starts in `completeness$power_starts`.
For a rejected rounded trial, `mixed_screen$discarded_start` identifies the
corresponding entry in that list. The operator totals already include all
starting products, discarded searches and double projections.

## When the double search stalls

On an explicit dense matrix with 1,025 to 2,048 rows, a tight retry
can take hundreds of restarts to distinguish nearby roots. For up to
12 requested eigenpairs, a retry that still has no answer after 100
restarts can instead span the remaining space. This applies to the
automatic magnitude check and to automatic real-part checks for right
eigenvectors. The [planner](../R/problem.R) enables the real-part retry
when the method, initial space and iteration limits are left at their
defaults. For one to three requested roots, the first real-part search
still uses ordinary double precision. Larger requests can use a rounded
first search. A saved plan without the retry keeps its original policy.

The first search and the independent magnitude recovery keep their
existing budgets. Reaching a crowded boundary alone leaves the ordinary
limit for a full check unchanged.

The full pass uses the same deflated Arnoldi routine. It only counts
as exhaustive if the basis check succeeds. A repair still needs a fresh
residual certificate and a check of the new complement. The record
counts these attempts in `stalled_exhaustions` and includes all products
from the stalled search. The larger pass can allocate up to 32 MiB per
square double array. Several arrays are live together. Set an explicit
probe option, such as `eigencore.nonsym_probe_exhaust_limit`, to disable
the automatic expansion. The ordinary subspace cap also applies.

## Reproducing the tests

From the repository root, point `R_LIBS` to an isolated library containing
the installed candidate. Give each run a new output path.

```sh
for study in replay confirm validate reflect few
do
  Rscript --vanilla benchmarks/check-sparse-magnitude.R "dense-$study.csv" "$study" dense
done
```

The [driver](../benchmarks/check-sparse-magnitude.R) shares the first
three designs with the sparse tests. The dense route materializes the
matrix before constructing the operator. The fourth study also applies
a Householder similarity to mix the coordinates. The fifth checks ranks
one to three without a widened first search. Its rank-three cases reuse
the confirmation seeds for a direct comparison. To exercise the
real-part retry, run the [real-part driver](../benchmarks/check-sparse-real.R)
with arguments `dense-real.csv stress dense`. Replace `stress` with
`confirm` or `validate` for other ranks and sizes. Use `few` for 120 further
dense real-part inputs with one to three requested eigenpairs, at 1,072
and 1,832 rows. The driver reads the full retry setting from the plan.
The [test oracle](../benchmarks/check-sparse-sets.R) ranks the known spectrum
before similarity. It supplies an incomplete set with repair disabled,
the same set with repair enabled, and the correct set. It checks the
set, residuals, work counts and caller's random state separately.

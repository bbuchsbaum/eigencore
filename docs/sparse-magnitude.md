# Checking a sparse largest-magnitude result

A small residual shows that a returned vector is close to satisfying the
eigenvector equation. It cannot tell us whether a more preferred root is
missing. In particular, a ring of complex roots can give two searches
the same easy-to-resolve pairs while a larger pair lies in a crowded arc.

## Extracting vectors from the power trial

On one thread, the [sparse product](../src/krylov_sparse.h) groups short
rows by length. It fills groups of eight by carrying leftover rows into
the next group and appending zero terms. If padding would exceed the
original entry count, the last group stays unpacked. Each length boundary
can add at most seven terms, so one full group of the longest packed
length always covers the excess.

On Linux arm64 with NEON, the kernel splits each packed group into
sets of four rows. It loads two pairs of vector entries per term and
accumulates the four rows in parallel. Each row keeps its original
summation order. Group boundaries, padding and storage limits stay
the same. The [standalone check](../benchmarks/check-packed-rows.cpp)
compares both Arnoldi row orders and the symmetric Lanczos layout with
a scalar product on the original sparse columns.

For a power or Taylor trial with 512–4,096 rows and at most twelve entries
per row on average, the [polynomial loop](../src/arnoldi.cpp) applies
the same permutation to both matrix axes and the input vector. The loop
retains this order across products. It restores the original order before
orthogonalization. Every dot product keeps the original order of its terms.
The additional inverse permutation and input vector use twelve bytes per row.

The [primary trial](../R/arnoldi_filter.R) uses a scaled thirteenth power
to separate moduli. It keeps extra directions across all restarts. The
search starts with 28 columns through rank six, 36 through rank ten,
40 at rank eleven and 44 at rank twelve. After
convergence the [Schur reduction](../src/arnoldi.cpp) can drop trailing
blocks before computing the projection on the original matrix. It keeps
the entire prefix through the last root within 5% of the powered cutoff
or above it, including both members of each conjugate pair. If the norm
of the prefix's residual row exceeds the requested tolerance times the
powered cutoff, the full window stays in use.

This is a work-saving heuristic. Different roots can have the same
thirteenth power. The solver still extracts and certifies on the original
matrix and requires the independent check below. A failed trial returns
to ordinary Arnoldi. The real-part Taylor filter keeps the full window
because its modulus can change the ordering by real part.

## Starting the independent search

Let $D$ be the real orthonormal basis of the returned invariant subspace,
including the conjugate directions, $P = I-DD^T$ and $C = PAP$ restricted
to the range of $P$. Let $r$ be the smallest returned modulus. An independent
Gaussian draw gives a normalized complement start $q$.

For eligible automatic sparse magnitude solves, the [plan](../R/problem.R)
allows a longer start from rank seven, when the main trial also widens
its retained window. This trades sparse products for fewer restarts and
projected Schur factorizations. The longer start uses half the matrix
order rounded up to a multiple of four. Lower ranks and trials that finish
in less than half their cycle budget use 144 products for 512–1,024 rows
and 384 for 1,025–2,048.
The [native implementation](../src/arnoldi_panel.h) forms successive
normalized powers of $C$, projecting out $D$ every time. The product of
their normalization factors divided by $r$ at each step is

$$g_p = \|C^p q\|_2/r^p.$$

If the computation stays finite and $10^{-5} < g_p < 10^3$ at each
four-product checkpoint, the new start is proportional to

$$P\left(\frac{C^p q}{\|C^p q\|_2} + 10^{-7} q\right).$$

In exact arithmetic the power term multiplies any component at
$|\lambda| \ge r$ by a factor of modulus at least $1/g_p > 10^{-3}$.
The small original component therefore cannot cancel it. The component
can still be small, and a nonnormal compression can amplify rounding
errors. A breakdown or scaling failure leaves the original start intact.
Every attempted product counts toward the work, including rejected starts.

In a complement search the switch to packed sparse rows occurs on
the sixteenth eligible product. If the start is discarded, the ordinary
search restarts that count. It reuses any allocated rows once it reaches
the threshold. A rejected start can therefore cost extra products and
storage, but cannot advance the switch. This matters on systems where
the scalar and vector instructions round a multiply-add differently.
The [retry checks](../tests/testthat/test-arnoldi-filter.R) exercise
rejections both before and at the threshold.

The subsequent Krylov–Schur search uses $C$ and its original spectral
ordering. It has a separate random stream from the primary solver and its
polynomial trial. Restoring the caller's random state is part of the check.
The certificate records the requested steps, charged columns, use of the
start and measured growth under `completeness$power_starts`.

### Computing the projections

On Linux arm64, [Neon instructions](../src/arnoldi_projection.h) can
compute eight basis coefficients together in the scalar Arnoldi loop.
Each coefficient still adds even and odd entries separately. The
four-column power trial uses twelve partial sums per dot product when
projecting out $D$, combines them in order and adds any remaining
terms. The [standalone check](../benchmarks/check-arnoldi-projection.cpp)
compares both reductions with the original loops for every possible
tail length, including inputs with widely different scales.

## When the result is uncertain

On a crowded arc of the unit circle, the columns of a Krylov basis can
gradually become parallel even when each projection removes little of the
input norm. The Arnoldi equation can still have a small defect. A Ritz
value from that basis can lie well outside the disk.

The [Arnoldi iteration](../src/arnoldi.cpp) checks the newest normalized
direction against all earlier directions every eight columns and before
each restart. An inner product above 48 times double precision epsilon
switches the rest of that search to two projection passes per column.
Grouped expansions also stop. This costs no extra operator applications.

When the excluded directions $D$ and the growing basis $V$ are stored
separately, each pass removes components along $D$ and then $V$.
Subtracting a multiple of $V$ can reintroduce a small component along $D$.
A second pass over both blocks removes it before a small residual is
normalized. The same ordering applies to random replacements after
breakdown and to merging candidate directions into a repair.

Before using the retained Schur vectors $X$, the verifier checks every
entry of $X^T X-I$ and $D^T X$. If any entry is nonfinite or exceeds
$10^{-10}$ in magnitude, it discards the probe's roots and charges its
work. This applies even when the search covered the full complement.
An invalid basis can neither clear the result nor identify an intruder.

The [verifier](../R/completeness_nonsym.R) also checks results from ordinary
Arnoldi. Its extra recovery applies to automatic magnitude probes on real CSC
matrices with 512–2,048 rows, at most 12 stored entries per row on average
and at most 12 requested roots. Explicit probe controls disable this policy.

* A loose modulus estimate inside the margin may still straddle the cutoff.
  Its residual must resolve the tie.
* A screen has eight cycles, or four after a longer start. A slow
  convergence with the longer start can miss an entire angular sector.
  If a screen stalls, sees only one real half-plane or finds
  an unresolved candidate, a fresh solve-tolerance probe uses at least 72
  basis columns, up to 4,096 starting products and at most 64 cycles.
  If the screen stalled and the new search still needs another cycle
  after 12 restarts, it can expand to 96 columns. The larger basis keeps
  the retained Schur vectors. A later independent boundary check starts
  from the width actually reached.
  A resolved intruder can go directly to the usual merge. A later search
  cannot silently clear an earlier suspect.
* For normal $C$, $g_p \le (\rho(C)/r)^p$. Growth beyond that predicted by
  the recovered roots plus the margin can indicate an unseen root or
  nonnormality. Either makes the result inconclusive. The native lower
  cutoff on growth ends this comparison early. Small growth alone never
  establishes completeness.
* Crowded boundaries still require independent agreement. After a clean
  automatic screen with a successful power start, the first confirmation
  uses a fresh Gaussian draw and one third of the order in starting
  products, rounded up to a multiple of four. It still doubles the wanted
  count and widens the basis. Later confirmations after disagreement
  or recovery keep their ordinary starts. A retry cannot clear a suspect
  from the powered confirmation by losing it.
* After recovery the checker measures the spacing of distinct complement
  moduli separately. Distant returned roots cannot inflate that estimate.

This provides probe evidence. It gives no deterministic guarantee of
ordering for an arbitrary nonnormal matrix. A repair must pass a new
original-operator residual check and another complement search.

## Resolving a small group near the cutoff

Two searches can agree on the same neighbours even though the gap to
the returned set is smaller than the probe resolution (normally
$10^{-4}$ relative to the spectral scale). A third search can sometimes
verify a larger group whose **outer** gap is well resolved. This keeps
the resolution setting unchanged. The [window check](../R/completeness_window.R)
applies to automatic magnitude problems at tolerances of $10^{-8}$
or tighter. It requires a closed returned set, including both members
of each conjugate pair, with no outstanding warning. If the first
and confirming gap estimates straddle the resolution threshold, use the
smaller gap. Agreement alone cannot clear this cutoff.

For a dense matrix of order 1,025 to 2,048 and at most 12 requested
roots, the first power start must agree in growth with the observed
roots. The dense check requires an unrepaired set and a complement
above the ordinary limit for a full check. For sparse matrices a
repaired set can also qualify after a new residual check and a clean
ordinary screen. Explicit probe settings disable the automatic window.

1. If the first screen suggests such a gap, run the first independent
   confirmation at the solve tolerance. Require agreement with the screen,
   adequate median spacing, and twelve converged complement roots. Split
   them into six neighbours and six predictions of the outside spectrum.
   Their intervening gap must exceed two resolution radii.
2. Extract the six neighbouring directions from a fresh projection of the
   original matrix on the second search basis. Adjoin them to the returned
   basis. The resulting $W$ must have the expected dimension $d=k+6$,
   have orthogonality loss at most $10^{-10}$ and satisfy
   $\|AW-WH\|_F \le \sqrt{d}\,\mathrm{tol}\,s$, where $H=W^T AW$ and
   $s$ is the spectral scale. Diagonalize the whole small matrix $H$.
   Match the returned values once each to the **first** $k$ roots by
   modulus, then the neighbours to the remaining six.
3. Let $b$ be the largest of the earlier margin, twice the new invariance
   defect and $256\epsilon s$. The gap at $k$ inside the block must exceed
   $8\kappa_2(V)b$, where $V$ holds the eigenvectors of $H$. This rejects
   ill-conditioned rankings within the block. It cannot bound the
   sensitivity of a nonnormal matrix to coupling outside the block.
4. Run a third search on the complement of $W$ with a fresh Gaussian start.
   It must recover the six predicted outside roots at the solve tolerance,
   cover both real half-planes, respect the growth check and confirm a gap
   of more than two resolution radii below the enlarged block. The tight
   confirmation and this search each use up to 32 cycles and start with
   half the matrix order in power products, rounded up to a multiple of four.

The result remains probe evidence. The original pairs are unchanged.
The record in `completeness$boundary_window` includes the dimension added,
which checks ran and, when available, the relative gaps and the condition
number of the small eigenvector matrix. A tie at the outer cutoff, a
failed check or disagreement keeps the result inconclusive. Explicit
probe settings disable this automatic procedure.

## Reproducing the omissions

Set `R_LIBS` to the isolated installation under test. Run
[the stress check](../benchmarks/check-sparse-magnitude.R) from the repository
root, with an unused output path for each run.

```sh
Rscript --vanilla benchmarks/check-sparse-magnitude.R replay.csv replay screen
Rscript --vanilla benchmarks/check-sparse-magnitude.R ordinary.csv replay ordinary
Rscript --vanilla benchmarks/check-arnoldi-basis.R basis.csv
Rscript --vanilla benchmarks/check-arnoldi-deflation.R deflation.csv
Rscript --vanilla benchmarks/check-power-trials.R power.csv
Rscript --vanilla benchmarks/check-sparse-window.R window.csv
Rscript --vanilla benchmarks/check-sparse-window.R dense-window.csv dense
Rscript --vanilla benchmarks/check-sparse-singletons.R singletons.csv
```

The replay includes 252 original cases and 12 additional development
regressions. The separate `confirm` and `validate` studies use 416 and
520 matrices respectively, with different dimensions, ranks and seeds.
Each matrix has a known spectrum. The check tries a deliberately incomplete
set with repairs disabled, repeats it with real residual certification, and
supplies a correct control. It matches complex roots once each, allows either
member of a final conjugate pair at odd rank, and measures residuals directly.
It reports withheld certificates separately from incorrect approvals and
false rejections. The [basis check](../benchmarks/check-arnoldi-basis.R)
measures orthogonality, the projected Arnoldi equation and a known upper
bound on the modulus of every Ritz value in 794 searches.
The [deflation check](../benchmarks/check-arnoldi-deflation.R) excludes
between 2 and 341 directions. It compares 252 full searches and 252
limited-budget searches against the projected operator, then checks 108
merges of nearly dependent columns. The invariant cases also check the
first remaining root after a full search.

The [full-solve check](../benchmarks/check-power-trials.R) starts from
scratch on 240 sparse matrices with known spectra and ranks 3 through 12.
It covers split conjugate pairs, close neighbors and coincident powers.
It checks the returned set and residuals even when the independent probe
withholds a certificate, and reports those cases separately.

The [window check](../benchmarks/check-sparse-window.R) uses 500 matrices
from 578 to 1,834 rows. Diagonal similarities have condition numbers
bounded by 1, 3, 30, 300 or 3,000. Each case supplies a correct set, an
omission and a repair attempt. The check records which cases use the
enlarged window, including ties at its outer boundary, one-sided spectra
and inner gaps too small for the block to rank reliably. The dense
variant applies an additional orthogonal reflection to mix all rows
and columns. It covers 250 larger cases with new seeds and 25 smaller
controls where the solver can span the full complement.

The [real-root check](../benchmarks/check-sparse-singletons.R) uses
324 spectra with both real and conjugate roots. Swapping two real roots
of opposite sign gives a wrong set that still passes the residual test.
Each case checks the valid and swapped sets, then attempts to repair
the swap. It checks the returned roots individually, verifies residuals
on the input matrix and checks that the probe restores the random stream.

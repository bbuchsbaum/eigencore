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

For a power or Taylor trial with 512–4,096 rows and at most twelve entries
per row on average, the [polynomial loop](../src/arnoldi.cpp) applies
the same permutation to both matrix axes and the input vector. The loop
retains this order across products. It restores the original order before
orthogonalization. Every dot product keeps the original order of its terms.
The additional inverse permutation and input vector use twelve bytes per row.

The [primary trial](../R/arnoldi_filter.R) uses a scaled thirteenth power
to separate moduli. It keeps extra directions across all restarts. After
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

The subsequent Krylov–Schur search uses $C$ and its original spectral
ordering. It has a separate random stream from the primary solver and its
polynomial trial. Restoring the caller's random state is part of the check.
The certificate records the requested steps, charged columns, use of the
start and measured growth under `completeness$power_starts`.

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
  count and widens the basis. Later confirmations after disagreement,
  recovery or a repair keep their ordinary starts. A retry cannot clear
  a suspect from the powered confirmation by losing it.
* After recovery the checker measures the spacing of distinct complement
  moduli separately. Distant returned roots cannot inflate that estimate.

This provides probe evidence. It gives no deterministic guarantee of
ordering for an arbitrary nonnormal matrix. A repair must pass a new
original-operator residual check and another complement search.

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

# eigencore benchmark results

## 2.0.0 dense nonsymmetric checks, 28 December 2026

**The new build saves time on stalled searches. RSpectra still
leads on most of the new dense magnitude problems.** In a
[comparison on 24 new matrices](eigen-2.0.0-dense-restart.csv),
`f9cee9d` and `6b1bd4f` both certified 23. On the remaining
matrix both returned the ten requested roots, but neither could
verify their order at the cutoff.

| macOS arm64 | Wins vs fastest accurate RSpectra | Wins vs `6b1bd4f` | Change in summed time vs `6b1bd4f` |
|---|---:|---:|---:|
| Accelerate | 6/23 | 12/23 | −10.4% |
| OpenBLAS | 9/23 | 14/23 | −9.7% |

Each sum includes one median solve per eligible matrix. One
2,024-row problem accounted for most of the savings. The median number
of matrix-vector products fell from 4,218 to 2,054. On 21 of 23
matrices the median work was unchanged. This study covers only
nonsymmetric dense matrices ranked by magnitude. The [full
record](../docs/plans/2.0.0-integration.md#final-cycle-of-the-dense-magnitude-check)
includes the separate replays and the accuracy checks.

### Original problems on Accelerate

On the [original matrices](eigen-2.0.0-restart-original.csv),
`f9cee9d` beat the fastest eligible alternative on 18 of 24
problems, up from four for the draft. It beat the fastest accurate
RSpectra setting on 20. The last two columns are geometric means
of paired time ratios against the draft (`55d02a0`) and upstream
(`8847ab2`).

| Problem | Draft wins | Wins vs fastest accurate | Wins vs best RSpectra | vs draft | vs upstream |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 | 4/4 | 1.64× | 111.26× |
| General nonsymmetric | 1/8 | 5/8 | 5/8 | 2.27× | 3.29× |
| Leading dense eigenvector | 1/12 | 9/12 | 11/12 | 2.22× | 5.79× |
| All three | 4/24 | 18/24 | 20/24 | 2.13× | 7.85× |
| Higher-rank sparse | — | 12/12 | 12/12 | 1.31× | 2.64× |

Seventeen of the 18 wins held up after dropping any single round.
The earlier `caed197` replay won 20 of 24. The two changes in
winner were on draw 14, for a dense magnitude solve and a small
covariance matrix. Direct comparisons on those inputs put the
two builds within 3% of each other. RSpectra won both sparse
magnitude problems and PRIMME won both decaying spectra. The
144-matrix replication below covers `caed197` only.

## 2.0.0 after the Arnoldi retry fix, 28 December 2026

**Eigencore won 20 of the original 24 problems on Accelerate, up
from four in the draft.** It beat the fastest accurate RSpectra
setting on 22. On new matrices it won all 24 higher-rank sparse
problems on both macOS libraries. Leading dense eigenvectors still
favor other solvers on OpenBLAS.

These timings cover `caed197` with solver `63a8a02`. The previous
build’s six failing Arnoldi assertions now pass under Valgrind.
One of the 144 new matrices lacked a certificate. The
[qualification record](../docs/plans/2.0.0-integration.md#replication-after-the-arnoldi-retry-fix)
includes the Linux replay, the missing Linux run on new inputs
and the separate complex Hermitian failure on stock Accelerate.

### Original matrices after the repair

| [Original on Accelerate](eigen-2.0.0-replication-replays.csv) | Draft wins | Wins vs fastest accurate | Wins vs best RSpectra | vs draft | vs upstream |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 | 4/4 | 1.75× | 108.14× |
| General nonsymmetric | 1/8 | 6/8 | 6/8 | 2.39× | 3.31× |
| Leading dense eigenvector | 1/12 | 10/12 | 12/12 | 2.14× | 5.96× |
| All three | 4/24 | 20/24 | 22/24 | 2.15× | 7.94× |
| Higher-rank sparse | — | 12/12 | 12/12 | 1.30× | 2.56× |

Every original problem ran faster than the [draft](eigen-2.0.0.csv)
at `55d02a0`. All 20 wins against other packages survived dropping
any one of seven rounds. Nineteen had a margin of at least 5%.
RSpectra won twice on sparse largest-magnitude requests and PRIMME
won twice on decaying spectra. The upstream baseline is `8847ab2`.

### Replication on 144 new matrices

Each cell gives wins among eligible problems and the geometric
mean of the other solver’s median time divided by eigencore’s.
Values above 1× favor eigencore. Each setting must return the
requested eigenpairs accurately in every round. Eigencore also
has to certify each result. The first five rows compare against
the fastest eligible alternative on each matrix.

| [Fresh problems](eigen-2.0.0-replication.csv) | Accelerate, first run | Accelerate, repeat | macOS OpenBLAS |
|---|---:|---:|---:|
| Triangular nonsymmetric | 21/24 · 1.51× | 20/24 · 1.48× | 20/24 · 1.52× |
| General nonsymmetric | 36/47 · 1.21× | 33/47 · 1.17× | 37/47 · 1.20× |
| Leading dense eigenvector | 31/48 · 1.20× | 32/48 · 1.17× | 13/48 · 0.73× |
| All three | 88/119 · 1.26× | 85/119 · 1.22× | 70/119 · 1.03× |
| Higher-rank sparse | 24/24 · 1.81× | 24/24 · 1.78× | 24/24 · 1.41× |
| All three vs best RSpectra | 92/119 · 1.29× | 89/119 · 1.25× | 70/119 · 1.05× |
| All three vs previous | 63/119 · 1.00× | 62/119 · 1.01× | 61/119 · 1.00× |
| All three vs upstream | 115/118 · 7.25× | 115/118 · 7.05× | 115/118 · 6.60× |

The repeat covers the same inputs after high host load affected
the first run. Eigencore won the same 84 of 119 eligible cases in
both runs, plus all 24 higher-rank sparse cases. Its speed was
close to the previous build `b45cb58` on both macOS libraries.

All three runs excluded one general nonsymmetric matrix for an
inconclusive check at the cutoff. The upstream comparison also
excludes one indefinite matrix where upstream chose the wrong
end of the spectrum. The [summary](eigen-2.0.0-replication-summary.csv)
gives coverage, elapsed time and CPU time for each comparison.

## 2.0.0 on four priority groups, 27 December 2026

**Eigencore won 20 of the original 24 problems, up from four in the
draft.** It also won all 24 new higher-rank sparse comparisons on
each macOS library and 14 on Linux arm64. It was slower on most
leading dense problems under OpenBLAS.

These results describe `b45cb58` with solver `41ce225`. All 10,944
timed eigencore calls passed their accuracy checks. Six separate
Arnoldi assertions failed under Valgrind. Keep this build for
comparison only. See the [qualification record](../docs/plans/2.0.0-integration.md#four-priority-groups-on-three-arm64-configurations).

### Original inputs on Accelerate

| [Original on Accelerate](eigen-2.0.0-priorities-replays.csv) | Draft wins | Wins vs fastest accurate | Wins vs best RSpectra | vs draft | vs upstream |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 | 4/4 | 1.69× | 108.47× |
| General nonsymmetric | 1/8 | 6/8 | 6/8 | 2.38× | 3.30× |
| Leading dense eigenvector | 1/12 | 10/12 | 12/12 | 2.11× | 5.99× |
| All three | 4/24 | 20/24 | 22/24 | 2.11× | 7.96× |
| Higher-rank sparse | — | 12/12 | 12/12 | 1.27× | 2.56× |

All 20 wins survived removing any one of the seven rounds. Nineteen
had a margin of at least 5%. RSpectra won twice on sparse magnitude
and PRIMME won twice on decaying spectra. Two of those losses were
within 0.1%. The [draft results](eigen-2.0.0.csv) and the upstream
comparison use different baselines.

### New inputs on three systems

Each entry shows wins among eligible cases and the geometric mean
of the other solver’s median elapsed time divided by eigencore’s.
Above 1× favors eigencore. Each comparison uses the fastest
setting that passed every round. Eigencore also had to certify every result.
“All three” covers the original groups. Higher sparse ranks are
reported separately.

| [Fresh problems](eigen-2.0.0-priorities.csv) | macOS Accelerate | macOS OpenBLAS | Linux arm64 OpenBLAS |
|---|---:|---:|---:|
| Triangular nonsymmetric | 21/24 · 1.53× | 21/24 · 1.55× | 18/24 · 1.29× |
| General nonsymmetric | 37/48 · 1.27× | 40/48 · 1.30× | 38/48 · 1.23× |
| Leading dense eigenvector | 32/48 · 1.18× | 13/48 · 0.71× | 6/48 · 0.64× |
| All three | 90/120 · 1.28× | 74/120 · 1.06× | 62/120 · 0.95× |
| Higher-rank sparse | 24/24 · 1.68× | 24/24 · 1.34× | 14/24 · 1.09× |
| All three vs best RSpectra | 94/120 · 1.31× | 74/120 · 1.08× | 62/120 · 0.97× |
| All three vs previous | 66/120 · 1.00× | 65/120 · 1.01× | 82/120 · 1.06× |
| All three vs upstream | 119/119 · 7.28× | 118/119 · 6.77× | 118/119 · 8.85× |

On all three systems eigencore beat `50f4dde` on every new higher-rank
sparse problem. The geometric mean gains were 1.27× on Accelerate,
1.24× on macOS OpenBLAS and 1.38× on Linux. On the other 120
problems, Linux gained 6% over that build. The two macOS averages
changed by less than 1%.

The [summary](eigen-2.0.0-priorities-summary.csv) includes CPU time
and eligibility counts. Upstream withheld a completeness certificate for
one sparse magnitude input on each system. The other settings still
supplied a comparison on every matrix.

## 2.0.0 on 120 new problems and the original 24, 27 December 2026

**Eigencore won 20 of the original 24 comparisons on Accelerate, up
from four in the draft.** On the 120 new problems it won 92 on
Accelerate, 87 on macOS OpenBLAS and 52 on Linux arm64 OpenBLAS.
One problem on each system had an inconclusive certificate. It stays
in the tables with no speed ratio.

### Original problems on Accelerate

| [Group](eigen-2.0.0-large-replays.csv) | [Draft wins](eigen-2.0.0.csv) | Wins vs fastest accurate choice | Wins vs best RSpectra | vs draft | vs upstream |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 | 4/4 | 1.72× | 108.38× |
| General nonsymmetric | 1/8 | 6/8 | 6/8 | 2.38× | 3.32× |
| Leading dense eigenvector | 1/12 | 10/12 | 12/12 | 2.14× | 5.92× |
| **All three** | **4/24** | **20/24** | **22/24** | **2.14×** | **7.92×** |

All 20 elapsed wins had margins of at least 5% and survived removing
any one round. The CPU clock gave 19 wins. RSpectra won both sparse
magnitude searches. PRIMME won both decaying spectra. Separately,
eigencore won all 12 higher-rank sparse comparisons by a geometric
mean of 1.35×.

### New problems on three systems

Each entry gives wins among eligible cases and the geometric mean
of the competitor's median elapsed time divided by eigencore's.
Above 1× favors eigencore. The first four rows use the fastest
accurate setting per input. Settings with any inaccurate trial
are ineligible. The same rule applies to eigencore, which also
requires a passing certificate.

| [New inputs](eigen-2.0.0-large.csv) | macOS Accelerate | macOS OpenBLAS | Linux arm64 OpenBLAS |
|---|---:|---:|---:|
| Triangular nonsymmetric | 21/24 · 1.51× | 21/24 · 1.49× | 18/24 · 1.28× |
| General nonsymmetric | 34/47 · 1.20× | 36/47 · 1.22× | 23/47 · 0.97× |
| Leading dense eigenvector | 37/48 · 1.56× | 30/48 · 0.99× | 11/48 · 0.83× |
| **All three** | **92/119 · 1.40×** | **87/119 · 1.17×** | **52/119 · 0.96×** |
| All vs best RSpectra | 103/119 · 1.44× | 87/119 · 1.20× | 53/119 · 0.99× |
| All vs previous build | 78/119 · 1.04× | 99/119 · 1.06× | 118/119 · 1.39× |

On draw 140 all 11 requested dense nonsymmetric roots agreed with
LAPACK. The next root was only 2.44e−5 away in relative magnitude.
Two probes agreed but could not resolve that gap at the required
margin. All 57 attempts across the three systems withheld certification.
The other 6,783 timed eigencore calls on new inputs passed.

The largest improvement over the previous build came on Linux, which
still trailed on leading dense vectors and sparse magnitude searches.
On Accelerate eigencore beat every eligible RSpectra setting in all 48
leading comparisons. PRIMME won 11 of the 12 decaying spectra there.
The [summary](eigen-2.0.0-large-summary.csv) gives elapsed and CPU
results for every family and setting. The [study record](../docs/plans/2.0.0-integration.md#larger-problems-on-three-arm64-configurations)
covers the builds, fresh draws, separate replays, numerical checks
and limits of the macOS complex library. All timed inputs were real.

## 2.0.0 replay of the three priority groups, 26 December 2026

**Eigencore beat the fastest accurate alternative on 18 of the original
24 problems, up from four in the draft.** It beat the fastest accurate
RSpectra setting on 20. All 24 ran faster than both the draft and
upstream. The geometric mean gain over the draft was 2.15×.

| Original inputs on Accelerate | [Draft wins](eigen-2.0.0.csv) | [Current wins](eigen-2.0.0-search-replays.csv) | vs fastest RSpectra | vs draft | vs upstream |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 | 4/4 | 1.69× | 103.23× |
| General nonsymmetric | 1/8 | 6/8 | 6/8 | 2.29× | 3.29× |
| Leading dense eigenvector | 1/12 | 8/12 | 10/12 | 2.24× | 5.79× |
| **All three groups** | **4/24** | **18/24** | **20/24** | **2.15×** | **7.75×** |

The [replay](../docs/plans/2.0.0-integration.md#three-group-replays-for-95f1d81)
uses `95f1d81` against draft `55d02a0`, upstream `8847ab2` and the
fastest accurate setting of RSpectra or PRIMME on each matrix. The
six losses came in pairs. RSpectra won both sparse magnitude and both
small covariance problems. PRIMME won both decaying spectra.
All 18 wins survived removing any one round. Two margins were under
5%. The [earlier replay](#200-guarded-counts-and-close-sparse-eigenvalues-26-december-2026)
also had 16 wins by at least 5%.

### How did the same inputs compare across systems?

We replayed draws 89 and 90 using the same files on all three systems.
Each entry below gives wins against the fastest accurate alternative
and the geometric mean of its median elapsed time divided by eigencore’s.
Above 1× favors eigencore. Each comparison uses one BLAS thread.

| [Problem](eigen-2.0.0-search-replays.csv) | macOS Accelerate | macOS OpenBLAS | Linux arm64 OpenBLAS |
|---|---:|---:|---:|
| Triangular nonsymmetric | 3/4 · 1.35× | 4/4 · 1.39× | 0/4 · 0.51× |
| General nonsymmetric | 3/8 · 0.96× | 4/8 · 0.96× | 2/8 · 0.65× |
| Leading dense eigenvector | 9/12 · 1.42× | 2/12 · 0.70× | 0/12 · 0.62× |
| **All three groups** | **15/24 · 1.23×** | **10/24 · 0.87×** | **2/24 · 0.61×** |

Against `8c18566` on Linux, the new solver won all 12 leading dense
comparisons by a geometric mean of 1.42×. The other two groups averaged
within 0.5% of that build. On macOS, the average over all 24 was within
0.5% on each library. Both Linux wins against the fastest alternative
were real-part searches on draw 90. The results depend on the matrix,
the library, the operating system and the compiler.

All 1,824 eigencore calls across the four replays passed, with maximum
backward error below 2.90e−9. These are previously measured problems.
The [higher sparse ranks](eigen-2.0.0-guarded-summary.csv) were last
compared with `8c18566` and do not enter these totals.

## 2.0.0 dense search on Linux arm64, 26 December 2026

**The new search ran faster on all 64 fresh problems.** Its geometric
mean gain over `8e7a65e` was 1.29×. Including the earlier factor change
gave 1.45× over `8c18566`. Removing any one paired round preserved all
64 wins against both builds. The fastest accurate external solver still
won 62 problems. Eigencore took about 1.80 times as long in geometric mean.

| [Leading eigenvector](eigen-2.0.0-arm64-search.csv) | Search vs `8e7a65e` | [Both vs `8c18566`](eigen-2.0.0-arm64-total.csv) | vs fastest RSpectra | vs fastest alternative |
|---|---:|---:|---:|---:|
| Covariance, largest | 16/16 · 1.27× | 16/16 · 1.52× | 1/16 · 0.62× | 0/16 · 0.61× |
| Indefinite, largest magnitude | 16/16 · 1.41× | 16/16 · 1.60× | 0/16 · 0.61× | 0/16 · 0.59× |
| Indefinite, smallest | 16/16 · 1.25× | 16/16 · 1.44× | 2/16 · 0.66× | 2/16 · 0.65× |
| Decaying spectrum, largest | 16/16 · 1.24× | 16/16 · 1.25× | 0/16 · 0.48× | 0/16 · 0.40× |
| **All orders** | **64/64 · 1.29×** | **64/64 · 1.45×** | **3/64 · 0.59×** | **2/64 · 0.55×** |

Each cell shows wins and the geometric mean of the other solver’s
median elapsed time divided by eigencore’s. Against upstream `8847ab2`,
eigencore won 62 of 64 and averaged 5.21×. Both losses came on the
smallest eigenvalue. At 3,271 and 4,096 rows, the scalar trial ran out
of steps and the solver repeated the search. Eigencore beat the fastest
alternative on two other smallest-eigenvalue problems. At 2,048 rows it
took 63.7 ms versus 83.1 ms for PRIMME. At 2,767 rows the margin was
narrower, 92.5 ms versus 94.1 ms for RSpectra.

The [search](../docs/dense-edge-search.md) uses symmetric products in
double precision and can pack one triangle in single precision. On the
eight problems above the packing limit, the gain over `8e7a65e` was
1.65×. On the 46 problems with at least one packed search, it was
1.21×. The groups differ in size and spectrum, so comparing them
does not isolate the effect of packing.

The [study](../docs/plans/2.0.0-integration.md#dense-search-on-linux-arm64)
used `95f1d81`, R 4.6.2 and single-threaded OpenBLAS 0.3.32 in a local
Ubuntu arm64 container. It covered 16 orders from 512 to 4,096. Each
earlier build ran six paired rounds. Four RSpectra 0.16.2 settings and
PRIMME 3.2.6 ran seven rotating rounds. All 4,992 calls passed the set
and vector checks. Of the 1,600 eigencore calls, 1,100 verified the
target by a count and 500 used probes. The maximum backward error on
eigencore was below 3.61e−9.

## 2.0.0 leading dense eigenvectors on Linux arm64, 26 December 2026

**The new solver beat the preceding build on 37 of 48 fresh problems
and the fastest accurate alternative on just one.** All 27 problems
that used the [packed factor](../docs/guarded-cholesky.md) at least
once ran faster than before, by 1.30× in geometric mean. The other 21
averaged 0.99×. The change helps the factorization. The largest
remaining gap was on decaying spectra, which needed no factorization.

| [Problem](eigen-2.0.0-arm64.csv) | vs `8c18566` | vs fastest RSpectra | vs fastest alternative |
|---|---:|---:|---:|
| Covariance, largest | 10/12 · 1.22× | 0/12 · 0.50× | 0/12 · 0.50× |
| Indefinite, largest magnitude | 11/12 · 1.20× | 0/12 · 0.45× | 0/12 · 0.44× |
| Indefinite, smallest | 10/12 · 1.22× | 1/12 · 0.67× | 1/12 · 0.67× |
| Decaying spectrum, largest | 6/12 · 1.00× | 0/12 · 0.37× | 0/12 · 0.32× |
| **All orders** | **37/48 · 1.15×** | **1/48 · 0.49×** | **1/48 · 0.46×** |

Each cell gives wins and the geometric mean of the other solver's median
elapsed time divided by eigencore's. Above 1× favors eigencore. Against
upstream `8847ab2` the new solver won all 48, averaging 4.77×. Dropping
any single paired round preserved 31 wins against `8c18566`, including
all 27 that used the new factor. The only win against the fastest
alternative was narrow. At 2,048 rows, the smallest eigenpair took
71.8 ms versus 73.0 ms for PRIMME.

We compared `8e7a65e` with two earlier builds in six alternating rounds
each and with four RSpectra 0.16.2 settings and PRIMME 3.2.6 in seven
rotating rounds. All 912 calls on the new build passed, with
maximum backward error below 3.02e−9. Of these, 760 verified the target
by an eigenvalue count and 152 used probes. All RSpectra calls passed.
On two largest-magnitude problems PRIMME returned a small residual
at the wrong end of the spectrum in all seven rounds. We excluded it
on those problems.

These [48 problems](../docs/plans/2.0.0-integration.md#dense-counts-on-linux-arm64)
cover orders 512–3,072 on one local Ubuntu arm64 container running
R 4.6.2 and OpenBLAS 0.3.32 with one thread. They form a separate
comparison from the macOS results below.

## 2.0.0 guarded counts and close sparse eigenvalues, 26 December 2026

**Eigencore won 17 of the 24 original problems, up from four in the
draft.** All 24 ran faster than the draft. The geometric mean speedup
was 2.14×. On new draws eigencore won 16 of 24 with Accelerate and nine
with OpenBLAS. On Accelerate it beat the fastest accurate RSpectra
setting on all 12 new leading dense eigenvector problems. On OpenBLAS
it beat that setting on two.

| Problem | [Draft wins](eigen-2.0.0.csv) | [Original, Accelerate](eigen-2.0.0-guarded-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-guarded.csv) | [New, OpenBLAS](eigen-2.0.0-guarded-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 3/4 · 1.34× | 91.93× | 3/4 · 1.37× | 3/4 · 1.41× |
| General nonsymmetric | 1/8 | 5/8 · 1.34× | 3.27× | 3/8 · 0.95× | 4/8 · 0.97× |
| Leading dense eigenvector | 1/12 | 9/12 · 1.45× | 5.83× | 10/12 · 1.46× | 2/12 · 0.71× |
| **Three groups** | 4/24 | 17/24 · 1.39× | 7.61× | 16/24 · 1.25× | 9/24 · 0.88× |
| Sparse symmetric, 20–60 vectors | 12/12 | 12/12 · 1.38× | 1.97× | 11/12 · 1.37× | 11/12 · 1.15× |

Each pair shows wins and the geometric mean of the competitor’s median
elapsed time divided by eigencore’s. A ratio above 1× favors eigencore.
For each matrix we took the fastest setting of RSpectra 0.16.2 or,
where applicable, PRIMME 3.2.6 that returned the requested set and
passed the vector checks in all seven rounds. Nonsymmetric comparisons
ask for right eigenvectors. The separate upstream column compares with
`8847ab2`. We used R 4.5.1 on an Apple M3 Max with one thread per
solver and BLAS. The [summary](eigen-2.0.0-guarded-summary.csv) also
gives process times, counts of qualified pairs and results against each
earlier build.

On the original inputs, eigencore beat the best RSpectra setting on
19 of 24 problems and the default on 20 of the 22 where it qualified.
All 17 wins against the fastest alternative held when we removed any
one round. The [preceding run](eigen-2.0.0-blocks-original.csv) had
21 wins on the same matrices. Five wins with ratios below 1.05×
became losses and one loss became a win. **Both runs had 16 wins
with ratios of at least 1.05×.** The higher-rank cases count separately.
Their time ratio against the draft was 1.001×.

On draws 89 and 90 the ratio against the previous build `6d6de88`
on the three groups combined was 0.995× on Accelerate and 1.033×
on OpenBLAS. The [packed Cholesky factor](../docs/guarded-cholesky.md)
helped OpenBLAS on the leading dense problems. Nine of 12 ran faster,
with a ratio of 1.068× over all 12. The two wins against alternatives
both came on the 3,271-row covariance problems, which used no factor.
On the 1,939-row covariance matrices, separate profiling put the
factorization at 65–67% of the total time on OpenBLAS and 34–38% on
Accelerate. See `qa/blas-phase.csv` and `qa/leading-phase.csv` in
the [local archive](../docs/plans/2.0.0-integration.md#evidence-for-8c18566).

![Eigencore time ratios against the fastest accurate alternative on draws 89 and 90, by BLAS and problem.](eigen-2.0.0-guarded.png)

### Does the result hold across sizes?

On draws 91–98, eigencore won **60 of 80 on Accelerate and 37 on
OpenBLAS**. Removing any one round preserved 57 and 37 wins. The
previous build withheld a certificate on one sparse magnitude case.
The two columns comparing with that build use 79 pairs. All 80
problems qualified for comparison with the fastest alternative.

| Problem | [vs previous, Accelerate](eigen-2.0.0-guarded-density.csv) | [vs previous, OpenBLAS](eigen-2.0.0-guarded-density-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| Triangular nonsymmetric | 8/16 · 1.01× | 10/16 · 1.01× | 12/16 · 1.38× | 14/16 · 1.41× |
| General by magnitude | 10/15 · 1.01× | 8/15 · 1.01× | 12/16 · 1.09× | 10/16 · 1.13× |
| General by real part | 6/16 · 1.00× | 7/16 · 1.01× | 13/16 · 1.23× | 13/16 · 1.23× |
| Leading dense eigenvector | 19/32 · 0.99× | 26/32 · 1.12× | 23/32 · 1.12× | 0/32 · 0.65× |
| **All sizes** | 43/79 · 1.00× | 51/79 · 1.05× | 60/80 · 1.18× | 37/80 · 0.96× |

The general nonsymmetric results depend on rank, size and spectrum.
On both libraries, eigencore lost both sparse magnitude cases on
draws 89–90 but won six of eight in the size study. It took 25 of
the 32 general problems with Accelerate and 23 with OpenBLAS.

**With OpenBLAS, eigencore lost all 32 leading dense comparisons**, even
though 21 cases gained at least 1.05× over the previous build.
On Accelerate eigencore won 23 of 24 covariance and indefinite cases.
PRIMME won all eight decaying spectra on both libraries.

### Where does the smaller factor help?

Draws 99–104 cover 512 to 767 rows, below the old threshold of 768.
Each size contributes a covariance problem, two indefinite problems
and a decaying spectrum. We kept these 24 cases separate.

| BLAS | vs previous, all 24 | vs previous, covariance and indefinite | vs fastest RSpectra | vs fastest alternative |
|---|---:|---:|---:|---:|
| [Accelerate](eigen-2.0.0-guarded-short.csv) | 17/24 · 1.02× | 15/18 · 1.03× | 7/24 · 0.73× | 7/24 · 0.72× |
| [OpenBLAS](eigen-2.0.0-guarded-short-openblas.csv) | 19/24 · 1.25× | 18/18 · 1.32× | 0/24 · 0.44× | 0/24 · 0.44× |
| [R reference](eigen-2.0.0-guarded-short-reference.csv) | 19/24 · 2.79× | 18/18 · 3.97× | 20/24 · 2.09× | 20/24 · 2.01× |

On R’s reference BLAS, eigencore beat default RSpectra on all 24
problems. The fastest accurate RSpectra setting beat eigencore on
four. These ratios compare packages using the same BLAS and say
nothing about which BLAS is fastest in absolute terms.

### Can we distinguish a close sparse pair?

On [draw 79](eigen-2.0.0-guarded-boundary.csv), both builds found
the correct 12 roots in all seven starts on each library. The previous
build withheld a certificate. Allowing it to search the entire
complement of dimension 1,357 resolved the order. The new build
verified a larger set of 18, ranked those roots on the original
matrix and checked the six just outside the requested set from
another independent start. It kept the same resolution of 0.0001.

| Method | Accelerate median | OpenBLAS median | Extra R vector heap, both |
|---|---:|---:|---:|
| Previous, inconclusive | 67.5 ms | 77.2 ms | 12.1 MiB |
| Previous, exhaustive | 935.9 ms | 2,188.6 ms | 87.1 MiB |
| Current, probed | 54.6 ms | 53.8 ms | 10.9 MiB |

Heap measurements exclude native workspaces. Draw 79 was a known
failure used in development. The [independent probes](../docs/sparse-magnitude.md)
give numerical evidence and can miss roots of a nonnormal matrix.

Draw 95 independently tested the same difficulty. The relative gap
between roots 12 and 13 was 0.0000841. Both earlier builds returned
the correct set but withheld a certificate. The new solver passed all
19 trials on each library. In a separate replay of the seven external
comparison starts per library, all 14 used the enlarged window and
checked its outer boundary. RSpectra with a wide search still won,
taking 42.9 versus 62.4 ms with Accelerate and 43.1 versus 66.5 ms
with OpenBLAS. See `qa/magnitude/` and the draw 95 rows in the size
study above.

### How sensitive are the results to the clock and interface?

A [repeat on the original inputs](eigen-2.0.0-guarded-precision.csv)
used a microsecond process clock. Each of three groups used seven
starts. The elapsed win totals were 16, 17 and 18, with 15 common to
all three. Process time gave 17, 17 and 19, with 16 in common.
All 504 candidate runs passed. On the original seven starts none of
the 1,092 accuracy decisions changed. The repeat measures sensitivity
on familiar matrices and leaves the main results unchanged.

We also timed 2,472 calls through the compatible interfaces on
draws 89 and 90. The first row compares with the fastest qualifying
RSpectra setting. The last three compare with default RSpectra,
reading only the indicated half when one triangle is supplied.

| Interface | Accelerate | OpenBLAS |
|---|---:|---:|
| `eigs()` | [5/12 · 1.02×](eigen-2.0.0-guarded-eigs.csv) | [6/12 · 1.04×](eigen-2.0.0-guarded-eigs-openblas.csv) |
| `eigs_sym()`, full | [10/12 · 1.41×](eigen-2.0.0-guarded-eigs-sym.csv) | [3/12 · 0.75×](eigen-2.0.0-guarded-eigs-sym-openblas.csv) |
| `eigs_sym()`, lower | 9/12 · 1.28× | 2/12 · 0.69× |
| `eigs_sym()`, upper | 6/12 · 1.20× | 2/12 · 0.69× |

### Accuracy and scope

All 6,460 eigencore timings among the 23,364 primary trials passed.
The maximum backward error under the benchmark scaling was below
5e−9 and the largest eigenvalue-set error used less than 8.24% of its allowance.
A second check used spectral-norm bounds on the reported comparisons.
Six upstream runs needed per-vector residuals to establish that bound.
All six passed. No diagnostic replaced a measured time.

See the [protocol and platform checks](../docs/plans/2.0.0-integration.md#guarded-counts-and-crowded-sparse-spectra)
for `8c18566`. These are local real-matrix results. The complex
Hermitian failure on system Accelerate with R 4.5.1 also reproduced
in base R. Hosted and Windows checks remain outstanding.

## 2.0.0 dense triangular solves and input validation, 25 December 2026

**Eigencore won 21 of the 24 original problems, up from four in the
draft.** On the same inputs it beat the draft on all 24 by a geometric
mean of 2.15×. It beat the fastest accurate RSpectra setting on 22.
With new seeds, eigencore won 19 of 24 with Accelerate and 12 with
OpenBLAS. Leading dense eigenvectors account for the largest difference
between the libraries.

| Problem | [Draft wins](eigen-2.0.0.csv) | [Original, Accelerate](eigen-2.0.0-blocks-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-blocks.csv) | [New, OpenBLAS](eigen-2.0.0-blocks-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 · 1.40× | 105.26× | 3/4 · 1.37× | 4/4 · 1.40× |
| General nonsymmetric | 1/8 | 7/8 · 1.37× | 3.33× | 6/8 · 1.20× | 6/8 · 1.18× |
| Leading dense eigenvector | 1/12 | 10/12 · 1.52× | 5.84× | 10/12 · 1.46× | 2/12 · 0.67× |
| **Three groups** | 4/24 | 21/24 · 1.45× | 7.84× | 19/24 · 1.35× | 12/24 · 0.92× |
| Sparse symmetric, 20–60 vectors | 12/12 | 12/12 · 1.39× | 2.04× | 12/12 · 1.44× | 10/12 · 1.19× |

Paired entries give wins and the geometric mean of the competitor’s
median time divided by eigencore’s. Above 1× favors eigencore. For each
matrix we chose the fastest RSpectra or PRIMME setting that returned the
requested eigenvalues and passed the vector checks in all seven rounds.
PRIMME competed on symmetric problems. The upstream column compares
with `8847ab2`. The 12 higher-rank problems count separately. On the
original higher-rank problems the time ratio against the draft was 0.997×.

On the original inputs, RSpectra won once on a sparse general problem
ordered by magnitude and once on a small covariance matrix. PRIMME
won once on a decaying spectrum. Of the 21 wins, 16 had ratios of at
least 1.05×. Default RSpectra qualified on 22 of 24 inputs. Eigencore
beat it on 21.

Most of the improvement over the draft was already in `dbb50a0`.
Against that build on draws 73 and 74, `6d6de88` gained 1.5% with
Accelerate and 2.3% with OpenBLAS by geometric mean speed ratio. The
dense leading-vector gain was 3% on each. On both libraries, eigencore
lost the two sparse magnitude cases and the two decaying spectra.
With OpenBLAS the two dense leading-vector wins came on the 3,271-row
covariance matrices.

![Time ratios for 18 designs on two new draws, comparing Accelerate and OpenBLAS.](eigen-2.0.0-blocks.png)

### Where does the advantage hold?

Draws 75–82 use new seeds for the sizes, ranks and densities of draws
59–66. General sparse matrices have three to twelve entries per row
on average. The first two columns compare with `dbb50a0`.

**Eigencore won 56 of 80 requests with Accelerate and 33 with OpenBLAS.**
Neither library certified the 12 eigenpairs on draw 79’s sparse magnitude
problem. This counts as a non-win. The table uses the 79 comparable
problems for time ratios and shows their denominators.

| Problem | [vs previous, Accelerate](eigen-2.0.0-blocks-density.csv) | [vs previous, OpenBLAS](eigen-2.0.0-blocks-density-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| Triangular nonsymmetric | 7/16 · 1.00× | 8/16 · 1.00× | 13/16 · 1.37× | 13/16 · 1.39× |
| General by magnitude | 6/15 · 1.00× | 4/15 · 1.00× | 6/15 · 0.93× | 7/15 · 0.93× |
| General by real part | 11/16 · 1.00× | 9/16 · 1.00× | 13/16 · 1.33× | 13/16 · 1.32× |
| Leading dense eigenvector | 28/32 · 1.04× | 24/32 · 1.03× | 24/32 · 1.21× | 0/32 · 0.60× |
| **All sizes** | 52/79 · 1.01× | 45/79 · 1.01× | 56/79 · 1.21× | 33/79 · 0.91× |

On each library, eigencore won all eight dense real-part problems and
three of the seven comparable sparse magnitude problems. With Accelerate
it won every symmetric covariance and indefinite problem. PRIMME won
all eight decaying spectra on both libraries. **With OpenBLAS, eigencore
lost all 32 dense symmetric problems** despite beating the previous
build on 24.

On the new fixed-size draws, separate profiling measured how much time
went into the factorization used to count and refine eigenpairs. For
the 1,939-row covariance problems the median share was 69% on OpenBLAS
and 36% on Accelerate. For the indefinite largest-magnitude problems
it was 76% and 47%.

### Can the solver exploit dense triangular structure?

The original triangular cases use sparse storage. The [new direct
solve](../docs/dense-triangular.md) also handles dense real inputs
that can be ordered into triangular form with diagonal blocks of size
one or two. Draws 83–88 include lower, upper and permuted matrices of
order 593 to 2,371. Each row includes both real and complex eigenvalues.

| Layout | [vs previous, Accelerate](eigen-2.0.0-blocks-triangular.csv) | [vs previous, OpenBLAS](eigen-2.0.0-blocks-triangular-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| Banded | 12/12 · 12.24× | 12/12 · 16.49× | 10/12 · 2.44× | 12/12 · 3.87× |
| Full triangle | 12/12 · 9.73× | 12/12 · 14.13× | 10/12 · 1.93× | 12/12 · 3.11× |
| Permuted triangle | 12/12 · 6.61× | 12/12 · 9.46× | 8/12 · 1.39× | 12/12 · 2.30× |
| **Dense triangular** | 36/36 · 9.24× | 36/36 · 13.01× | 28/36 · 1.87× | 36/36 · 3.03× |

The new solver beat the previous build on all 36 matrices on each
library. It returned the selected roots from the diagonal blocks in all
1,368 timed calls. With Accelerate, RSpectra won all six 593-row
problems and one permuted problem each at 863 and 1,163 rows. Removing
any single round and reselecting the best qualifying RSpectra setting
preserved every win and loss on both libraries.

### Application data and compatible interfaces

On five Matrix examples, eigencore beat upstream on all four comparable
problems. It beat the best external setting on just one of five with
[Accelerate](eigen-2.0.0-blocks-applications.csv) and
[OpenBLAS](eigen-2.0.0-blocks-applications-openblas.csv). On
`wrld_1deg` it recovered the requested 24 copies of the leading eigenvalue.
Upstream withheld certification. The fastest alternative, block PRIMME
with a shifted preconditioner, took 1.49× and 2.62× as long respectively.
For the county walk, shifted RSpectra won with right vectors alone.
When both bases were required, eigencore won on both libraries.

On draws 73 and 74, `eigs()` beat the fastest accurate RSpectra setting
on 10 of 12 nonsymmetric problems on [Accelerate](eigen-2.0.0-blocks-eigs.csv)
and [OpenBLAS](eigen-2.0.0-blocks-eigs-openblas.csv). We also compared
`eigs_sym()` with the same call in RSpectra. For a full matrix, stored
lower triangle and stored upper triangle, the wins were 11, 9 and 9 of
12 on [Accelerate](eigen-2.0.0-blocks-eigs-sym.csv) and 3, 1 and 2 of
12 on [OpenBLAS](eigen-2.0.0-blocks-eigs-sym-openblas.csv). The 720
eigencore results on these interfaces and the application examples all
qualified. They count separately from the main studies.

### Accuracy and timing sensitivity

The comparisons used one thread on an Apple M3 Max with R 4.5.1,
Matrix 1.7.3, RSpectra 0.16.2 and PRIMME 3.2.6. Build comparisons
used six alternating rounds. Across 23,868 main trials, 6,422 of 6,460
eigencore results qualified. All 38 inconclusive results came from
the one sparse matrix above. Each returned the requested values
within tolerance. Allowing a [full search of the remaining
space](eigen-2.0.0-blocks-boundary.csv) certified all seven starts on
each library at substantially higher cost. The table retains the
original results.

On the original inputs, 20 of 21 wins held when we omitted any one
round and reselected the fastest qualifying setting. Some CPU times
tied to the nearest millisecond. In a separate [microsecond timing
check](eigen-2.0.0-blocks-precision.csv), the same seven starts gave
20 wins by elapsed time. Two more groups of seven gave 20 and 19.
The geometric mean time ratios were 1.43×, 1.42× and 1.45×. Eigencore
won the same 18 problems in all three groups. All 504 eigencore
results qualified.

See [how to reproduce the studies, the numerical checks and the platform
limits](../docs/plans/2.0.0-integration.md#dense-triangular-solves-and-input-validation).

## 2.0.0 leading eigenpairs across sizes and densities, 25 December 2026

**Eigencore won 20 of the original 24 problems, up from four in the
draft.** On the same matrices, it beat the draft on all 24 by a
geometric mean of 2.09×. It beat the fastest qualifying RSpectra
setting on 22. PRIMME won both dense problems with a decaying spectrum.
RSpectra won both sparse general problems ordered by magnitude.

| Problem | [Draft wins](eigen-2.0.0.csv) | [Original, Accelerate](eigen-2.0.0-magnitude-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-magnitude.csv) | [New, OpenBLAS](eigen-2.0.0-magnitude-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 · 1.44× | 103.47× | 4/4 · 1.43× | 4/4 · 1.44× |
| General nonsymmetric | 1/8 | 6/8 · 1.39× | 3.36× | 5/8 · 1.27× | 5/8 · 1.28× |
| Leading dense eigenvector | 1/12 | 10/12 · 1.46× | 5.67× | 10/12 · 1.46× | 2/12 · 0.65× |
| **Three groups** | 4/24 | 20/24 · 1.43× | 7.73× | 19/24 · 1.39× | 11/24 · 0.93× |
| Sparse symmetric, 20–60 vectors | 12/12 | 11/12 · 1.35× | 1.98× | 12/12 · 1.35× | 7/12 · 1.09× |

Each entry gives wins against the fastest accurate alternative and the
geometric mean of its median time divided by eigencore’s. Above 1× favors
eigencore. The alternatives were RSpectra settings and, on symmetric
matrices, PRIMME settings. A setting had to return the requested set and
pass the vector checks in all seven rounds. Default RSpectra qualified
on 22 of the original 24 problems. Eigencore beat it on 21. The upstream
column compares eigencore with `8847ab2`. The last row is a separate
study of higher ranks.

On draws 57 and 58, eigencore beat the previous build `c258b33` on 23
of 24 problems with Accelerate (1.14× overall) and 22 with OpenBLAS
(1.10×). **The eight-win difference between libraries against external
solvers came from dense leading vectors.** On both libraries eigencore
won all four general real-part problems and one of four general
magnitude problems. Checking for missing roots took about half the
time on the sparse magnitude problems.

![Speed ratios on draws 57 and 58. The largest differences between BLAS libraries are for one dense symmetric eigenvector.](eigen-2.0.0-magnitude.png)

### What changes with size, rank and sparse density?

Draws 59–66 vary the dimensions and the requested rank. General
sparse matrices have three to twelve stored entries per row on average.
The first two columns compare with `c258b33` and the last two use the
fastest accurate alternative for each input.

| Problem | [vs previous, Accelerate](eigen-2.0.0-magnitude-density.csv) | [vs previous, OpenBLAS](eigen-2.0.0-magnitude-density-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| Triangular nonsymmetric | 13/16 · 1.04× | 15/16 · 1.05× | 13/16 · 1.36× | 13/16 · 1.37× |
| General by magnitude | 14/16 · 1.18× | 14/16 · 1.18× | 12/16 · 1.17× | 12/16 · 1.19× |
| General by real part | 13/16 · 1.13× | 13/16 · 1.13× | 14/16 · 1.47× | 15/16 · 1.45× |
| Leading dense eigenvector | 32/32 · 1.19× | 32/32 · 1.06× | 24/32 · 1.18× | 0/32 · 0.57× |
| **All sizes** | 72/80 · 1.15× | 74/80 · 1.09× | 63/80 · 1.27× | 40/80 · 0.95× |

With Accelerate, eigencore won all eight covariance cases and all 16
indefinite cases. It lost all eight with a decaying spectrum. **With
OpenBLAS, eigencore improved over the previous build on all 32 dense
problems but lost all 32 to an external solver.** In separate runs on draws 57 and 58, factorization took 70% of
total time for the 1,939-row covariance matrices on OpenBLAS and 37%
on Accelerate. It took 76% and 52% for the indefinite largest-magnitude
problems.

### How much does avoiding factorization save?

On draws 67–72, eigenvalue magnitudes decay as `i^(-p)`. By checking
[up to eight more residual intervals](../docs/dense-separation.md),
eigencore reduced the number of solves requiring factorization from
23 to zero in [216 matched solves per library](eigen-2.0.0-magnitude-counts.csv).
The largest gains were at `p = 0.66`. RSpectra or PRIMME still won
every problem on each library.

| Exponent | [vs previous, Accelerate](eigen-2.0.0-magnitude-power-repeat.csv) | [vs previous, OpenBLAS](eigen-2.0.0-magnitude-power-repeat-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| 0.66 | 6/6 · 1.92× | 6/6 · 2.93× | 0/6 · 0.59× | 0/6 · 0.45× |
| 0.73 | 6/6 · 1.11× | 6/6 · 1.12× | 0/6 · 0.65× | 0/6 · 0.51× |
| 0.76, alternating signs | 6/6 · 1.12× | 6/6 · 1.10× | 0/6 · 0.66× | 0/6 · 0.51× |
| 0.79 | 6/6 · 1.12× | 5/6 · 1.08× | 0/6 · 0.66× | 0/6 · 0.53× |
| 0.85 | 6/6 · 1.15× | 6/6 · 1.11× | 0/6 · 0.68× | 0/6 · 0.55× |
| 0.99 | 6/6 · 1.13× | 6/6 · 1.10× | 0/6 · 0.65× | 0/6 · 0.53× |
| **All six spectra** | 36/36 · 1.23× | 35/36 · 1.29× | 0/36 · 0.65× | 0/36 · 0.51× |

### Accuracy and repeatability

The studies used one thread on an Apple M3 Max with R 4.5.1, Matrix 1.7.3,
RSpectra 0.16.2 and PRIMME 3.2.6. Comparisons between builds used six
alternating rounds. All 6,460 timed results for `dbb50a0` across 23,364
trials passed the checks. A separate stress test found no approvals of
intentionally incomplete sets in 4,032 configurations per library. The
verifier left 1,426 correct sets unresolved on each. These tests cannot
exclude missed roots on other matrices.

Dropping any one round and reselecting the fastest qualifying setting
preserved all win and loss decisions for the three main groups on
the original and new 24-problem studies. One of 80 decisions on each
library crossed parity in the size study. For the three groups, CPU time
gave the same win totals as elapsed time on the new inputs. The original
replay used the coarser `proc.time()` clock for CPU time and gave
17 wins by that measure.
See the [protocol and platform limits](../docs/plans/2.0.0-integration.md#leading-eigenpairs-across-sizes-and-densities).

## 2.0.0 leading eigenpairs and dense spectral counts, 24 December 2026

**Eigencore won 17 of the 24 original problems, up from four in the
draft.** It ran faster than the draft on all 24, by a geometric mean
of 1.77×. On new draws it won 17 of 24 with Accelerate and 12 with
OpenBLAS. The largest gap between the libraries was for one dense
symmetric eigenvector.

| Problem | [Draft](eigen-2.0.0.csv) | [Original, Accelerate](eigen-2.0.0-interior-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-interior.csv) | [New, OpenBLAS](eigen-2.0.0-interior-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 · 1.38× | 98.04× | 4/4 · 1.38× | 4/4 · 1.39× |
| General nonsymmetric | 1/8 | 5/8 · 1.16× | 2.75× | 5/8 · 1.15× | 6/8 · 1.16× |
| Leading dense eigenvector | 1/12 | 8/12 · 1.21× | 4.69× | 8/12 · 1.20× | 2/12 · 0.59× |
| **Three groups** | 4/24 | 17/24 · 1.22× | 6.52× | 17/24 · 1.21× | 12/24 · 0.85× |
| Sparse symmetric, 20–60 vectors | 12/12 | 11/12 · 1.34× | 1.97× | 12/12 · 1.35× | 8/12 · 1.08× |

Each entry gives wins and the geometric mean of the fastest accurate
alternative’s median time divided by eigencore’s. A ratio above one favors
eigencore. The alternatives were settings of RSpectra and, on symmetric
problems, PRIMME. They had to return the requested eigenvalues and pass
the vector checks in all seven rounds. The upstream comparison uses
`8847ab2`. Default RSpectra qualified on 22 of the original 24 problems.
Eigencore beat it on 19.

**Where time still goes.** On the original general matrices eigencore won
all four real-part problems and one of the four magnitude problems.
On draws 49 and 50, checking for missed eigenvalues took about 38% of
the time for sparse magnitude problems on Accelerate and 41% on OpenBLAS.
For the 1,939-row covariance matrices, the factorization used to verify
the leading eigenvalue took 48% and 67%, respectively. These estimates
come from separate runs.

![Relative speed of leading eigenpairs on draws 49 and 50. The widest gaps between libraries occur on dense symmetric matrices.](eigen-2.0.0-interior.png)

### When a dense solve can skip factorization

The last change in `c258b33` had little effect on the 24 standard problems.
Their geometric mean speed relative to `a752f65` was 0.998× on Accelerate
and 1.002× on OpenBLAS. It helped on matrices where a few eigenvalues
account for most of the squared Frobenius norm. The solver can now use
[residual bounds on up to four more eigenvectors](../docs/dense-separation.md)
to rule out a second eigenvalue near the requested end.

On 36 new matrices with eigenvalue magnitudes proportional to `i^(-p)`,
the number of solves that required a factorization fell from 126 to 26
in [216 paired trials per library](eigen-2.0.0-interior-counts.csv).
The extra intervals contributed to 130 counts. The speedup was largest
near an exponent of 0.79. **An external solver still won all 36 cases
on each library.**

| Exponent | [vs previous, Accelerate](eigen-2.0.0-interior-concentrated.csv) | [vs previous, OpenBLAS](eigen-2.0.0-interior-concentrated-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| 0.66 | 2/6 · 1.03× | 2/6 · 1.05× | 0/6 · 0.29× | 0/6 · 0.15× |
| 0.73 | 6/6 · 2.00× | 6/6 · 3.11× | 0/6 · 0.56× | 0/6 · 0.47× |
| 0.76, alternating signs | 6/6 · 2.25× | 6/6 · 3.84× | 0/6 · 0.64× | 0/6 · 0.51× |
| 0.79 | 6/6 · 2.30× | 6/6 · 4.11× | 0/6 · 0.60× | 0/6 · 0.50× |
| 0.85 | 4/6 · 1.54× | 3/6 · 1.96× | 0/6 · 0.58× | 0/6 · 0.48× |
| 0.99 | 3/6 · 1.00× | 1/6 · 0.99× | 0/6 · 0.55× | 0/6 · 0.50× |
| **All six spectra** | 27/36 · 1.60× | 24/36 · 2.15× | 0/36 · 0.52× | 0/36 · 0.40× |

On the 18 development matrices in draws 43–48, the new count improved
11 cases on [Accelerate](eigen-2.0.0-interior-decay.csv) by a geometric
mean of 1.16× over all 18 and 12 cases on
[OpenBLAS](eigen-2.0.0-interior-decay-openblas.csv) by 1.27× overall.
RSpectra or PRIMME won all 18 on both libraries.

### What the comparisons cover

The runs used one thread on an Apple M3 Max with R 4.5.1, Matrix 1.7.3,
RSpectra 0.16.2 and PRIMME 3.2.6. Comparisons between builds used six
alternating rounds. All 4,104 timed eigencore results across 14,508
trials passed the accuracy checks. A separate replay checked 1,404
solutions against known spectra. A numerical probe can still miss roots.

Dropping any one round and reselecting the fastest qualifying setting
preserved the 17 wins on both sets of Accelerate inputs. Two of the 12
OpenBLAS wins crossed parity on that check. CPU time gave the same win
counts on the new draws and 16 on the original inputs.
See the [protocol, checks and platform limits](../docs/plans/2.0.0-integration.md#counting-separated-dense-eigenvalues).

## 2.0.0 dense setup and single-vector solves, 24 December 2026

**On the 24 original matrices, eigencore beat the fastest accurate
alternative 17 times, up from four in the draft.** It ran faster
than the draft on all 24, by a geometric mean of 1.77×. On new matrices
the same solver won 17 of 24 with Accelerate and ten with OpenBLAS.

| Problem | [Draft](eigen-2.0.0.csv) | [Original, Accelerate](eigen-2.0.0-setup-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-setup.csv) | [New, OpenBLAS](eigen-2.0.0-setup-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 · 1.39× | 100.22× | 4/4 · 1.39× | 4/4 · 1.40× |
| General nonsymmetric | 1/8 | 5/8 · 1.15× | 2.78× | 4/8 · 1.07× | 4/8 · 1.08× |
| Leading dense eigenvector | 1/12 | 8/12 · 1.22× | 4.77× | 9/12 · 1.24× | 2/12 · 0.58× |
| **Three groups** | 4/24 | 17/24 · 1.22× | 6.61× | 17/24 · 1.20× | 10/24 · 0.83× |
| Sparse symmetric, 20–60 vectors | 12/12 | 11/12 · 1.35× | 1.99× | 12/12 · 1.36× | 9/12 · 1.09× |

The table counts wins over the fastest qualifying setting of RSpectra
or, for symmetric problems, PRIMME. Each had to return the requested
eigenvalues and accurate vectors in all seven rounds. Ratios divide
the competitor's median elapsed time by eigencore's, then take the
geometric mean over matrices. Above one favors eigencore. The upstream
column uses `8847ab2`. Default RSpectra qualified on 22 of the 24
original cases. Eigencore beat it on 19.

**General problems.** On the original inputs eigencore won all four
real-part comparisons and one of the four largest-magnitude comparisons.
RSpectra won both new sparse magnitude cases with each library.
In separate runs, the median share of time spent checking for missed
eigenvalues on these cases was 44% with Accelerate and 52% with OpenBLAS.

**One dense eigenvector.** On draws 41 and 42, eigencore beat the previous
build (`e05e770`) in 10 of 12 cases with Accelerate and 11 with OpenBLAS.
OpenBLAS still trailed external methods on ten. Its factorization took
67% of the time on the 1,939-row covariance problems and 79% on the
indefinite magnitude problems.

![Speed on draws 41 and 42. The BLAS libraries have similar wins on nonsymmetric problems and diverge most on single dense eigenvectors.](eigen-2.0.0-setup.png)

### Full and triangular inputs to `eigs_sym()`

We also called `eigs_sym()` directly on the same 12 dense inputs,
using the full matrix, just the lower triangle and just the upper
triangle. Eigencore now checks a full symmetric matrix once and makes
at most one private copy for a selected triangle. It beat the previous
build in all 36 comparisons with each library. Against default RSpectra
it won 27 of 36 with Accelerate and four with OpenBLAS. These six-round
comparisons reuse the same matrices and stay separate from the table above.

| Input | [vs previous, Accelerate](eigen-2.0.0-setup-interface.csv) | [vs previous, OpenBLAS](eigen-2.0.0-setup-interface-openblas.csv) | vs RSpectra, Accelerate | vs RSpectra, OpenBLAS |
|---|---:|---:|---:|---:|
| Full | 12/12 · 1.36× | 12/12 · 1.24× | 11/12 · 1.34× | 2/12 · 0.65× |
| Lower | 12/12 · 3.34× | 12/12 · 2.45× | 9/12 · 1.23× | 1/12 · 0.60× |
| Upper | 12/12 · 3.59× | 12/12 · 2.57× | 7/12 · 1.15× | 1/12 · 0.62× |

### A closer look at decaying spectra

Across 18 more matrices with eigenvalues proportional to `i^(-p)`,
the new solver beat the previous one 18 times on Accelerate and 17 on
OpenBLAS. A narrow RSpectra search or PRIMME was faster in every case.
The test varied the dimension, sign and requested end of the spectrum.

| Exponent | [vs previous, Accelerate](eigen-2.0.0-setup-decay.csv) | [vs previous, OpenBLAS](eigen-2.0.0-setup-decay-openblas.csv) | vs fastest, Accelerate | vs fastest, OpenBLAS |
|---|---:|---:|---:|---:|
| 0.85 | 6/6 · 1.05× | 5/6 · 1.04× | 0/6 · 0.38× | 0/6 · 0.25× |
| 1.15 | 6/6 · 1.08× | 6/6 · 1.10× | 0/6 · 0.53× | 0/6 · 0.47× |
| 1.65 | 6/6 · 1.08× | 6/6 · 1.11× | 0/6 · 0.43× | 0/6 · 0.38× |
| **All rates** | 18/18 · 1.07× | 17/18 · 1.08× | 0/18 · 0.44× | 0/18 · 0.35× |

All 3,168 timed solves by `a752f65` across the seven comparisons
passed the residual and requested-set checks. The wins in the three
target groups survived leaving out any one round and reselecting the
competitor. CPU time gave the same totals on both new draws combined.
On the original inputs it gave 15 wins, as both four-pair triangular
comparisons rounded to two milliseconds per solve.

The measurements use one thread on one Apple M3 Max. The new draws
cover two matrices per standard problem. A numerical probe can miss
a root. The [protocol and checks](../docs/plans/2.0.0-integration.md#dense-setup-and-single-vector-solves)
also cover the separate complex LAPACK failure on R 4.5.1 with
Accelerate.

## 2.0.0 real-part targets and matrix sizes, 24 December 2026

**Eigencore won 17 of the 24 original cases, up from four in the draft.**
It beat the draft on all 24, averaging 1.74× its speed. On two new draws
it won 16 of 24 with Accelerate and nine with OpenBLAS. The difference
between libraries came entirely from the dense single-vector cases.

| Problem | [Draft](eigen-2.0.0.csv) | [Original, Accelerate](eigen-2.0.0-real-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-real.csv) | [New, OpenBLAS](eigen-2.0.0-real-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 · 1.37× | 98.25× | 4/4 · 1.45× | 4/4 · 1.47× |
| General nonsymmetric | 1/8 | 5/8 · 1.16× | 2.79× | 4/8 · 1.00× | 4/8 · 0.99× |
| Leading dense eigenvector | 1/12 | 8/12 · 1.17× | 4.53× | 8/12 · 1.13× | 1/12 · 0.55× |
| **Three groups** | 4/24 | 17/24 · 1.20× | 6.43× | 16/24 · 1.13× | 9/24 · 0.79× |
| Sparse symmetric, 20–60 vectors | 12/12 | 11/12 · 1.34× | 1.98× | 12/12 · 1.35× | 9/12 · 1.10× |

Wins compare with the fastest qualifying setting of RSpectra or, for
symmetric problems, PRIMME. Each setting had to return the requested set
in all seven rounds. The ratios are geometric means of competitor time
divided by eigencore time, using the median for each matrix. Above one
favors eigencore. The upstream column compares with `8847ab2`. Default
RSpectra qualified on 23 new target cases. Eigencore beat it on 19 with
Accelerate and ten with OpenBLAS. The [OpenBLAS replay](eigen-2.0.0-real-replay.csv)
on draws 29 and 30 gave 11/24 against the fastest qualifying settings.

![Speed ratios on draws 31 and 32. OpenBLAS trails on five of the six single-vector problems. Both libraries lead on triangular blocks and at higher sparse ranks.](eigen-2.0.0-real.png)

### Eight sizes per problem

These 80 additional matrices vary in dimension and, for general problems,
the requested number of eigenpairs. The real-part cases cover both ends
of the spectrum. We report these results separately.

| Problem | [Accelerate](eigen-2.0.0-real-sizes.csv) | [OpenBLAS](eigen-2.0.0-real-sizes-openblas.csv) |
|---|---:|---:|
| Triangular nonsymmetric | 13/16 · 1.27× | 12/16 · 1.28× |
| General, largest magnitude | 8/16 · 0.99× | 8/16 · 0.97× |
| General, extreme real part | 14/16 · 1.47× | 14/16 · 1.48× |
| Leading dense, covariance and indefinite | 19/24 · 1.23× | 0/24 · 0.56× |
| Leading dense, decaying spectrum | 0/8 · 0.43× | 0/8 · 0.40× |
| **All sizes** | 54/80 · 1.11× | 34/80 · 0.86× |

The real-part solver beat the previous build (`6ec0df4`) in 15/16
Accelerate cases and 11/16 OpenBLAS cases. The OpenBLAS dense solver
improved on 28/32 cases but still lost all 32 external comparisons.
On the separate draws 31 and 32 the factorization took 67% of total
time on medium covariance matrices and 77% on indefinite magnitude
requests. Decaying spectra required no factorization and still lost
to PRIMME.

All 5,776 timed eigencore solves passed the residual and requested-set
checks. Every win in the three target groups survived dropping any one
round and reselecting the fastest eligible competitor. CPU time gave the
same totals on the original matrices and in the size study, and 14 and
eight wins on the two new draws. Results apply to one thread on one
Apple M3 Max. See the [protocol, two amendments and reproduction steps](../docs/plans/2.0.0-integration.md#real-part-targets-and-matrix-sizes).

## 2.0.0 extreme eigenpairs, 24 December 2026

**On the original matrices, eigencore won 17 of 24 comparisons
against the fastest accurate alternative, up from four in the draft.**
It beat the draft on all 24, reducing elapsed time by 41% on average.
On two new draws it won 14 of 24 with Accelerate and 9 of 24 with
OpenBLAS. The largest remaining gap is a single dense eigenvector
on OpenBLAS.

| Problem | [Draft](eigen-2.0.0.csv) | [Original matrices](eigen-2.0.0-extremes-original.csv) | Original vs upstream | [New, Accelerate](eigen-2.0.0-extremes.csv) | [New, OpenBLAS](eigen-2.0.0-extremes-openblas.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 4/4 · 1.37× | 94.47× | 4/4 · 1.40× | 3/4 · 1.37× |
| General nonsymmetric | 1/8 | 5/8 · 1.12× | 2.63× | 4/8 · 1.13× | 4/8 · 1.15× |
| Leading dense eigenvector | 1/12 | 8/12 · 1.14× | 4.42× | 6/12 · 1.13× | 2/12 · 0.57× |
| **Three groups** | 4/24 | 17/24 · 1.17× | 6.20× | 14/24 · 1.17× | 9/24 · 0.83× |
| Sparse symmetric, 20–60 vectors | 12/12 | 12/12 · 1.40× | 1.98× | 12/12 · 1.44× | 10/12 · 1.16× |

The draft column lists wins. The three matrix comparisons also give the
geometric mean of competitor time divided by eigencore time. The upstream
column uses `8847ab2` as the baseline. Each matrix has equal weight. A
ratio above one favors eigencore. For each matrix the competitor is
the fastest qualifying setting of RSpectra or, on symmetric problems, PRIMME. The solver must
return the requested set in every timed round. On the new draws, default
RSpectra qualified on 19 of the 24 target cases. Eigencore beat it on
15 with Accelerate and eight with OpenBLAS.

**Largest magnitude on general matrices.** All four cases improved over
`20ad71c` on each BLAS, by 1.13× on Accelerate and 1.04× on OpenBLAS.
Each provider won one dense and one sparse case against the fastest
qualifying alternative. On the original matrices these four requests
averaged 1.92× the speed of the draft and won one of four external
comparisons.

**Single dense eigenvectors on OpenBLAS.** All eight cases using the
[guarded factorization](../docs/guarded-cholesky.md) improved over
`20ad71c`, averaging 1.24× on both fresh and saved inputs. The gain across
all 12 was 1.16×, compared with 1.15× on the [saved OpenBLAS inputs](eigen-2.0.0-extremes-replay.csv).
Factorization still accounted for 68% of elapsed time on the 1,939-row
covariance problems and 75% on indefinite magnitude requests. Only the
two largest covariance cases beat the fastest external setting.

![Accelerate and OpenBLAS results for 18 problems. Both lead on dense largest magnitude and on higher sparse ranks. The gap on single dense vectors is wider on OpenBLAS.](eigen-2.0.0-extremes.png)

We fixed `6ec0df4` and the order before generating draws 29 and 30.
The comparison used one thread on an Apple M3 Max, six alternating
rounds per build comparison and seven rotating rounds for external
settings. All 2,736 timed eigencore solves passed the accuracy and
requested-set checks. All 17 original, 14 new Accelerate and nine new
OpenBLAS wins survived omitting any one round. CPU time gave 15, 13
and eight wins respectively. Two draws per problem leave substantial
uncertainty about other inputs. A numerical probe can still miss a root.
See the [reproduction steps and checks](../docs/plans/2.0.0-integration.md#extreme-eigenpairs-on-accelerate-and-openblas).

## 2.0.0 leading eigenpairs, 24 December 2026

**On the original 24 matrices, eigencore won 16 comparisons against
the fastest accurate alternative, up from four.** The optimized solver
(`20ad71c`) beat the draft (`55d02a0`) on every one of those matrices.
The geometric mean speedup of 1.68× corresponds to 41% less time.
On two new draws the lead was narrower. Eigencore won 11 of 24 and
the geometric mean ratio was 1.04×.

### Original matrices and new draws on Accelerate

| Problem | [Draft wins](eigen-2.0.0.csv) | [Latest on original matrices](eigen-2.0.0-original.csv) | Speedup over draft | Speedup over upstream | [Latest on new matrices](eigen-2.0.0-followup.csv) |
|---|---:|---:|---:|---:|---:|
| Triangular nonsymmetric | 2/4 | 3/4 · 1.31× | 1.54× | 92.74× | 2/4 · 1.29× |
| General nonsymmetric | 1/8 | 5/8 · 1.03× | 1.78× | 2.69× | 3/8 · 0.86× |
| Dense symmetric, one vector | 1/12 | 8/12 · 1.14× | 1.67× | 4.40× | 6/12 · 1.09× |
| **Three groups** | **4/24** | **16/24 · 1.13×** | **1.68×** | **6.21×** | **11/24 · 1.04×** |
| Sparse symmetric, 20–60 vectors | 12/12 | 12/12 · 1.40× | 1.02× | 1.97× | 11/12 · 1.42× |

A win means a shorter median elapsed time than the fastest qualifying
setting of RSpectra or, for symmetric problems, PRIMME. A ratio above
one favors eigencore. The two speedup columns compare revisions in
six alternating rounds on the original matrices. Upstream is `8847ab2`.
All ratios are geometric means with equal weight per matrix.

**Against default RSpectra** eigencore won 19 of 22 comparisons on
the original matrices (1.41×) and 14 of 20 on the new matrices (1.37×).
The default missed the requested set in all seven rounds on two original
and four new matrices, despite small residuals. Other settings qualified
on all six. None of the exclusions counts as a win.

**The remaining gaps depend on the requested eigenvalues.** On the new
general problems, eigencore won three of four real-part requests (1.18×)
and none of the four largest-magnitude requests (0.63×). The independent
target check took a median 53% of the time on sparse magnitude problems
and 55% on dense ones. For one symmetric vector it won both draws on
the two larger covariance problems and the smallest-eigenvalue problem.
It lost both on small covariance matrices, indefinite magnitude requests
and decaying spectra. All ten sparse requests for 24–60 vectors won.

### How the BLAS affects speed

On Apple silicon with OpenBLAS, the new layouts beat `5453cd4` on all
14 eligible matrices. The four dense general cases improved by 1.21×
and the ten eligible single-vector cases by 1.14×. The largest covariance
cases improved by 1.38×. The overall improvement on those 14 was 1.16×,
with all 14 wins surviving omission of any one round. The same 14 cases
on [the preceding inputs](eigen-2.0.0-openblas-replay.csv) improved
by 1.18×. These gains measure the change within eigencore.

Against the [fastest accurate alternative on OpenBLAS](eigen-2.0.0-openblas.csv),
eigencore won 9 of the 24 new comparisons (0.68×). It won three of four
triangular and four of eight general problems. It won both 3,271-row
covariance problems and lost the other ten single-vector cases. In
separate profiles, Cholesky for the eigenvalue count took 78–82% of
the time on the 1,939-row covariance and the two indefinite problems.
Accelerate spent 49–54% on that step. Both providers won all ten sparse
requests for 24–60 vectors.

![On the same two draws, both providers lead for dense largest real part and large covariance matrices. The middle-sized dense symmetric results depend strongly on the BLAS.](eigen-2.0.0-openblas.png)

### Checks on the comparison

* Draws 14 and 15 replay the original saved matrices. The solver and
  schedule were fixed before generating 25 and 26. Treat these as two
  new instances per problem. Repeating the same draw adds timing
  evidence without adding independent matrices.
* All 16 original and 11 new Accelerate wins survived omitting any
  one round and reselecting the competitor. CPU time gave 15 and 11 wins
  respectively. On OpenBLAS it gave eight wins on the new inputs.
* The Mac was busy during the first runs of draws 25 and 26. On the
  second draw, CPU time accounted for only 77% of elapsed time with
  Accelerate and 86% with OpenBLAS across the three groups. The
  [first Accelerate run](eigen-2.0.0-followup-load.csv) won 10 of 24
  and the [first OpenBLAS run](eigen-2.0.0-openblas-load.csv) won eight.
  Each complete comparison was repeated once, keeping inputs, seeds and
  order fixed. CPU time accounted for over 99% of elapsed time across
  those groups in each repeated external panel. The separate first
  attempt at the original replay spanned overnight sleep. All six of
  its panels were excluded and repeated.
* Across six completed comparisons, all 4,104 timed eigencore results
  passed the requested-set and accuracy checks and carried a passing
  certificate. A numerical probe can still miss a root. The
  [reproduction and validation notes](../docs/plans/2.0.0-integration.md#repeat-the-layout-comparison)
  identify the inputs, package revisions, test coverage and limitations.

## 2.0.0 leading eigenpairs, 23 December 2026

On the 24 matrices where the integration candidate had struggled,
eigencore went from **4 wins to 15** against the fastest accurate
alternative. On two new draws it won **14 of 24**. The new solver
(`5453cd4`) was faster than the draft (`55d02a0`) on all 24 matrices
in each comparison. It cut elapsed time by about 40% on both sets.

| Problem | Original wins | [Same matrices](eigen-2.0.0-replay.csv) | [New matrices](eigen-2.0.0-leading.csv) | New vs draft | New vs upstream |
|---|---:|---:|---:|---:|---:|
| Triangular blocks | 2/4 | 3/4 · 1.35× | 3/4 · 1.38× | 1.54× | 119.89× |
| Other nonsymmetric | 1/8 | 5/8 · 1.02× | 5/8 · 1.05× | 1.72× | 2.65× |
| Dense symmetric, one vector | 1/12 | 7/12 · 1.15× | 6/12 · 1.03× | 1.65× | 4.33× |
| **Three groups** | **4/24** | **15/24 · 1.13×** | **14/24 · 1.09×** | **1.65×** | **6.39×** |
| Sparse symmetric, 20–60 vectors | 12/12 | 12/12 · 1.41× | 12/12 · 1.50× | 1.02× | 1.95× |

Wins compare eigencore with the fastest qualifying setting of RSpectra
or, for symmetric problems, PRIMME. Ratios are geometric means of
competitor median time divided by eigencore median time, with equal
weight per matrix. Above 1 favors eigencore. The final two columns
compare package revisions on the new draws. Upstream is `8847ab2`.

![Eigencore leads on real-part targets, larger covariance matrices and all higher ranks. Sparse largest-magnitude and decaying-spectrum problems favor the alternatives on both draws.](eigen-2.0.0-leading.png)

**The target matters.** Eigencore led on all four real-part requests and
only one of the four general largest-magnitude requests. For one symmetric
vector, it won both draws at 1,939 and 3,271 rows on covariance matrices
and both smallest-value requests. It lost both draws for small covariance
matrices, indefinite largest-magnitude problems and decaying spectra.
[Separate checks](eigen-2.0.0-checks.csv) found three wins on larger
dense cases (4,096–6,144 rows), five of six with both left and right
vectors, and only one of five on examples from the Matrix package.

**Sensitivity.** On the new draws, 12 of the 14 wins survived omitting
any one round and reselecting the fastest setting. The first dense
nonsymmetric largest-magnitude case and the first 1,939-row covariance
case could change hands. CPU time gave 13 wins. Against default RSpectra,
eigencore won 16 of 22 eligible comparisons (1.41×). On draw 23 that
default missed the requested set in all seven rounds on the sparse
smallest-real-part and dense largest-magnitude problems. Other settings
qualified on both. Neither exclusion counted as a win.

**The BLAS matters.** These results use Accelerate on an Apple M3 Max.
With [OpenBLAS on the same inputs](eigen-2.0.0-blas.csv), eigencore beat
the draft in all 24 comparisons (1.36×) but led external alternatives
in only nine (0.68×). It won all four triangular cases, five of eight
general problems and none of the 12 dense problems (0.41×). In separate
profiles, the Cholesky factorization used to verify the target consumed
about three quarters of solve time on the 1,939-row covariance and both
indefinite problems. Higher ranks won 10 of 12 comparisons (1.13×).

**How to check the result.** The [reproduction commands](../docs/plans/2.0.0-integration.md#repeat-the-leading-eigenpair-comparison)
use six alternating rounds per pair of builds and seven rotating rounds
against external solvers. All settings must meet the residual and
requested-set checks in every round. All 684 timed candidate results
in each main comparison passed and carried a certificate. The tests
distinguish an independent probe from a proof by inertia. A direct
Accelerate factorization that used extra cores despite a one-thread
setting was removed before measurement. The retained R LAPACK path
measured 0.99 and 1.00 CPU seconds per elapsed second in two checks.

The local archive `benchmarks/results/2.0.0-leading-5453cd4/` contains
the source tarball, inputs, trials, numerical checks, CPU controls,
Git bundle and `verify.py`. Use `shasum -a 256 -c SHA256SUMS` there
before running the verifier. Draws 14 and 15 replay the original input
bytes. The intermediate build `466bdb8` won 9 of 24 on development
draws 21 and 22, archived separately. Draws 23 and 24 were generated
after fixing the solver and schedule.

## 2.0.0 integration candidate, 22 December 2026

**Higher-rank sparse symmetric problems showed the clearest advantage.**
On two fresh draws, eigencore was fastest on all ten matrices requesting
24, 32, 40, 48 or 60 vectors. The geometric mean speedup over the fastest
qualifying alternative was **1.43×**. For a single dense eigenvector,
eigencore led once in the 12 main comparisons and won all three
supplementary cases with 4,096–6,144 rows.

Against upstream 2.0.0 (`8847ab2`), the candidate (`d06d7df`) won 36 of 36
matched comparisons. Against default RSpectra it won 19 of 34 and the
geometric mean was near parity. When each competitor could use its best
qualifying settings, eigencore won 16 of 36. These data support a speed
lead for the higher ranks tested here. They do not establish an overall
speed lead.

| Problem | Upstream 2.0.0 | Default RSpectra | Fastest qualifying alternative |
|---|---:|---:|---:|
| Permuted triangular blocks | 4/4 · 62.97× | 2/4 · 0.88× | 2/4 · 0.86× |
| Other nonsymmetric | 8/8 · 1.40× | 3/6 · 1.02× | 1/8 · 0.58× |
| Dense symmetric, one vector | 12/12 · 2.81× | 2/12 · 0.81× | 1/12 · 0.70× |
| Sparse symmetric, 20–60 vectors | 12/12 · 1.97× | 12/12 · 1.37× | 12/12 · 1.35× |
| **All problems** | **36/36 · 3.02×** | **19/34 · 1.02×** | **16/36 · 0.86×** |

Each cell gives wins over eligible comparisons and the geometric mean
of the other solver's median elapsed time divided by eigencore's.
**Above 1 favors eigencore.** Each matrix has equal weight. The large
improvements on triangular blocks raise the overall ratio to upstream.
The [per-case CSV](eigen-2.0.0.csv) records times in milliseconds, the
competitor, rejected configurations, paired rounds won and sensitivity
to omitting one round.

![Both draws favor eigencore at ranks 24–60. Most general nonsymmetric and single dense eigenvector cases favor a competing solver.](eigen-2.0.0.png)

Two default RSpectra results missed the requested set in **all seven
rounds**. The dense largest-magnitude case on draw 14 returned six
eigenpairs, and the sparse smallest-real-part case on draw 15 returned
nine. Their maximum measured backward errors were below `1.2e-9`.
The set errors were 0.872 and 0.233 respectively. A wider subspace
recovered each set. Both default comparisons are excluded from the
denominator and neither counts as a speed win.

All 36 wins over upstream held after dropping any one matched round.
For the external comparisons, we also reselected the fastest qualifying
configuration after dropping each round. Fifteen of the 16 wins held.
The second rank-20 result was a practical tie at 120.89 versus 120.98 ms.
The winner could also change on the second 3,271-row covariance matrix,
where a competing solver led by less than 1%. CPU medians gave eigencore
15 of 36 wins against the fastest alternatives and 18 of 34 against default
RSpectra. The synthetic draws show how these solvers behaved on the chosen
families. The mix of problems in an application can be quite different.

### How the sparse advantage changes with rank

At 20,000 rows we varied the requested rank and the target, with a
different matrix in each cell and a common expected degree of five.
The candidate beat upstream on all 12 matrices (1.43× geometric mean)
and led the fastest alternative on five (0.89×). The three rank-6
problems all favored RSpectra, as did all four largest-magnitude
requests. At ranks 10 and 12, eigencore won both algebraic targets.
Against default RSpectra it won seven of the 12 comparisons (0.94×).

| Pairs | Largest algebraic | Smallest algebraic | Largest magnitude |
|---:|---:|---:|---:|
| 6 | 0.85× | 0.75× | 0.57× |
| 8 | 1.03× | 0.75× | 0.99× |
| 10 | 1.08× | 1.17× | 0.58× |
| 12 | 1.14× | 1.12× | 0.97× |

These ratios use the fastest qualifying alternative in each cell. The
next three larger matrices had already been examined during development.
The table keeps them separate from the fresh draws and reports median
elapsed seconds over three rounds.

| Rows | Pairs and target | eigencore | Fastest alternative | Ratio |
|---:|---|---:|---:|---:|
| 43,000 | 72 largest | 1.98 | 3.98, default RSpectra | 2.01× |
| 52,001 | 84 smallest | 3.69 | 6.52, default RSpectra | 1.76× |
| 70,001 | 100 largest by magnitude | 4.14 | 5.68, intermediate RSpectra | 1.37× |

### Larger nonsymmetric and dense problems

The three larger single-vector problems, all examined before these
comparisons, favored eigencore. A 3,271-row covariance example had
been close on the two fresh draws. The larger examples suggest a size
effect, but three matrices cannot establish a crossover point.

| Dense matrix | eigencore | Best qualifying time | Ratio |
|---|---:|---:|---:|
| 4,096 rows, covariance, largest value | 180 ms | 242 ms | 1.34× |
| 5,120 rows, indefinite, largest magnitude | 411 ms | 612 ms | 1.49× |
| 6,144 rows, covariance, largest value | 443 ms | 633 ms | 1.43× |

All three competing times came from RSpectra with an intermediate
subspace. Each value is the median of five rounds.

On three large sparse nonsymmetric inputs, default RSpectra missed the
requested eigenvalues in all five rounds. For the largest problem it
returned only two of ten. Eigencore matched the requested set in every
round. To find a competitive accurate RSpectra configuration, we timed
both a larger subspace and a separate request for extra eigenpairs,
including selection of the original target. These are medians in seconds.

| Rows and target | eigencore | Best RSpectra, same count | eigencore, second run | Best RSpectra with extra pairs |
|---|---:|---:|---:|---:|
| 8,192 · 6 largest magnitudes | 0.305 | 0.145 | 0.309 | 0.412 |
| 16,384 · 8 largest real parts | 0.495 | 0.838 | 0.499 | 0.790 |
| 32,768 · 10 largest magnitudes | 6.714 | None passed | 6.688 | 5.462 |

A 120-column subspace and 12 extra pairs gave RSpectra its best
32,768-row result. On that problem eigencore had to repair the target
set in two of five rounds in the first run. Across all settings, the
fastest qualifying solver was RSpectra at 8,192 and 32,768 rows and
eigencore at 16,384.

The 20,000-row nonsymmetric stress case shows the effect of checking the
target. Default RSpectra missed the six largest magnitudes in all five
rounds. Asking for 14 pairs with a 78-column subspace recovered the set in
1.027 seconds. Eigencore took 1.025 seconds, a practical tie. Four solves
passed the first probe. One needed a repair. An independent SciPy ARPACK
calculation agreed with all five eigencore sets to within `7.1e-10`.

### Left and right vectors and application examples

* Eigencore led in three of six two-sided nonsymmetric comparisons
  on draw 9. It won on both triangular problems and on the dense
  largest-real-part problem. The RSpectra adapter includes transposing
  the matrix, solving again, matching and rescaling. Both bases must
  pass the residual checks. The cross-product must agree with the
  identity within `1e-7`.
* On five examples from the Matrix package, eigencore beat upstream
  on all four comparable matrices. Upstream failed certification on
  `wrld_1deg` in all six rounds. The normalized adjacency matrix has
  at least 24 components contributing a leading eigenvalue of one.
  Eigencore recovered all 24 requested copies in 56.6 ms. Block PRIMME
  with a shifted preconditioner took 80.3 ms. Several scalar methods
  found too few copies even when they returned 24 eigenpairs.
* Other packages won the two `KNex` problems, `USCounties` and the
  county random walk with right vectors only. When both bases were
  required for the walk, eigencore took 16.3 ms versus 18.6 ms for
  shifted RSpectra.

### Other builds and the older experiment

The main results use Accelerate. On draw 9 with three rounds and fewer
competitor settings, eigencore led on 7 of 18 matrices with OpenBLAS and
2 of 7 with reference BLAS. The geometric mean ratios were 0.65× and
0.71× respectively. The reference run used a subset. The ranking on one
machine need not hold on another.

The archived 1.1.1 experiment (`24c7914`) was faster on 17 of the 18
draw-5 matrices. In four timed rounds on the same inputs, the integrated
2.0.0 build took 1.60 times as long by geometric mean. Both builds passed
the independent checks. The older solver measured residuals differently.
The 2.0.0 solver also checks for missing roots by default. These timings
include that work and cannot establish how much of the difference it
explains. This comparison uses the experimental branch. We used the
published 1.0.4 package as a baseline for downstream testing.

### Standard suite

The [standard suite](../inst/benchmarks/run-suite.R) uses its own
reference and acceptance rules. In three timed rounds the median times
for ten symmetric eigenvectors were as follows. All eight results passed
the target check.

| Problem | eigencore | Default RSpectra |
|---|---:|---:|
| Sparse, 20,000 rows, largest algebraic | 83.2 ms | 82.9 ms |
| Sparse, 20,000 rows, smallest algebraic | 87.9 ms | 96.4 ms |
| Dense, 1,500 rows | 29.4 ms | 28.9 ms |
| Clustered dense, 2,000 rows | 52.4 ms | 35.5 ms |

On the nonsymmetric problem with 20,000 rows and six requested pairs,
eigencore took 1.018 seconds. Default RSpectra missed the target again.
The separate stress comparison above measures what happens when it
requests extra pairs.

### Where the time goes

A separate run of five solves per matrix recorded the solver's phase
timers on draws 14 and 15. The following percentages are medians of the
fraction of each solve spent in a phase. We excluded triangular blocks,
which use substitution and an exact target check.

* Across 40 general nonsymmetric solves the target check took **38%**
  of elapsed time. Its additional products accounted for 36% of operator
  columns. Reusing information from the first search while retaining
  an independent check is the next priority.
* For 60 dense single-vector solves, matrix products took **30%** and
  checking the target took **27%**. The small and medium matrices are
  where competitors still have the largest advantage.
* Across 60 sparse solves with 20–60 vectors, reorthogonalization took
  **39%**. The target check took **21%**.

These diagnostics do not enter the speed comparisons. The timers have
different resolutions and omit setup costs. Treat them as guides to
further profiling.

### How the comparisons work

The local machine was an Apple M3 Max with 36 GiB of memory, macOS 27.2,
arm64 R 4.5.1, Accelerate, Matrix 1.7-3, RSpectra 0.16-2 and PRIMME 3.2-6.
The eigencore and BLAS thread limits were one. The
[integration record](../docs/plans/2.0.0-integration.md) gives the source
digest, checks, reproduction commands and remaining release decisions.

1. Freeze the inputs before timing. Draws 14 and 15 have the same
   dimensions and families with independent seeds. Match the matrix
   bytes, target, rank, vector requirements and solve seed within each
   round. A final conjugate pair can increase the requested count by one.
2. Time the complete solve, including any factorization, vector recovery
   and eigencore's default strict certificate. Run an untimed warm-up
   per configuration. Alternate the two builds over six rounds in
   isolated workers. Rotate external solver order over seven rounds.
   Applications and two-sided comparisons use five rounds against
   other packages.
3. Include RSpectra with its default subspace at tolerance `1e-8`, plus
   narrow, intermediate and wide variants. General matrices also get two
   configurations at `1e-10`. Include PRIMME on symmetric matrices. Select
   the fastest alternative separately for each matrix, using only
   configurations that passed **every** measured round.
4. Outside the timer, match the reference set with multiplicity. Require
   the correct count and a maximum error of
   `1e-7 * max(abs(reference)) + 500 * machine epsilon * norm(A, "I")`.
   Reapply the original matrix. The independent check divides each
   residual norm by the vector norm times `norm(A, "I") + abs(lambda)`
   and requires a result at most `1e-8`. Symmetric vectors must be
   orthonormal within `1e-7`. Eigencore must also pass its own two-norm
   and target checks. A separate two-norm bound confirmed the
   36 comparisons with the fastest alternatives. Six upstream solves
   needed individual vector checks. Replaying their seeds reproduced
   the recorded maximum residuals to within `3.5e-22`. Every vector
   passed the `1e-8` bound.
5. Use analytic spectra or full LAPACK solves for the smaller problems.
   For large random sparse symmetric matrices, enlarged RSpectra and
   PRIMME windows must agree. This is numerical evidence. Both methods
   could miss a repeated root. For the three largest sparse nonsymmetric
   references, an independent SciPy ARPACK check on the saved matrices
   gave maximum eigenvalue discrepancies below `2.72e-13`.

The independent audit checks all 3,820 measured solves in 16 panels.
This includes configurations that failed accuracy checks. The audit
rejected the original rank 6–12 run because it omitted two RSpectra
settings below rank 12. We repeated all 504 solves for that comparison
on the same saved inputs. Only the complete run enters the table.

The [driver](bench-eigen-2.0.R), [paired workers](compare-eigen-builds.R),
[panels](run-eigen-2.0.sh), [summary tests](test-eigen-2.0.py) and
[audit](audit-eigen-2.0.py) specify the comparisons. The local raw data
are under `benchmarks/results/2.0.0-integrated-d06d7df/`. Dated snapshots
of the standard suite live under `inst/benchmarks/results/`.

## Earlier benchmark methodology

- Metric: time to certified answer.
- Timer: `bench::mark`, with certificate recomputation after each method.
- Eigen reference category: sparse path graph Laplacian, smallest eigenpairs.
- SVD reference category: tall-skinny sparse matrix, largest singular triplets.
- Reported columns include median time, allocated memory, maximum residual,
  maximum backward error, orthogonality loss, converged count, seed, and
  eigencore package version.

## Earlier development notes

- Benchmark plumbing added.
- Real dense Hermitian requests already routed to the LAPACK fallback now use
  selected-range `dsyevr` for partial algebraic largest/smallest targets,
  while full-spectrum, magnitude-target, and complex requests retain their
  existing full solvers. Results record `lapack_dsyevr_selected` versus
  `lapack_dsyev_full` provenance. On the installed 120-by-120, k=6 release
  fixture, selected `dsyevr` reduced the kernel median from about 1.47 ms to
  0.47 ms; the complete certified eigencore call was about 0.66 ms and matched
  certified RSpectra total within measurement noise.
- Native operator provenance now survives `adjoint()` for built-in dense,
  CSC, and diagonal operators. The adjoint wrapper continues to use the native
  parent apply closures, records `fused = "adjoint"`, preserves
  `metadata$native = TRUE`, and carries an explicit transposed source/matrix
  when available. This is a small operator-fusion step: planner and diagnostic
  surfaces can distinguish native adjoints from R callback operators while
  centered/scaled/composed native fusion remains open.
- Built-in scalar, row, and column scaling now fuse to native-backed operators
  when the parent has an explicit dense, CSC, or diagonal backing. Dense inputs
  materialize a scaled dense operator, CSC inputs preserve sparse `dgCMatrix`
  storage instead of densifying, and diagonal scalar scaling remains
  diagonal-backed. Matrix-free operators continue to use the existing R-level
  transform path.
- Built-in explicit operator algebra now fuses more transforms into native-backed
  operators when it can do so without densifying sparse inputs: dense and CSC
  sums/compositions, explicit dense/CSC `crossprod_operator()`, and dense
  centering return native-backed operators with `metadata$fused` provenance.
  Sparse CSC centering now uses a native centered-block apply wrapper that
  combines CSC apply with row/column low-rank corrections without materializing
  the centered dense matrix; it is marked as a fused centered operator but not
  as a plain `dgCMatrix` solver kernel. Matrix-free centering remains on the
  honest callback path.
- The former native source monolith has been split into focused translation
  units. `src/small_dense.cpp` provides standalone LAPACK/scalar shells: full and selected
  symmetric eigensolves, dense symmetry checking, generalized-SPD dense
  eigensolve, dense SVD, tridiagonal eigensolve, bidiagonal SVD, and the small
  tridiagonal solve helper. A second low-risk split moved shared native
  stage/history structs, timing helpers, LP64 index checks, apply-status
  errors, and the compact basis-combination helper into
  `src/eigencore_common.h`. The native Arnoldi cycle wrappers and
  projected-Ritz extraction wrapper now live in `src/arnoldi.cpp`, the dense
  symmetric Rayleigh-Ritz projection wrapper plus compiled scalar and block
  Golub-Kahan Ritz implementations now live in `src/projection.cpp`, and the
  registered native orthogonalization wrappers
  plus their private basis-workspace helper now live in
  `src/orthogonalization.cpp`. The native operator structs and built-in
  dense, CSC, diagonal, R-callback, and factorized shift-invert apply functions
  now live in `src/native_operators.h` and `src/native_operators.cpp`. The
  R-facing native operator block-apply/check wrappers now live alongside those
  kernels in `src/native_operators.cpp`. Dense/R-facing certificate wrappers
  and built-in native-operator certificate wrappers now live in
  `src/certificates.cpp`; `src/certificates.h` exposes the internal cached-
  `A v` helper needed by retained SVD. The native LOBPCG run helper, standard,
  generalized, matrix-free-B, and shifted-tridiagonal LOBPCG wrappers now live
  in `src/lobpcg.cpp`. Scalar native Lanczos, shift-invert Lanczos, and
  scalar Golub-Kahan staging wrappers now live in `src/scalar_krylov.cpp`,
  with `src/scalar_krylov.h` exposing the internal Golub-Kahan run helper used
  by retained SVD callers. The block Golub-Kahan basis builders and their
  dense/CSC registered wrappers now live in `src/block_golub_kahan_basis.cpp`,
  with `src/block_golub_kahan_basis.h` exposing the internal basis builder used
  by retained SVD callers. The block Golub-Kahan fit/retained-cycle wrappers
  and one-sided retained IRLBA/LBD wrappers now live in `src/retained_svd.cpp`.
  The block/thick-restart Lanczos helpers and registered dense/CSC wrappers now
  live in `src/block_lanczos.cpp`.
  The CSC left/right Gram SVD special-case kernels and their fast-result
  wrappers now live in `src/gram_svd.cpp`. The `.Call` registration table and
  `R_init_eigencore()` now live in
  `src/init.cpp`, with exact-arity extern declarations for the existing
  registered symbols. The obsolete `src/dense_block_apply.cpp` compatibility
  stub has been removed.
- Native LOBPCG wrappers now share one internal allocate/run/pack helper after
  each registered entry point validates its storage-specific inputs. This
  removes duplicated work-buffer/result packing code across dense, CSC,
  diagonal, generalized, matrix-free-`B`, and shifted-tridiagonal entry points
  without changing the `.Call` registration surface or claiming new solver
  capability.
- The block reference solvers now share `reference_block_solver_skeleton.R`
  helpers for restart-control validation, basis acceptance, initial basis
  construction, lock counting, restart keep counts, and convergence-history
  rows. Block Hermitian subspace iteration and block Golub-Kahan still own
  their solver-specific expansion and Ritz extraction, but common restart
  bookkeeping now has one implementation. Scalar reference Lanczos and scalar
  Golub-Kahan now also share scalar maxit/subspace validation through the same
  internal skeleton helper, while their recurrence loops and Ritz extraction
  remain solver-local.
- Added `docs/v1-readiness-audit.md` as the release-hardening checklist that
  maps each PRD/plan gate to current evidence, verification commands, and
  blockers. It now records that H, I, J, K, L, and nonsymmetric compatibility
  are green on fresh installed evidence while release-hardening checks remain
  open.
- Added `docs/v1-benchmark-manifest.md` as the benchmark inventory for the V1
  audit. It maps each release surface to the installed-package command, saved
  artifacts, gate meaning, and current red/green status so benchmark evidence
  is not scattered only through release-note prose. The manifest is not a
  signoff artifact by itself; red gates still need fixes, demotions, or PRD
  scope changes before V1.
- Added `docs/v1-completion-audit.md` as the final stop-rule checklist for the
  active V1 readiness goal. It restates the deliverables, maps each prompt
  requirement to concrete artifacts and evidence, and records the current
  decision as scoped V1 ready after final validation and mote closure.
- Added migration-facing release-hardening docs:
  `docs/rspectra-migration.md` for the RSpectra shim contract and
  `docs/known-limitations.md` for the current non-V1 solver and validation
  gaps. Added `docs/method-selection-and-workflows.md` to cover the broader
  partial eigen, SVD, generalized SPD, shift-invert, operator, certificate,
  diagnostics, and method-selection workflow. These docs intentionally keep
  reference, prototype, and oracle-labelled paths out of production performance
  claims.
- Added `docs/v1-doc-scope-audit.md` to map README, vignette, migration,
  method-selection, native-design, benchmark, and release-evidence docs to V1
  documentation requirements. It records the remaining doc blockers explicitly:
  README/vignette refresh after solver-gate decisions, final strict benchmark
  artifacts, and unresolved ASan/valgrind-equivalent release coverage.
- Retained IRLBA/LBD BPRO diagnostics now include exact-final lock provenance.
  The benchmark rows expose `retained_locked_count`,
  `irlba_lbd_soft_locked_count`, `irlba_lbd_hard_locked_count`,
  `irlba_lbd_locked_triplets_certified`,
  `irlba_lbd_future_vectors_orthogonal_to_locks`, lock source, and fallback
  reason. These are hard locks only after the exact two-sided SVD certificate;
  `retained_deflation = FALSE` remains explicit, so this is H diagnostic
  evidence rather than production SVD promotion.
- Added two opt-in retained IRLBA/LBD BPRO diagnostic modes:
  `eigencore_irlba_lbd_retained_bpro_one_sided_guarded` and
  `eigencore_irlba_lbd_retained_bpro_block_guarded`. They are benchmark-visible
  under the H candidate surface but not default methods. Their rows expose
  reorth mode, one-sided reorth use, block size, exact orthogonality loss/pass,
  and guard fallback reason, and both still accept only the final exact SVD
  certificate.
- Fresh installed-package Hermitian gate evidence was collected on 2026-05-17
  using
  `R_LIBS=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-native-hermitian-gate.R --quick --include-dense --strict --save`.
  The quick strict run certified both rows and saved
  `inst/benchmarks/results/20260517-native-hermitian-gate-rows.rds` plus
  `inst/benchmarks/results/20260517-native-hermitian-gate-summary.rds`.
  This is certification smoke only: the printed quick speed/memory gates were
  false (`0.098x` and `0.627x` speed ratios versus the best reference;
  `0.703x` and `0.461x` memory ratios). A non-quick
  `bench-native-hermitian-gate.R --include-dense --strict --save` attempt was
  stopped after roughly 18 minutes with no gate output in that local session;
  later 2026-06-05 structured-tridiagonal evidence supersedes this G1 blocker.
- Partial sanitizer-style evidence was collected on 2026-05-17. A temporary
  UBSan-only install succeeded with
  `PKG_CXXFLAGS='-fsanitize=undefined -fno-sanitize-recover=undefined'`
  and `PKG_LIBS='-fsanitize=undefined'`, followed by a native smoke covering
  dense Hermitian eigen, sparse CSC Hermitian Lanczos, dense SVD, and dense
  shift-invert; the smoke printed `UBSan native smoke passed`. ASan builds
  compiled but failed during package load because the ASan interceptors are
  loaded too late through R's `dlopen` path on this macOS setup, even when
  `DYLD_INSERT_LIBRARIES` was set. `valgrind` is not installed locally. The
  scoped V1 release evidence treats UBSan as the local sanitizer smoke and
  records ASan/valgrind as environment boundaries.
- The native sanitizer smoke is now a reusable installed-package artifact at
  `inst/validation/native-smoke.R`. It covers dense Hermitian eigen, sparse CSC
  Hermitian Lanczos, dense generalized SPD LOBPCG, dense SVD, sparse CSC SVD,
  dense shift-invert, and native tridiagonal shift-invert, and prints
  `eigencore native smoke passed` on success. Use
  `Rscript -e 'source(system.file("validation/native-smoke.R", package = "eigencore"))'`
  after a sanitizer/valgrind-style install; `Rscript inst/validation/native-smoke.R --load-all`
  is the source-checkout smoke.
- Final local validation for the scoped V1 release surface passed on
  2026-06-05. Commands run from the final tree: focused
  `test-bench-smoke.R`; full `testthat::test_dir("tests/testthat")` with four
  expected CRAN skips; normal installed native smoke; UBSan
  `R CMD INSTALL --preclean --library=/tmp/eigencore-ubsan-lib .` with
  `PKG_CXXFLAGS='-fsanitize=undefined -fno-sanitize-recover=undefined'` and
  `PKG_LIBS='-fsanitize=undefined'`, followed by installed native smoke;
  `LC_ALL=C LANG=C R CMD build /Users/bbuchsbaum/code/eigencore`; and
  `LC_ALL=C LANG=C R CMD check --as-cran --no-manual
  eigencore_0.0.0.9000.tar.gz`. The package check completed with
  `Status: 1 NOTE`, the expected CRAN incoming feasibility note for new
  submission/development version.
- Hermitian benchmark reruns are now case-filterable and progress-visible.
  `bench-native-hermitian-gate.R` and `bench-hermitian-sparse.R` accept
  `--cases=<case>` or `--cases=<case:n>` using stable ids such as
  `path_laplacian:10000`, and print the case id before entering each expensive
  benchmark. This does not change gate math; it exists so stalled non-quick
  release reruns can be bisected and diagnosed. A fresh installed quick check
  with `--cases=path_laplacian:200` printed progress and ran only that row.
- The first filtered non-quick installed Hermitian rerun is red:
  `R_LIBS=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-native-hermitian-gate.R --strict --save --cases=path_laplacian:1000`
  certified all 20 requested eigenpairs and passed the memory gate
  (`1.78x` memory ratio versus the best certified reference), but failed the
  release speed gate (`0.0064x` versus RSpectra) and PRIMME parity
  (`0.025x`). The row shows the hotspot clearly:
  `stage_projected_solve_seconds` about `6.77s` and
  `stage_projection_update_seconds` about `6.75s` in a `7.04s` total median.
  Treat G1 as red until the projected-subspace/update cost is fixed or the
  promotion policy is corrected.
- Sparse block Hermitian auto-promotion has been corrected after that red
  evidence: default `auto()` now keeps sparse `dgCMatrix` Hermitian requests on
  scalar Lanczos, while explicit `lanczos(block > 1)`, dense full-subspace
  block selection, benchmark candidates, and the diagnostic
  `options(eigencore.promote_sparse_block_lanczos = TRUE)` path remain
  available for development and gate reruns.
- A post-demotion installed rerun of the same row confirms the new default
  sparse route is scalar (`block_size = 1`) and still red:
  `R_LIBS=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-native-hermitian-gate.R --strict --save --cases=path_laplacian:1000`
  certified all 20 requested eigenpairs, but failed speed (`0.0086x` versus
  RSpectra), memory (`0.636x` versus the best certified reference), and PRIMME
  parity (`0.0336x`). The hotspot remains projected-subspace work:
  `stage_projected_solve_seconds` about `4.93s` and
  `stage_projection_update_seconds` about `4.91s` in a `5.41s` total median.
  This keeps G1 red even after the sparse block-promotion correction.
- The projected-matrix update in native thick-restart Lanczos now updates only
  the appended basis block during expansion, instead of recomputing the whole
  active projection after every accepted column. On an installed
  `path_laplacian:1000` scalar rerun this reduced total median time from about
  `5.41s` to `0.327s`, `stage_projected_solve_seconds` from about `4.93s` to
  `0.105s`, and `stage_projection_update_seconds` from about `4.91s` to
  `0.095s`. The row still certifies all 20 pairs but remains red against the
  release gate: speed `0.138x` versus RSpectra, memory `0.636x`, and PRIMME
  parity `0.513x`. Larger scalar subspaces (`120`, `160`, `240`, `320`) were
  slower in single-run probes. The post-fix block candidate also remains red on
  this row: `0.488s` median, memory gate green, speed `0.093x` versus RSpectra,
  and PRIMME parity `0.356x`.
- G1 is green for the promoted structured-tridiagonal default as of
  2026-06-05. The default `auto()` path now detects symmetric tridiagonal
  sparse/diagonal Hermitian sources and dispatches to the native selected
  tridiagonal LAPACK solver with a tridiagonal residual certificate. The
  installed strict gate
  `LC_ALL=C LANG=C R_LIBS=/private/tmp/eigencore-g1-lib Rscript inst/benchmarks/bench-native-hermitian-gate.R --strict --save --cases=path_laplacian:1000`
  certified all `20/20` requested eigenpairs on `path_laplacian:1000` with
  median `0.007990162s`, memory `579696` bytes, max backward error
  `7.631017e-18`, `6.152318x` speed versus RSpectra, `1.073942x` memory
  versus the best certified reference, and `22.58426x` parity versus PRIMME.
  Saved artifacts:
  `inst/benchmarks/results/20260605-native-hermitian-gate-rows.rds` and
  `inst/benchmarks/results/20260605-native-hermitian-gate-summary.rds`.
  The block Hermitian Lanczos path remains explicit/diagnostic; it was not
  promoted by this gate.
- The 2026-08-24 installed G1 refresh resolves the later path-Laplacian
  allocation blocker without reviving the old cross-engine accounting error.
  Sparse tridiagonal bands are parsed once per solve and shared by routing,
  perturbation, native factorization, and certification; the native kernel
  now returns only the selected `n x k` Ritz vectors rather than its Krylov
  basis. On `path_laplacian:1000`, `k = 20`, reproduced cumulative R
  allocation fell from `3,820,632` to `1,510,696` bytes. The exact installed
  strict row certified `20/20`, ran at `0.006210065s`, was `7.53753x` faster
  than RSpectra, and passed the retained-result gate at `0.8732987x`
  (184,560 versus 161,176 bytes). The full `n = 10000` row also certified
  `20/20`, ran at `0.02310243s`, and passed at `716.0313x` speed and
  `0.9856059x` retained-result memory. `bench::mem_alloc` remains printed at
  `0.4121014x` and `0.4117987x`, respectively, with
  `r_allocation_diagnostic_only = TRUE`: R allocation profiling excludes all
  compared engines' native working heaps, so G1 no longer presents it as
  peak or total cross-engine memory.
- Certificate scale-estimate hardening is now explicitly tested across current
  certificate entry points. `new_certificate(scale_is_estimate = TRUE)`,
  matrix-free eigen certificates, matrix-free SVD certificates, and
  residual-backed generalized eigen certificates all withhold `passed` even
  when residual/backward-error convergence is true. This keeps stochastic
  Hutchinson norm estimates from being counted as release-grade certificates.
- Result diagnostics now have a cross-path contract test. Dense Hermitian,
  native sparse Lanczos, generalized LOBPCG, dense shift-invert, nonsymmetric
  dense oracle, randomized SVD, and RSpectra-compatible shims all expose stable
  method/plan/certificate/restart/stage diagnostics through `diagnostics()`.
  The test found and fixed a `diagnostics()` edge case where results without a
  list-valued `restart` could error while looking for restart preconditioner
  metadata.
- Generalized SPD B-orthogonal Lanczos now has an honest reference refinement
  slice for explicit `method = lanczos()` requests when `B` has a dense,
  diagonal, or CSC SPD solve. The planner label is
  `reference generalized SPD B-orthogonal Lanczos refinement`; it performs
  shift-invert-free B-orthogonal Rayleigh-Ritz extraction and certifies in the
  original generalized coordinates. Focused tests cover diagonal, dense, and
  sparse CSC SPD metrics, B-orthogonality, and agreement with generalized
  LOBPCG certificates. This closes K as a scoped, honest reference-refinement
  gate; native/block production Lanczos remains future scope.
- The generalized LOBPCG benchmark harness now includes a focused
  `eigencore_lanczos_reference` method row and a
  `generalized_lanczos_reference_contract` table. Fresh 2026-06-05 saved
  evidence in `20260605-generalized-lobpcg-rows.rds` certifies the diagonal
  and sparse-CSC reference rows at `8/8`, with `diagonal solve for B` and
  `sparse Cholesky solve for B` provenance; the saved
  `20260605-generalized-lanczos-reference-contracts.rds` rows pass label,
  generalized, reference, orthogonality, and certificate gates. A focused
  installed quick strict probe with both K cases also certifies `2/2` for each
  row and keeps the rows honestly nonnative while the native LOBPCG comparison
  rows certify.
- The shift-invert benchmark now covers the general sparse reference boundary
  explicitly. A fresh installed quick strict saved run covers the native rows
  plus `sparse_general_reference` and
  `sparse_general_diagonal_b_reference`; both reference rows retain
  `Matrix::lu` cache provenance, certify convergence in original coordinates,
  stay nonnative/reference-labelled, and correctly withhold
  `certificate_passed` because their norm scale is estimated. Saved artifacts:
  `inst/benchmarks/results/20260517-shift-invert-rows.rds` and
  `inst/benchmarks/results/20260517-shift-invert-contracts.rds`. This
  documents the L boundary without promoting general sparse native
  factorization.
- The shift-invert benchmark also has an installed quick strict
  `matrix_free_user_solve_reference` row for user-supplied shifted solves. It
  certifies in original coordinates with exact operator-scale metadata, records
  `factorization = user_solve`, `external_cache = TRUE`, and
  `label_kind = user_solve`, and remains nonnative/reference-labelled rather
  than claiming native factorization ownership.
- The SVD surface benchmark now uses the shared case-filter/progress helpers.
  Cases have stable ids such as `tall_sparse:600x90` and
  `tall_sparse:100000x500`, `--cases=` accepts either the stable id or the case
  name, and each selected row prints progress before entering the expensive
  method loop. The executable H candidate gate defaults to the promoted
  `eigencore` SVD path, while retained BPRO and block-GK rows remain diagnostic
  comparators. The benchmark harness now passes the requested tolerance to
  both RSpectra and irlba before recomputing eigencore certificates, and it
  keeps raw solver timing separate from common time through certification.
  Fresh installed 2026-07-15 evidence used
  `R_LIBS=/tmp/eigencore-precran-lib Rscript inst/benchmarks/bench-svd-surface.R --iterations=3 --h-candidate --methods=eigencore,RSpectra,irlba --cases=tall_sparse,wide_sparse --subject=eigencore --strict --save`.
  It saved `20260715-svd-surface-rows.rds`,
  `20260715-svd-surface-gates.rds`,
  `20260715-svd-surface-memory.rds`, and
  `20260715-svd-projected-stop-comparison.rds`. Every method certifies `20/20`
  triplets on `tall_sparse` (`100000 x 500`) and `wide_sparse`
  (`500 x 100000`). Eigencore uses the bounded explicit smaller-Gram special
  case with `native_gram_eigensolver = "lapack_dsyevr"`,
  `materialized_gram = TRUE`, and no fallback, and passes certified-total
  speed/memory versus RSpectra at `2.16x` / `2.05x` tall and
  `7.18x` / `2.15x` wide. Retained BPRO remains benchmark-visible but
  speed/memory-red.
- The 2026-07-15 installed controlled crossover sweep used
  `bench-svd-gram-cutoff.R --crossover --iterations=5` with small side 90,
  rank 5, density 0.003, and nested sparse fixtures at long sides
  600/5,000/25,000/100,000 in both orientations. It saved
  `20260715-svd-crossover-{rows,gates,memory,contracts,policy,summary}.rds`.
  Every method passed the matched certificate. Certified-total ratios versus
  RSpectra first exceed one at 5,000 (`1.19x` tall, `3.88x` wide); raw solver
  ratios first exceed one at 25,000 tall (`1.62x`) and 5,000 wide (`2.71x`).
  At 100,000 the raw/certified ratios are `1.61x` / `2.97x` tall and
  `18.91x` / `21.51x` wide. This controlled evidence replaces any claim that
  differently parameterized endpoint cases locate a crossover.
- The native CSC Gram fast-result path covers both tall/right-Gram and
  wide/left-Gram special cases. It builds the certificate, plan, restart
  diagnostics, and classed SVD result in native code only when the Gram
  certificate already passes. The right-normal Lanczos probe is now opt-in,
  matching the left-normal probe. If an opt-in implicit candidate fails the
  exact original-coordinate certificate, the native portfolio preserves its
  iterations/backward error and retries the budgeted explicit Gram solve before
  the existing Golub-Kahan fallback. The final H gate uses this bounded Gram surface
  at non-quick sizes. Broader retained BPRO/block-GK and matrix-free SVD remain
  diagnostic/future-scope paths rather than promoted V1 release claims.
- The randomized-rsvd benchmark now uses the shared case-filter/progress
  helpers. Cases have stable ids such as `exact_low_rank_dense:120x80`,
  `slow_decay_dense:140x90`, and `exact_low_rank_dense:2000x500`, and
  `--cases=` accepts either the stable id or the case name. A fresh installed
  quick probe:
  `R_LIBS=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-randomized-rsvd.R --quick --iterations=1 --save --cases=exact_low_rank_dense:120x80,slow_decay_dense:140x90`
  keeps I red on quick evidence. On `exact_low_rank_dense:120x80`,
  `eigencore_randomized` and `rsvd` both certified and eigencore was faster
  (`1.85x` in the latest saved quick probe), but still below the randomized
  `2x` release speed gate. On `slow_decay_dense:140x90`, eigencore certified
  all eight requested singular triplets while `rsvd` failed eigencore
  certification. The gate now requires `baseline_certified = TRUE` before
  speed/parity can pass, so this row records `baseline_certified = FALSE`,
  `speed_gate = FALSE`, and `passed = FALSE` instead of treating an
  uncertified reference as a valid parity target.
- A fresh installed non-quick exact-low-rank randomized row remains green:
  `R_LIBS=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-randomized-rsvd.R --iterations=1 --save --cases=exact_low_rank_dense:2000x500`
  certified all 50 requested singular triplets for both eigencore and `rsvd`,
  passed accuracy, and reported `2.97x` time-to-certified-answer speed versus
  certified `rsvd` with the `left_gram_eigen` randomized core solver. Treat
  this as a validated exact-low-rank regime, not a full I promotion: quick
  small rows and slow-decay/native solver-control gates remain open.
- A source-loaded quick experiment replacing the tiny projected-core
  `left_gram_eigen` helper with base `svd()` for the
  `exact_low_rank_dense:120x80` core was rejected. Isolated micro-timing on the
  16-by-80 projected core favored `svd()`, but the full benchmark row worsened
  from about `1.84x` to about `1.63x` versus certified `rsvd` and allocated
  more. Keep `left_gram_eigen`; the remaining I work needs native
  sketch/projection or planning changes, not this small-core swap.
- Fresh installed randomized probes after adding native dense and CSC fused
  `A Omega` sketch generation plus native projection kernels establish a
  scoped V1 release gate. The executable strict command
  `R_LIBS_USER=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-randomized-rsvd.R --iterations=1 --methods=eigencore_randomized,rsvd --strict`
  enforces only rows tagged `release_gate_required = TRUE`; quick small-size
  and uncertified-baseline rows remain printed diagnostics. The 2026-06-05
  strict non-quick run certifies `exact_low_rank_dense:2000x500` for both
  eigencore and `rsvd`, reports `randomized_native_sketch = TRUE`,
  `randomized_sketch_kind = "native_fused_a_omega"`, and
  `randomized_projection_kind = "native_direct_qt_a"`, and passes the scoped
  gate at about `3.1x` time-to-certified-answer speed versus certified
  `rsvd`. In the same run, nearly-low-rank and slow-decay rows certify
  eigencore but keep `release_gate_required = FALSE` because `rsvd` fails
  eigencore certification. Fresh quick diagnostics keep
  `exact_low_rank_dense:120x80` and `low_rank_sparse:140x90` certified for
  eigencore, but both are fixed-overhead-sensitive and remain non-blocking
  diagnostics rather than V1 planner wins.
- G1 block Hermitian candidate baseline captured in
  `inst/benchmarks/baselines/g1_candidate_pre.csv`; regenerate it with
  `inst/benchmarks/bench-g1-candidate-baseline.R --save`. The current baseline
  certifies the sparse Laplacian, dense Hermitian, clustered, and
  ill-conditioned diagonal block-candidate rows. Strict mode now fails if any
  block-candidate row is missing, errors, or returns without a passing
  certificate.
- G1 quick tuning grid captured in
  `inst/benchmarks/baselines/g1_tuning_quick.csv`.
- H SVD surface benchmark now supports `--subject=<method>` and the
  `--h-candidate` preset, so projected Golub-Kahan candidate rows can be gated
  directly against external references without changing the default `eigencore`
  SVD release gate. The preset selects `eigencore_golub_kahan_projected` as the
  subject, keeps the plain Golub-Kahan row for projected-stop comparison, and
  errors if the requested gate subject is absent. The surface now also emits
  `svd-surface-memory` diagnostics that split total, solver, and certificate
  allocation gaps against the best certified reference. A quick projected
  subject check certifies sampled
  wide-sparse and clustered-dense rows, but remains well below the `1.5x` SVD
  speed gate and memory parity; H is still a performance milestone. The native
  Golub-Kahan kernel now reports `native_workspace_bytes` and returns compact
  R-visible bases sized to realized iterations, which reduced projected solver
  allocation in the quick H check to `464576` bytes for wide sparse and
  `147664` bytes for clustered dense while keeping certificates green. The
  default non-diagnostic path now goes further and returns compact native Ritz
  fits instead of Krylov bases; the same quick H rows allocate `187600` bytes
  for wide sparse and `112544` bytes for clustered dense with
  `basis_returned = FALSE`. Dense Golub-Kahan reorthogonalization now uses
  BLAS `dgemv` projections; CSC keeps scalar projection after the quick sparse
  row showed BLAS overhead without iteration savings. Native Golub-Kahan rows
  now populate `stage_apply_seconds`, `stage_recurrence_seconds`,
  `stage_reorthogonalization_seconds`, and `stage_projected_solve_seconds`;
  current H samples show reorthogonalization, not operator application or
  certification, is the primary sparse SVD hotspot. The scalar Golub-Kahan
  path now uses an adaptive DGKS-style second reorthogonalization pass and
  reports `reorthogonalization_passes`; sampled projected rows remain
  certified, with wide sparse around `0.0028s` and clustered dense around
  `0.0012s`. The SVD surface rows now also report normalized H hotspot
  diagnostics, including accounted native stage time, reorthogonalization time
  fraction, seconds per pass, passes per iteration, native seconds per matvec,
  projected-check cost, and projected-stop savings fractions.
- Native Golub-Kahan now completes exact zero singular triplets after
  rank-deficient breakdown before certification. In the quick H candidate
  surface, `rank_deficient_sparse` now reports the projected subject as
  certified with `nconv = requested = 6`; the H gate still fails on speed, not
  missing requested triplets.
- An unexported reference block Golub-Kahan thick-restart SVD oracle now
  exercises the production H contract before native C++ promotion: forced
  restart, clustered singular subspaces, locking diagnostics, and exact zero
  singular triplet completion. This does not change the release gate subject or
  H status. A new internal native block-GK Ritz kernel computes selected
  singular Ritz slices from a right basis and cached `A V`, with tests covering
  active-column windows, target selection, and original-coordinate
  certification. Dense and CSC internal native basis-cycle staging paths now
  feed that kernel from native block right bases and cached `A V`; these are
  full-subspace scaffolding tests, not release gate subjects. The SVD surface
  benchmark can now expose that native block basis-cycle as
  `eigencore_block_golub_kahan_cycle` under `--h-candidate`, while excluding it
  from external release-reference gates. A quick installed-package probe
  certified `rank_deficient_sparse` and `clustered_dense`, with the block-cycle
  row faster than scalar/projected Golub-Kahan on both cases, but still behind
  the best certified external reference on time and memory. On `wide_sparse`
  the same row was faster than scalar/projected Golub-Kahan but failed the
  requested certificate, so H promotion still requires a real thick-restart and
  convergence policy rather than this full-subspace staging cycle. The staging
  row now has a conservative adaptive subspace retry policy that records
  attempted subspaces and total native work. On the quick `wide_sparse` row it
  turned the previous uncertified block-cycle result into a certified result
  after three attempts, but the cost rose to about `0.0084s` and `1.15MB`,
  much worse than the scalar/projected candidates and certified references.
  This is useful convergence evidence, not a promotion candidate: H still needs
  restart/reuse of retained subspaces instead of rebuilding larger bases from
  scratch. The native block basis scratch buffer was also widened to the
  operator dimension used by fallback orthogonalization work vectors. The
  adaptive cycle now seeds later attempts with previous Ritz vectors plus a
  fresh random block. On the same `wide_sparse` fixture this cuts total native
  matvecs from `167` to `73`, but the installed quick row still reports about
  `0.0090s` and `1.31MB`; the remaining loss is attempt materialization and
  lack of a retained native restart workspace, not only operator-call count.
  A lean internal comparator,
  `eigencore_block_golub_kahan_cycle_lean`, now restarts from Ritz vectors
  without the extra random block. On the same fixture it still certifies and
  remains faster than cold adaptive restarts, but it needs more matvecs than
  the default Ritz-plus-random start; keep the default speed path until a real
  retained native restart workspace lands.
- H SVD surface rows now expose adaptive restart-efficiency diagnostics:
  attempted subspaces, maximum attempted subspace, maximum restart start width,
  warm-started attempt count, certified attempt, final-attempt matvecs,
  final-attempt orthogonalization passes, and total orthogonalization passes.
  These fields are the benchmark contract for retained-restart work: a future
  native thick-restart candidate should reduce attempt materialization and
  total work without hiding failed intermediate certificates.
- Native block-GK basis generation now has an internal cached-start path for
  retained Ritz vectors. The `eigencore_block_golub_kahan_cycle_cached`
  benchmark row restarts from Ritz vectors and their exact cached `A V`,
  avoiding the initial operator apply on warm attempts. This is still a staging
  comparator, not H promotion, but it is the first direct retained-state step
  instead of another from-scratch attempt variant.
- The H staging surface also includes
  `eigencore_block_golub_kahan_cycle_cached_random`, which caches the retained
  Ritz-vector `A V` prefix while keeping the random exploration tail used by
  the current default restart. On the source-loaded wide sparse probe
  (`90 x 600`, rank `5`, seed `701`), both the default and cached-random rows
  certify in three attempts with `73` native apply calls; cached-random is
  therefore diagnostic only, not a promotion. Restart-block construction now
  avoids one `cbind()` copy in the default Ritz-plus-random path, reducing the
  same probe's allocation slightly (`~1.31MB` to `~1.30MB`).
- Native block-GK staging now has a compact fit path: the adaptive cycle keeps
  full right bases and cached `A V` inside C for Ritz extraction and returns
  only selected singular triplets plus diagnostics to R. On the same
  source-loaded wide sparse probe, the default block-GK candidate still
  certifies in three attempts with `73` native apply calls, but R-visible
  allocation drops from about `1.30MB` to `0.37MB`; the lean comparator drops
  to about `0.28MB`. This closes a materialization gap, not the remaining
  speed/thick-restart gap.
- Compact block-GK rows now report native iteration and Ritz extraction stage
  timings. On the same source-loaded wide sparse probe, the default row reports
  about `0.0066s` in native basis iteration and about `0.0026s` in Ritz
  extraction, confirming that the next H speed work should primarily attack the
  retained native restart/workspace path rather than R result materialization.
- Compact block-GK fit work arrays now use uninitialized native allocation and
  rely on the basis runner's single explicit zeroing pass. The same wide sparse
  probe remains certified with `73` native apply calls on the default row, and
  sampled median time dropped to about `0.0106s`; this is a cleanup win, not an
  H gate closure.
- The H restart surface now includes
  `eigencore_block_golub_kahan_cycle_residual`, which uses right residual
  vectors as the warm-restart exploration tail. On the source-loaded wide
  sparse probe it certifies, but needs `87` native apply calls versus `73` for
  the default Ritz-plus-random row, so it is evidence against residual-tail
  restarts as the next promotion path. Existing block-GK candidates continue to
  use the native built-in certificate path; cached `A v` is only used when the
  residual-tail diagnostic explicitly needs residual vectors.
- Native SVD certificates now have a cached-`A v` path for dense, CSC, and
  diagonal built-in operators. Compact block-GK rows use the selected Ritz
  `A v` block already formed during extraction, avoiding a redundant left-side
  operator apply during solver-internal certification while preserving native
  certificate formulas. On the same wide sparse probe, the default block-GK
  row remains certified with `73` apply calls and R-visible allocation drops
  modestly (`~0.37MB` to `~0.36MB`); this is an incremental certification
  cleanup, not the retained-restart speed breakthrough.
- The H benchmark surface now includes
  `eigencore_block_golub_kahan_retained`, the first native retained restart
  candidate. It constructs Ritz-plus-random restart blocks inside C, returns
  compact selected triplets, and keeps certification on the existing native
  cached-`A v` path. It now also performs native per-attempt cached-`A v`
  certification and can stop on the first certified retained subspace. On the
  source-loaded wide sparse probe it certifies on attempt 3 with the same `73`
  apply calls as the R adaptive block-GK cycle, while R-visible allocation is
  lower (`~0.23MB` versus `~0.36MB` in the sampled row); this is a staging
  candidate, not H closure, because cached `A V_keep` still needs benchmark
  proof under its certificate gate, and locking plus production thick-restart
  policy are still open.
- Cached-`A V_keep` retention inside the retained block-GK cycle is now
  attempted behind a certificate gate. The native path applies the same
  Cholesky-QR normalization to retained `V_keep` and its cached operator images;
  if the cached attempt does not certify, the wrapper reruns the same
  deterministic retained restart without cached `A V_keep` and records
  `fallback_method = "retained_uncached_after_cached_av_failure"`. On one wide
  sparse probe the cached path certifies; on the benchmark seed it falls back
  and still returns a certified row, so this is a controlled optimization rather
  than H closure. The primary `eigencore_block_golub_kahan_retained` H row now
  keeps this cache disabled so it remains the stable uncached retained baseline;
  `eigencore_block_golub_kahan_retained_cached` tracks the guarded cached
  experiment separately.
- SVD benchmark rows now expose retained-restart diagnostics directly:
  `retained_restart`, `retained_restart_native`, `retained_av_cache`,
  `native_attempt_certification`, and `native_early_stop`.
- Explicit benchmark method requests are now contractual. If `--methods=...`
  names an SVD or eigen method that is not available in the loaded eigencore
  namespace, the helper errors instead of silently intersecting the request
  with available methods. This keeps H probes from dropping
  `eigencore_irlba_lbd_retained_native` when a stale installed package is
  accidentally used.
- The retained IRLBA/LBD H benchmark candidate now has a native
  residual-augmented projection path. After a failed small-work scout, the
  native core forms the right-side Ritz residual `A' U_ret - V_ret H'`,
  augments the retained Ritz right subspace with that residual direction and a
  bounded Krylov tail, solves the projected SVD, and still accepts only the
  exact original-coordinate SVD certificate. Source-loaded `wide_sparse:90x600`
  evidence certifies directly with `24` scout matvecs, `92` retained-native
  matvecs after cached `A Q` reuse (`44` fewer than full post-hoc basis
  application), one residual direction, `40` tail steps, `46` cached augmented
  basis columns, and `8` prefix small SVDs. A BPRO-policy variant uses a
  monitored one-pass default for native
  basis appends, records online estimate and exact-basis escalation diagnostics,
  triggers a second pass only when the threshold requires it (`4` of `49`
  monitored appends on the source-loaded row), cuts retained-basis
  reorthogonalization passes to `53` from `98`, and keeps exact SVD
  certification green. The accepted native certificate diagnostics are now
  returned directly instead of recomputed during result packaging, with focused
  coverage against direct original-operator certification. Focused adversarial
  coverage now includes clustered and slow-decay retained-BPRO fixtures. The row
  is faster than retained block-GK on that fixture, but still slower and
  higher-allocation than certified `RSpectra`, so H remains unpromoted.
- Added `eigencore_irlba_lbd_normal_scout` as an H diagnostic benchmark
  method. It runs bounded matrix-free normal scouts at 8/12/16/20 steps,
  uses the selected scout only as a warm start for certified one-sided
  Golub-Kahan/LBD polish, and records scout steps, side, matvecs, operator
  matvecs, polish cost, and the fact that scout certificates are not trusted.
  The H-shaped wide sparse probe certifies only after the final SVD
  certificate and is slower/higher-allocation than direct one-sided GK and
  RSpectra, so this is rejection evidence rather than an H promotion.
- Shift-invert factorization-cache keys now include the problem structure and
  standard/generalized `B` boundary in addition to the operator fingerprint and
  sigma. This closes the cache invalidation contract for structure changes
  across the native dense/tridiagonal paths and the honest reference
  sparse-LU/user-solve boundaries.
- Hermitian shift-invert now has native factorized Lanczos hot loops for
  dense standard, dense generalized-SPD, diagonal standard, sparse
  symmetric-tridiagonal standard, and sparse/diagonal tridiagonal generalized
  problems. Standard dense
  `shift_invert(sigma)` plans factor `A - sigma I` with LAPACK `dgetrf`; dense
  generalized plans factor dense `B` with LAPACK `dpotrf`, factor
  `A - sigma B` with `dgetrf`, and apply
  `R solve(A - sigma B, R' y)` inside the native scalar Lanczos recurrence.
  Diagonal and sparse tridiagonal standard plans factor `A - sigma I` with a
  native Thomas recurrence and apply shifted solves inside native scalar
  Lanczos. Tridiagonal generalized plans with diagonal `B` factor
  `A - sigma B` with the same native Thomas recurrence and apply
  `sqrt(B) solve(A - sigma B, sqrt(B) y)`. These paths
  recover `lambda = sigma + 1 / mu` and certify residuals on the original
  problem. General sparse, general sparse diagonal-metric generalized, and
  user-solve shift-invert paths remain honestly reference-labelled; the scoped
  V1 gate treats broader native non-densifying LU ownership as future scope,
  and the user-solve benchmark boundary records its external cache provenance
  explicitly.
- Shift-invert now has a release-hardening benchmark surface at
  `inst/benchmarks/bench-shift-invert.R`. It reports method labels,
  native/reference factorization-cache provenance, original-coordinate
  certificate status, and contract rows for dense standard, dense generalized
  SPD, diagonal standard, sparse tridiagonal standard, and sparse/diagonal
  tridiagonal-generalized cases, plus reference contract rows for general
  sparse LU and matrix-free user-solve boundaries. A fresh installed 2026-06-05
  non-quick `--iterations=1 --strict --save` pass certified all native rows
  (`6/6`) and passed all eight contract rows: dense standard used
  `dense_lu_native`, dense generalized used `dense_lu_generalized_native`,
  diagonal and sparse tridiagonal standard used `tridiagonal_thomas_native`,
  sparse/diagonal tridiagonal generalized used
  `tridiagonal_thomas_generalized_native`, general sparse rows retained
  `Matrix::lu` sparse-LU provenance with estimated-scale certificate honesty,
  and the matrix-free row retained `user_solve` external-cache provenance.
  This closes the scoped V1 L gate while leaving general sparse native LU as
  future scope.
- Dense nonsymmetric eigen oracle results received right-residual
  certificates even when LAPACK returned complex eigenpairs. This was the
  compatibility bridge before dense explicit nonsymmetric paths moved onto the
  native Arnoldi-cycle plus native-Ritz label.
- Nonsymmetric eigen now has a release-hardening benchmark surface at
  `inst/benchmarks/bench-nonsymmetric.R`. It checks real non-normal direct
  `eig_partial()`, complex-pair direct `eig_partial()`, and
  RSpectra-compatible `eigs(..., which = "LI")` rows, and the contract records
  right-residual certification, non-orthogonality semantics, planner label
  honesty, restart diagnostics, and native Arnoldi/Ritz provenance.
- Nonsymmetric matrix-free and sparse real-spectrum auto paths initially gained
  an honest `reference Arnoldi (prototype/oracle fallback)` route. This avoided
  pretending a dense oracle could service matrix-free operators or silently
  densifying sparse general matrices when a Krylov path was available. The
  path carried nonnative restart diagnostics and right-residual certification;
  it was compatibility evidence until the native dense/CSC Arnoldi-cycle and
  native-Ritz route landed.
- Dense and sparse CSC nonsymmetric real- and imaginary-target auto paths now
  run a native Arnoldi cycle and native projected Ritz extraction instead of
  the R-level reference cycle. The compatibility label is
  `native Arnoldi cycle + native Ritz extraction (compatibility)`: basis
  expansion, two-pass orthogonalization, the projected Hessenberg `dgeev`
  solve, and Ritz-vector formation run in native code, while exact
  right-residual certification remains in the existing R certificate layer.
  The native compatibility default uses a bounded larger subspace
  (`min(n, max(k + 8, 9k))`) after the installed non-quick
  `sparse_native_arnoldi_lr:80` row exposed that the old `2k + 4` default did
  not certify. The planner now wires a restart budget into native sparse
  Arnoldi auto paths, and restart loops retain the best attempt by certificate
  pass state, convergence count, and backward error instead of blindly
  returning the last attempt. Dense explicit nonsymmetric `eigs(..., which =
  "LI")` now shares this native compatibility route. Matrix-free nonsymmetric
  operators remain reference-labelled, and fully restarted matrix-free native
  Arnoldi is future scope. Fresh installed non-quick strict evidence from
  `R_LIBS_USER=/tmp/eigencore-bench-lib Rscript inst/benchmarks/bench-nonsymmetric.R --iterations=1 --save --strict`
  certifies `dense_native_arnoldi_lm`, `dense_native_arnoldi_li`,
  `dense_eigs_native_arnoldi_li`, `sparse_native_arnoldi_lr`, and
  `sparse_native_arnoldi_li`; all rows report `native_arnoldi_label = TRUE`,
  `arnoldi_native = TRUE`, and `ritz_extraction_native = TRUE`. Dense explicit
  native Arnoldi uses the full dense subspace by default (`80` matvecs for
  `dense_native_arnoldi_lm`, `40` for the dense `LI` rows), while sparse CSC
  rows keep the bounded restart policy (`72` matvecs for
  `sparse_native_arnoldi_lr`, with `sparse_native_arnoldi_li` using bounded
  restarts). Saved
  installed artifacts:
  `inst/benchmarks/results/20260605-nonsymmetric-rows.rds` and
  `inst/benchmarks/results/20260605-nonsymmetric-contracts.rds`.
- A follow-up quick installed strict smoke after restart-control wiring also
  passed on 2026-05-17 with the same restart diagnostics for the sparse native
  Arnoldi row.
- Sparse CSC `eigs(..., which = "LI")` now uses the same native Arnoldi-cycle
  plus native-Ritz compatibility path. Complex Ritz-vector certification uses
  the explicit source matrix for right-residual checks so the solver does not
  fall back to the real-only native CSC apply wrapper. A fresh installed
  non-quick strict saved run added and certified the `sparse_native_arnoldi_li`
  row with `nconv = 2/2`, `matvecs = 56`, `restart_count = 3`,
  `certified_attempt = 4`, and `ritz_extraction_native = TRUE`.
- The nonsymmetric benchmark row now also exposes
  `stage_arnoldi_cycle_seconds`, `stage_ritz_extraction_seconds`, and
  `ritz_extraction_native`. These make the current compatibility boundary
  auditable: sparse CSC real- and imaginary-target rows now report
  `ritz_extraction_native = TRUE`, so the scoped V1 compatibility gate is about
  native explicit dense/CSC Arnoldi plus certificate honesty, while fully
  restarted matrix-free native Arnoldi remains future scope.
- The randomized SVD milestone now has an explicit `rsvd` parity benchmark
  surface at `inst/benchmarks/bench-randomized-rsvd.R`. It compares
  `eigencore_randomized` against `rsvd` using oracle singular-value error,
  left/right subspace error, true SVD certificate fields, and
  time-to-certified-answer gates.
- Randomized SVD benchmark dispatch now uses `oversample = 10`, matching the
  PRD default and `rsvd`'s default `p = 10`, instead of scaling oversampling
  with the requested rank. The dense explicit randomized path also projects
  with direct `Q' A` rather than `A' Q` plus transpose. On the installed
  package large exact-low-rank dense parity row (`2000 x 500`, rank `50`,
  three iterations), eigencore certifies with identical singular-value and
  subspace accuracy and reports about `1.13x` speed versus certified `rsvd`.
  Randomized SVD now also reuses the cached projected matrix for the
  `A' u - sigma v` side of its certificate, so only the `A v - sigma u` side
  needs a full operator apply after the small SVD. The same installed-package
  parity row now reports about `1.18x` speed versus certified `rsvd`; the
  randomized `2x` release speed gate remains open.
- Randomized SVD now has a conservative certified early-stop for
  QR-normalized range finding: after the initial `q = 0` sketch it computes the
  same residual/backward-error certificate and returns immediately only if that
  certificate passes. On the installed-package large exact-low-rank dense
  parity row (`2000 x 500`, rank `50`, three iterations), this reaches about
  `3.08x` speed versus certified `rsvd`, with the accuracy gate still green.
  The quick slow-decay dense row remains a performance gap, so the broader
  randomized release gate is not closed.
- Historical pre-demotion G1 note: native block Hermitian Lanczos was promoted
  for previously benchmark-proven regimes. Fresh 2026-05-17 installed evidence
  invalidated sparse auto-promotion, so the default `eigencore` sparse path no
  longer claims these rows as current release evidence. Representative older
  installed-package gate rows:
  path Laplacian `n = 1000, k = 20` certified with block size `2`, about
  `1.42x` to `1.49x` faster than certified RSpectra, memory ratio about
  `1.79x`, and PRIMME parity above `5x`;
  path Laplacian `n = 10000, k = 20` certifies with block size `4` and
  `max_subspace = 320`, about `2.77x` to `2.99x` faster than certified
  RSpectra, memory ratio about `1.65x`, and PRIMME parity above `3.8x`;
  dense Hermitian `n = 200, k = 20` certifies through the small-dense
  full-subspace native path, about `1.42x` faster than certified RSpectra,
  memory ratio about `1.08x`, and PRIMME parity above `9x`.
  The native block path includes structured projected recurrence, capped Ritz
  padding, sparse CSC Ritz-vector residual application, in-solver certificate
  reuse in the benchmark harness, selected-Ritz workspace shrink, selected
  dense LAPACK extraction for small-dense full-subspace fallback, tiny-block
  native projection updates, one-pass reorthogonalization for `n >= 64`,
  upper-triangle projected-matrix copies, read-only restart Ritz residual
  norming that preserves `A * V` blocks for retained Ritz vectors, guarded
  native final subspace polishing with residual reuse, residual-refresh and
  Rayleigh-Ritz fallback paths, best-so-far restart snapshot recovery, and
  native malloc-based workspaces where zero-fill is unnecessary.
- Native standard LOBPCG with the shifted tridiagonal preconditioner passes
  `bench-lobpcg-preconditioned.R --strict` on path Laplacians
  `n = 200, 1000, 2000`, `k = 5`, with failed references recorded as
  uncertified rows. The selected `eigencore_lobpcg_tridiagonal` row certified
  all requested pairs, used the native shifted-tridiagonal preconditioner, and
  beat scalar eigencore by about `24x`, `154x`, and `76x` on the three sampled
  path-Laplacian rows while beating the best certified external reference by
  about `2.5x`, `9.1x`, and `7.9x`.
- Native generalized SPD LOBPCG now has built-in dense, diagonal, and CSC A/B
  prototype slices for explicit `lobpcg()` plans. Native shifted-diagonal and
  shifted-tridiagonal typed preconditioners are accepted by the generalized
  native path; broader generalized preconditioning and promotion gates remain
  open.
- The generalized LOBPCG adversarial B bank now checks largest and smallest
  native paths for ill-conditioned diagonal B, sparse CSC B, and explicitly SPD
  matrix-free B, with `allow_dense_fallback = "never"` and B-orthonormality
  checked against dense oracle values.
- Generalized SPD benchmark rows now expose the promotion-critical restart
  diagnostics: `native`, `native_kernels`, `generalized`,
  `orthogonalization_native`, `orthogonalization_methods`, `q_rank_final`,
  `constrained`, and `constraints_rank`. The quick sparse generalized smoke
  check now verifies that eigencore rows certify through the native
  B-orthogonal path rather than silently using dense/reference fallbacks.
  The generalized LOBPCG gate emits native-contract rows for
  bare, shifted-diagonal preconditioned, shifted-tridiagonal preconditioned,
  and constrained generalized paths in quick smoke, while the non-quick sparse
  release rows focus on shifted-tridiagonal largest/smallest targets. It also
  requires native/preconditioner/constraint diagnostics to pass and emits
  adversarial B contract rows for ill-conditioned diagonal, sparse CSC, and
  explicitly SPD matrix-free B cases across largest and smallest targets,
  including exact expected native B-orthogonalization methods.
- A source-loaded non-quick strict generalized LOBPCG run showed that dense
  generalized `auto()` should not promote to native iterative LOBPCG yet. Dense
  generalized `auto()` now routes to the native dense generalized SPD LAPACK
  fallback, while explicit `method = lobpcg()` still exercises the native
  generalized LOBPCG slice for diagnostics and requested iterative runs.
- The generalized LOBPCG benchmark now supports stable `--cases=` filtering,
  `--methods=`, `--subject`, and per-case progress messages. It also separates
  dense `eigencore_auto` fallback boundary rows from native LOBPCG contract
  rows. The non-quick sparse release rows now target the promoted typed
  shifted-tridiagonal path directly at `n = 1000`, `k = 10`; bare and
  shifted-diagonal rows remain diagnostics rather than blockers for this
  scoped release surface. Fresh installed 2026-06-05 strict saved evidence
  certifies both `sparse_generalized_path_smallest:1000` and
  `sparse_generalized_path_largest:1000` at `10/10`, with native generalized
  kernels, native B-orthogonalization, shifted-tridiagonal preconditioner
  provenance, and no sparse densification. The saved full gate passes all
  native, generalized-Lanczos-reference, and adversarial-B contract rows; the
  sparse release rows pass speed/memory versus dense base at about `1.56x` /
  `8.8x` for smallest and `1.67x` / `25.0x` for largest.

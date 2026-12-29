# Changelog

## eigencore 2.0.0

eigencore 2.0.0 checks both the accuracy of the returned pairs and
whether the solver found the requested part of the spectrum. The
certificate distinguishes an exact count from a numerical probe. This
release also adds eigenvalue counting, interval targets and complex
Hermitian solvers.

### Breaking changes

- **Registered native calls.** The DLL now requires a registered symbol
  object for every native call. Code that calls internal routines by
  name with `.Call("eigencore_...", PACKAGE = "eigencore")` will fail.
  Use the exported R functions. Their signatures are unchanged by this
  update.
- **Strict `certificate$passed`.** `passed` is now `TRUE` only when the
  residuals are certified *and* the target check passed
  (`certificate$target_completeness` is `"exact"`, `"inertia_verified"`,
  `"probed"` or `"repaired"`). Previously a result with certified
  residuals passed even if it had missed a wanted eigenvalue. The two
  halves are reported separately as `residual_passed` and
  `target_passed`. `options(eigencore.require_completeness = FALSE)`
  restores the old meaning. A successful probe supplies numerical
  evidence and can still miss an eigenvalue on a crowded boundary.
- **Two-norm backward errors.** Backward errors use the standard
  normwise 2-norm definition instead of Frobenius scaling, so they are
  larger than in 1.x and some borderline results now fail (see
  “Behaviour change: two-norm backward errors” below).
- **Identity hash v3.** Operator identities hash the exact matrix
  content, so plans, restart states and PSD factors saved by 1.x fail
  with the typed `identity_format_changed` error and must be re-planned.
- Explicit
  [`lanczos()`](https://bbuchsbaum.github.io/eigencore/reference/lanczos.md)
  on matrix-free operators, `eigs_sym(which = "BE")` with a start
  vector, and
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  on factorisable sparse matrices take different (native) routes, so
  iteration counts and rounding differ from 1.x.

### Highlights

- Eigenvalue counting
  ([`eigen_count()`](https://bbuchsbaum.github.io/eigencore/reference/eigen_count.md)),
  CHOLMOD LDL’ shift-invert and `interval(a, b)` targets with spectrum
  slicing.
- Complex Hermitian problems on every iterative route (dense, sparse via
  [`complex_operator()`](https://bbuchsbaum.github.io/eigencore/reference/complex_operator.md),
  matrix-free, pencils), with verified completeness.
- Faster leading dense eigenvectors, higher-rank sparse eigenproblems
  and nonsymmetric solves. Explicit subspace limits remain in force.
- The OpenMP team size adapts to the workload. The benchmark suite
  (`inst/benchmarks/run-suite.R`) records timings and checks the
  answers.

### Leading eigenvectors and higher ranks

- For one extremal eigenvector of an exactly symmetric dense matrix, the
  automatic solver can try a scalar Lanczos search with up to 192
  columns. When the cost permits, one Cholesky factor both improves the
  vector and bounds the second eigenvalue. Magnitude targets check both
  ends of the spectrum. A well-separated root may need only a bound from
  the spread of the spectrum. Closely spaced roots get a tighter
  residual test when the solver must rely on a probe.
- If the active BLAS supplies single-precision products, the scalar
  search can use up to 24 MiB of packed panels. The solver recomputes
  the Rayleigh quotient and residual on the original matrix in double
  precision. See `restart$edge_trial` for the work and outcome of the
  trial. A rejected trial retains the ordinary Lanczos fallback.
  Explicit solver and work limits retain their original behavior.
- For at least six requested eigenpairs on eligible symmetric sparse
  matrices, automatic Lanczos adapts the basis as vectors converge. It
  respects the `eigencore.lanczos_sparse_row_nnz` threshold (64 by
  default). Explicit
  [`lanczos()`](https://bbuchsbaum.github.io/eigencore/reference/lanczos.md)
  keeps a fixed limit. Additional basis storage is capped at 32 MiB. The
  solver reuses matrix products between checks, then reapplies the
  original matrix to the final vectors. Independent directions help
  recover missing copies of repeated roots.
- On one thread, longer Arnoldi and adaptive Lanczos searches can group
  short sparse rows of equal length. The extra workspace is limited to
  16 MiB per native solve. Lanczos reports the allocation in
  `operator_bytes_allocated` and Arnoldi in
  `restart$native_workspace_bytes`.
- Short scalar Lanczos and Golub-Kahan recurrences now subtract
  projections in a fixed order, including in the reference Lanczos
  solver. On Apple silicon, the alignment of the workspace could
  previously change the last few digits between runs with the same seed.
- Krylov–Schur keeps its final residual estimates when the restart
  budget ends on a scheduled basis expansion. Previously the unused
  expansion could overwrite the estimates with uninitialized workspace.
  Dense Arnoldi solves report the storage used by a packed copy of the
  matrix in `restart$native_workspace_bytes`.
- With OpenBLAS on Apple silicon, dense Arnoldi searches pack adjacent
  rows together. The scalar Lanczos search reads each off-diagonal block
  once to form both halves of a symmetric product. The storage limits
  and the double-precision checks on the original matrix stay the same.

### Sparse eigenproblems

- For eigenvalues nearest zero on sparse matrices of order at most 128,
  an automatic Lanczos search can use the full basis. This also works
  when zero is a repeated eigenvalue. If a small sparse generalized
  problem fails certification, the automatic solver can try a zero
  shift. It keeps the first result when the factorization fails or the
  new eigenpairs fail verification. Explicit work limits disable the
  retry.
- Disconnected graphs can supply several independent eigenvectors at the
  same spectral edge. The automatic solver checks a scaled row bound,
  then verifies the selected vectors and the requested spectrum.
- For a connected reversible walk, eigencore checks detailed balance and
  uses a symmetric matrix to find the eigenvalues with largest real
  part. It checks the right and requested left vectors on the original
  matrix. The stationary pair needs no factorization. Larger requests
  use this route only when the factor fits a conservative storage bound.
- If an automatic tridiagonal shift-invert solve cannot certify the
  requested largest or smallest eigenpairs, eigencore selects them by
  index from the two diagonals. The original plan and the work of the
  first attempt remain available. Explicit shifts and iteration or
  subspace limits keep their original behaviour.
- With a compatible Matrix installation, sparse eigenvalue counts and
  shift-invert solves release the temporary factor when a pivot is zero.
  Later shifts can still reuse the last successful factor. If symbolic
  analysis is unavailable, cost estimates use the factor’s column counts
  when possible and a full triangular bound otherwise.
- Automatic solves can now recognise a common row and column permutation
  with one-by-one and two-by-two diagonal blocks. The block spectrum
  supplies an exact target check. Substitution computes just the
  requested eigenvectors and checks them on the original sparse matrix.
  An immediate solve finds the blocks once. A saved plan recomputes the
  vectors on each solve. For right vectors alone, a column-sum bound can
  exclude the rest of the matrix even when it contains larger cycles. If
  the bound fails, the solver checks the full block ordering.
  Inconclusive orderings and unsafe substitutions retain the native
  Arnoldi route.
- Automatic right-vector solves on some sparse nonsymmetric matrices can
  try a polynomial basis. They extract and check the eigenpairs on the
  original matrix, then search the unfiltered complement independently.
  If either check fails, ordinary Arnoldi starts from the same vector.
  `restart$polynomial_trial` records both accepted and rejected trials.
- When separately computed sparse interval slices lose orthogonality,
  eigencore can now re-diagonalise the selected span. It accepts a
  repair only at full rank, rechecks the pairs and verifies the
  independent count. Each slice uses the final certificate’s two-norm
  error test to decide when to stop, including for generalized problems.

### Nonsymmetric eigenproblems

- Krylov–Schur reuses the structure of the small projected matrix on
  restart, with a LAPACK fallback. Conjugate pairs can share one refined
  vector calculation. For a crowded cutoff, independent probes now have
  to agree on the whole requested window of complement roots. When they
  cannot resolve the boundary, a small dense complement can be searched
  in full. A probe can still miss a more extreme eigenvalue.
- A dense right-vector solve may search for the complement in single
  precision. The solver rebuilds the projected problem and checks every
  wanted residual on the original matrix in double precision. It retries
  the search in double precision on disagreement or a close cutoff.
  `certificate$completeness$mixed_screen` records this work when used.

### Numerical accuracy at extreme scales

- The real Lanczos and Arnoldi kernels now keep their recurrences and
  projected Schur forms in range when the input changes units.
  Eigenvalues, residuals and residual histories stay in the input units.
  Verification still uses spectral-norm bounds and checks the requested
  set.
- Sparse symmetry checks now use a relative maximum-entry tolerance.
  Nonsymmetric completeness checks reuse the general Schur form and the
  residuals of its eigenvectors. Both changes prevent an unintended
  symmetric solve. Refined Arnoldi extraction also reuses the Schur
  roots.
- The certificate now handles norms whose squares underflow or overflow.
  An overflowing sum in the error denominator could previously report
  zero backward error for an inaccurate eigenpair.
- When at least half of a sparse column consists of implicit zeros,
  eigencore now centers it using the raw moments. Subtracting the first
  stored entry from every implicit zero could lose precision or give a
  non-finite centered sum of squares even when the result fit in range.

### Completeness repair accuracy

- [`both_ends()`](https://bbuchsbaum.github.io/eigencore/reference/both_ends.md)
  now chooses distinct eigenvectors when a repeated value spans both
  ends of the selection. This prevents a short result from dense LAPACK
  or a spurious rank error from LOBPCG.

- When a short Golub-Kahan solve misses repeated singular values,
  eigencore scales the Gram operator and solves for missing directions
  more accurately. It checks both singular-vector equations in the
  original units.

- The Hermitian completeness repair solves its deflated complement in
  the probe’s transformed space (squared shift or shift-invert) to 1/100
  of the requested tolerance
  (`options(eigencore.completeness_repair_tol_factor)`). At the
  requested tolerance a backward error there maps back to A up to about
  `||G|| / (2 sqrt(mu) ||A||)` times larger, so repaired
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md)
  pairs landed at the tolerance and passed or failed with platform
  rounding.

### Native complex kernels for complex Hermitian problems

- Dense complex Hermitian inertia counts now factor the complex matrix
  with the Hermitian Bunch-Kaufman `zhetrf` (2x2 pivot blocks are
  Hermitian; their inertia comes from determinant and trace) instead of
  `dsytrf` on the real `2n x 2n` embedding, with the same backward-error
  reliability test (bound `2n * eps * (||M||_1 + growth)`, the
  embedding’s dimension). This serves
  [`eigen_count()`](https://bbuchsbaum.github.io/eigencore/reference/eigen_count.md)
  on complex matrices (method `"dense_bunch_kaufman_hermitian"`, was
  `"dense_bunch_kaufman_hermitian_embedding"`) and the completeness
  count of realified dense complex solves (the dense embedding carries
  its complex source and its context counts natively, doubling the
  counts). One factorisation is 2.0x faster (n = 1000: 0.073 vs 0.147 s;
  n = 2000: 0.51 vs 1.03 s; one thread, reference BLAS) and needs a
  quarter of the memory; the completeness step of a dense n = 2000, k =
  10 solve dropped from 1.0-1.2 s to 0.6 s (n = 1000: 0.2 -\> 0.11 s),
  and a dense n = 2000
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md)
  solve now passes the cost gate and is `inertia_verified` (was
  `probed`; 6.5 -\> 5.0 s).
  `options(eigencore.complex_inertia_native = FALSE)` restores the
  embedding count. Dense complex
  [`interval()`](https://bbuchsbaum.github.io/eigencore/reference/interval.md)
  targets keep their exact LAPACK route (no count involved).
- Matrix-free complex Hermitian operators
  (`linear_operator(..., dtype = "complex", structure = hermitian())`)
  with
  [`largest()`](https://bbuchsbaum.github.io/eigencore/reference/largest.md),
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  or
  [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md)
  and
  [`auto()`](https://bbuchsbaum.github.io/eigencore/reference/auto.md)
  or `lanczos(block = 1)` now run a scalar thick-restart Lanczos in
  complex arithmetic (new plan label
  `"native complex Hermitian thick-restart Lanczos (matrix-free)"`)
  instead of the real `2n` embedding, which finds every complex
  direction twice. Certification, polishing and the completeness check
  (on the embedding) are unchanged. Operator columns of the caller’s
  function fell 2.4-3.4x (n = 1000, k = 10: 1040 -\> 316 largest, 880
  -\> 256 dense largest; n = 2000: 1360 -\> 456, 880 -\> 316) and wall
  time 1.1-1.6x. `options(eigencore.complex_native_lanczos = FALSE)`
  restores the realified route; explicit sources (dense,
  [`complex_operator()`](https://bbuchsbaum.github.io/eigencore/reference/complex_operator.md))
  keep the realified native block kernels.

### Release polish (P26, P25, C63)

- Parallel work threshold (P26): every OpenMP region now estimates its
  work (multiply-adds; 4 per sparse nonzero and right-hand side) and
  gets at most
  `floor(work / getOption("eigencore.parallel_min_work", 65536))`
  threads, running serially below two. Small sparse products and early,
  short reorthogonalisations no longer pay fork/join and straggler costs
  on a 4-core machine. The threshold only sets team sizes; results are
  bitwise unchanged for any value (checked by
  `inst/validation/thread-determinism.R` and `test-release-polish.R`).
  `inst/benchmarks/bench-parallel-threshold.R` calibrates it on a
  machine.

- The threaded Lanczos reorthogonalisation (used while a sparse solve
  runs with more than one thread) was scalar OpenMP loops that ran at
  about 0.6x of OpenBLAS per thread (random sparse n = 20000, k = 10:
  175-189 ms vs 105-120 ms of single-thread BLAS when run on one
  thread), so 4 threads barely beat, or lost to, one. It now calls
  single-threaded BLAS `dgemm` on fixed 1024-row slabs shared among the
  threads and adds the partial sums in slab order: the same per-thread
  speed as the serial path, and results still identical for every thread
  count above one.

- With `eigencore.threads` above one, a native sparse solve now switches
  a multithreaded OpenBLAS / FlexiBLAS to one thread at its first sparse
  product even when that product runs serially (previously only at the
  first parallel product), so OpenBLAS workers no longer spin against
  eigencore’s threads in solves whose products are small. Dense solves
  are unchanged (their BLAS keeps its threads).

- Dense completeness count cost (P25): for a real dense Hermitian matrix
  (no `B`) of order at least
  `getOption("eigencore.completeness_cholesky_min_n", 400)` with a
  [`largest()`](https://bbuchsbaum.github.io/eigencore/reference/largest.md)
  /
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  target, the verified case of the inertia certificate is now proved by
  one Cholesky factorisation of `A - t I + gamma X X'` (or
  `t I - A + ...`; `X` the returned vectors) instead of a Bunch-Kaufman
  `dsytrf` count. Success shows that at most k eigenvalues lie beyond
  the threshold, which with Kahan’s residual bound is the same verdict
  as the count, so the status stays `"inertia_verified"` (a proof, not
  evidence); `certificate(fit)$completeness$inertia_method` reads
  `"dense_deflated_cholesky"` and `$cholesky_delta` records the rounding
  bound used. A factorisation that does not succeed falls back to the
  count, which still distinguishes failed from inconclusive. `dpotrf`
  costs about 0.6-1x of `dsytrf` on one thread and threads well in
  OpenBLAS (n = 2000: ~50 ms with 4 threads vs ~145 ms for `dsytrf`,
  which does not thread). The probe (evidence) is not used in place of
  the proof by default.

- The dense structure check now also reports exact symmetry from the
  same pass, memoised on the operator, so the dense Lanczos kernel no
  longer rescans the matrix before choosing `dsymv` (one n^2 pass less
  per dense solve).

- C63: the positive definite sparse shift-invert factor (supernodal LL’
  converted to simplicial LDL’) no longer keeps the explicit zeros of
  relaxed supernodal amalgamation (2-D grid 300 x 300: 4.12M -\> 2.93M
  stored entries, the same as the simplicial factorisation), so its
  solves do no extra work; it now also seeds the symbolic analysis of
  later inertia counts. Only exact zeros outside the symbolic Cholesky
  pattern (elimination tree of the permuted matrix) are dropped, so
  later numeric refactorisations (`Matrix::update()`) are unaffected.

### Nonsymmetric completeness probe: boundary resolution (P27)

- The nonsymmetric completeness probe no longer reports `"probed"` for a
  set that misses eigenvalues on a crowded edge. On a dense ring of
  moduli at the edge, or the edge of a large random matrix’s disk,
  Krylov-Schur converges eigenvalues in an order set by their angular
  isolation, not by moduli that differ by 1e-5. Before this change both
  the main solve and the single complement probe could miss the same
  pairs, and the result certified. That happened on 9 of 9 runs on a 600
  x 600 ring (60 pairs within 2e-3 of modulus 1), and on 2 of 9 runs on
  the random sparse n = 20000
  [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md)
  k = 6 matrices.
- When the best converged complement value lies within
  `eigencore.nonsym_probe_crowded_gap` (2e-3, relative) of the returned
  edge, the probe runs an independent pass. It uses a fresh start
  stream, twice the wanted count and 1.5x the subspace. The two passes
  must converge the same most preferred complement value; otherwise the
  probe escalates again, up to `eigencore.nonsym_probe_escalations` (2)
  times.
- An intruder found on the way is repaired as before. The boundary still
  counts as unresolved, and the result is `"inconclusive"` with
  `passed = FALSE`, in these cases:
  - the passes keep disagreeing;
  - the gap to the edge, or the median spacing of the values at the
    edge, is below `eigencore.nonsym_probe_resolution` (1e-4).
- Complements of dimension up to `eigencore.nonsym_probe_exhaust_limit`
  400. are first spanned completely, which settles the edge either way.
- A screening value within its residual of the edge, and not converged
  at the solve tolerance, now forces the solve-tolerance pass.
  Imaginary-part targets are exempt, because there the real eigenvalues
  tie at the edge.
- Edges with a clear gap pay nothing extra. Examples: sparse 5000
  [`largest_real()`](https://bbuchsbaum.github.io/eigencore/reference/largest_real.md)/[`smallest_real()`](https://bbuchsbaum.github.io/eigencore/reference/smallest_real.md),
  [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md)
  k = 1, dense 1500
  [`largest_real()`](https://bbuchsbaum.github.io/eigencore/reference/largest_real.md).
- Crowded edges pay one more probe pass:
  - benchmark `nonsym_sparse_n20000_LM_k6`: 2822 -\> 3990 operator
    columns, 4.0-4.2 -\> 7.6-7.7 s CPU (RSpectra: 3.0 s, wrong set);
  - random sparse 2000/5000
    [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md):
    +230-540 columns, +0.1-0.5 s.
- Sweeps:
  - 66 runs on dense-ring families (n = 400-800, k = 1/6/12, normal and
    non-normal) and 27 runs on nine n = 20000 random sparse matrices: no
    certified wrong set. Before, 100% of the first ring family and 2 of
    9 runs on the disk matrices were certified wrong.
  - Many correct ring results are now declined (`"inconclusive"`).
- The oracle generator has a new `ring` nonsymmetric spectrum (half of
  the former `complex_pairs` cases).

### Nonsymmetric Krylov-Schur restarts

- Native Arnoldi starts at `min(n, max(2k + 1, 20))` and doubles the
  subspace after 12 unsuccessful restarts at a given size. The growth
  limit remains four times the initial width, subject to a 1 GiB basis
  budget. An explicitly requested subspace stays fixed.
- Each restart retains nearby Schur directions alongside the requested
  roots. Only the retained block needs eigenvectors. Conjugate pairs
  stay together, including when ranking the adjoint solve by distance to
  the right eigenvalues.
- Long solves can reuse a transpose of a dense matrix or group short
  sparse rows of equal length. Each scratch copy is limited to 16 MiB.
- The independent search for missing roots starts with 56 columns for
  real-part and largest-magnitude targets when `n - 2k > 160` and
  `n <= 2048`. Other problems keep the 80-column default. The
  `eigencore.nonsym_probe_subspace` option still takes precedence.
  Crowded boundaries still require a wider independent check.
- When individually accurate left eigenvectors fail the biorthogonality
  check, eigencore can correct small overlaps within their span. It uses
  the correction only if both biorthogonality and the left residuals
  pass a new check against the original operator.

### Native-code assurance findings F4-F7

- `eigs_sym(which = "BE")` with a warm start (`opts = list(initvec =)`)
  and `eig_partial(target = both_ends(), initial_subspace =)` now take
  the native both-ends route (both thick-restart solves start from the
  supplied vector) instead of the unrestarted reference Lanczos, which
  converged 0 of 3 pairs on a 60 x 60 path Laplacian plus diagonal (F4).
  `"BE"` keeps RSpectra’s split (the extra pair from the high end when
  `k` is odd).
- An explicit
  [`lanczos()`](https://bbuchsbaum.github.io/eigencore/reference/lanczos.md)
  (scalar, `block = 1`) on a matrix-free Hermitian operator now runs the
  native thick-restart callback kernel, as
  [`auto()`](https://bbuchsbaum.github.io/eigencore/reference/auto.md)
  does, instead of the R prototype Lanczos that stopped after 3k + 20
  applies and failed its certificate (F5). The reference route remains
  for targets without a native kernel; there `maxit` now sets the
  Lanczos step budget when `max_subspace` is not given (it used to only
  cap the 3k + 20 default).
- [`shifted_tridiagonal_preconditioner()`](https://bbuchsbaum.github.io/eigencore/reference/shifted_tridiagonal_preconditioner.md)
  factors `A + shift * I` at construction and rejects a singular system
  with an error naming the preconditioner; the native LOBPCG names it
  too instead of a bare `status=-5` (F6).
- Built-in operator identities no longer depend on `long double`
  arithmetic: they hash the exact content of a Matrix source (all slots
  but the `factors` cache) and the structure flags, not the derived
  column moments, so a persisted plan, restart state or PSD factor
  matches the same matrix on every platform (F7).
  `identity_hash_format()` is now `"eigencore-identity-hash-v3"`;
  objects persisted under v2 fail with the typed
  `identity_format_changed` error and must be re-planned / re-factored.

### Single-thread performance (P19-P24)

- Implicitly centred sparse PCA (`svd_partial(center(A))`,
  `scale_cols(center(A), w)`) now runs the implicit Gram thick-restart
  Lanczos on a fused centred CSC kernel instead of the matrix-free
  Golub-Kahan callback cycle: 50000 x 1000, k = 10 went from ~1.35 s to
  ~0.31 s CPU (RSpectra on the centred function operator: ~0.28 s). Row
  or double centring keeps Golub-Kahan. Certification is unchanged.
- Sparse shift-invert with
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md):
  the inertia completeness count now starts its margin from the
  shift-invert factor’s own backward bound and needs two LDL’
  factorisations instead of four (2-D Laplacian n = 10000: ~107 -\> ~87
  ms CPU). The margin is still checked against each count’s actual
  bound.
- Exactly symmetric dense matrices are applied with `dsymv` (one
  triangle) in the thick-restart Lanczos kernel; dense symmetric 1500, k
  = 10: ~220 -\> ~165 ms CPU.
- Sparse matrices with few nonzeros per row use the ARPACK subspace
  `max(2k + 1, 20)` for scalar thick-restart Lanczos (was `3k + 20`):
  reorthogonalisation dominated there (20-40% less CPU at n = 20000, k =
  10..40). `options(eigencore.lanczos_sparse_row_nnz)` (64) sets the
  cut-off.
- The nonsymmetric completeness probe merges a missed eigenvalue found
  by its screening pass directly when that value already converged at
  the solve tolerance, instead of re-running the probe at full tolerance
  first (C60 case, sparse 20000 LM k = 6: ~13.6k -\> ~9.7k operator
  columns, ~12.6 -\> ~7.8 s; same repaired set).
- The benchmark runner records process CPU time per repetition
  (`cpu_median`, `cpu_min` in `results.csv`).

### Complex Hermitian eigenproblems on the iterative routes

- Complex Hermitian problems now run on the iterative routes with
  verified completeness. They are solved as the real symmetric `2n x 2n`
  embedding `[Re -Im; Im Re]` (every eigenvalue doubled, `k -> 2k`)
  through the ordinary real pipeline (native block Lanczos, LDL’
  shift-invert, native generalized Lanczos, interval slicing, dense
  LAPACK), and the real Ritz vectors are mapped back by a complex
  Rayleigh-Ritz step and certified on the complex operator. The real
  route’s completeness verdict (`"inertia_verified"`, `"probed"`,
  `"exact"`) transfers, so `certificate$passed` can be `TRUE`. New plan
  label
  `"native realified complex Hermitian route (real 2n embedding)"`;
  `fit$restart$inner_method` names the real route used.
- [`auto()`](https://bbuchsbaum.github.io/eigencore/reference/auto.md)
  keeps zheev for small dense complex Hermitian matrices (the real
  dense-partial thresholds, `n < 128` or `k / n > 0.25`) and now uses
  the embedding above them: dense `n = 500 / 1000 / 2000`, `k = 10` (one
  thread) went from 0.44 / 4.8 / 32 s to 0.17 / 1.1 / 4.9 s with the
  same eigenvalue accuracy.
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md)
  on a small dense complex matrix no longer errors (it was routed to a
  real-only shift-invert).
- [`lanczos()`](https://bbuchsbaum.github.io/eigencore/reference/lanczos.md)
  on complex input now works (it errored in `reorthogonalize_against`):
  it runs the realified native block kernel with `block = 2 * block` (at
  least 2). With `options(eigencore.complex_hermitian_realify = FALSE)`
  it runs the reference Lanczos, now fixed for complex arithmetic
  (Hermitian inner products, complex basis, real tridiagonal).
- [`lobpcg()`](https://bbuchsbaum.github.io/eigencore/reference/lobpcg.md)
  on complex input (reference LOBPCG) now converges: Hermitian Rayleigh
  quotients and Rayleigh-Ritz, an order-preserving complex
  B-orthonormalisation, complex preconditioners and constraints.
- New `complex_operator(re, im)` builds a complex operator from real and
  imaginary parts (dense or any `Matrix` class); the `Matrix` package
  has no complex sparse classes, so this is how complex sparse Hermitian
  matrices enter eigencore. Their embedding stays a `dgCMatrix`, so
  native sparse block Lanczos, CHOLMOD shift-invert
  ([`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md),
  [`shift_invert()`](https://bbuchsbaum.github.io/eigencore/reference/shift_invert.md),
  C60
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  routing) and CHOLMOD inertia counts all apply.
- Complex matrix-free Hermitian operators
  (`linear_operator(..., dtype = "complex", structure = hermitian())`)
  are supported (they errored); general complex matrix-free operators
  still error.
- Complex Hermitian-definite pencils (`B` Hermitian positive definite,
  complex or real) solve through the embedded real SPD pencil for every
  method;
  [`interval()`](https://bbuchsbaum.github.io/eigencore/reference/interval.md)
  targets now accept complex pencils, complex sparse and complex
  matrix-free operators (inertia counted and sliced on the embedding).
- Completeness of complex results from any route is checked on the
  embedding: the returned pairs are realified and counted (LDL’ inertia)
  or probed there, and a repaired set is mapped back and re-certified.
  Complex results previously stayed `"not_checked"`.
- Mapped-back complex pairs that miss the tolerance (typically after a
  completeness repair of an interior target on the embedding, whose
  deflated complement solve can land at ~1e-6) are polished on the
  complex operator: one shifted inverse-iteration step per unconverged
  pair (dense complex LU, sparse LU of the embedding, or a materialised
  small matrix-free operator), else a residual-started block Krylov
  expansion, then a complex Rayleigh-Ritz over all returned plus
  refinement vectors, re-certification and a completeness re-check.
  Found by the integration test of
  [`smallest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/smallest_magnitude.md)
  on dense n = 300, where pairs 4-6 had residuals 7e-7..2.3e-6 against
  `tol = 1e-8`.

### Multithreading on busy machines

- eigencore’s OpenMP sparse kernels no longer collapse when the machine
  is oversubscribed (P18, C57, C62). With the OpenMP runtime’s default
  spinning wait policy, every fork/join of a short kernel waited a
  scheduler time slice for a descheduled thread, so with 4 threads on 4
  busy cores solves ran 10-80 times slower than with one thread. Each
  parallel region is now timed; when regions run slower than they would
  serially, the team is halved, and larger teams are retried after a
  growing pause. With 8 competing CPU-bound processes on 4 cores,
  4-thread solves went from 16-19 s to 3-6 s (sparse symmetric n =
  20000,
  [`largest()`](https://bbuchsbaum.github.io/eigencore/reference/largest.md)
  /
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md))
  and from 7-12 s to 0.6-1.2 s
  ([`svd_partial()`](https://bbuchsbaum.github.io/eigencore/reference/svd_partial.md)
  50000 x 2000); quiet-machine timings are unchanged. Most of the
  remaining slowdown comes from a multithreaded OpenBLAS, which spins
  the same way; set `OPENBLAS_NUM_THREADS=1` on busy machines. Only the
  team size changes, so results stay independent of the load (and of the
  thread count as before). `options(eigencore.adaptive_threads = FALSE)`
  turns the governor off; `eigencore:::native_thread_info()` reports the
  `effective` team size.
- The default thread count is now also limited to the physical cores and
  to a container’s cgroup CPU quota.
- The inertia completeness cost gates scale their budget by the smaller
  of the solve’s elapsed and CPU time, so a solve slowed down by other
  processes no longer admits a minutes-long inertia count (C62).

### Nonsymmetric target completeness

- Nonsymmetric Krylov-Schur results
  ([`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)
  on general matrices,
  [`eigs()`](https://bbuchsbaum.github.io/eigencore/reference/eigs.md),
  matrix-free general operators, shift-invert for general matrices,
  diagonal-`B` sparse pencils) are now probed for completeness: a
  deflated Krylov-Schur run on the compression of the operator to the
  complement of the returned vectors looks for a more-preferred
  eigenvalue outside the returned set. Found intruders are merged in by
  a Schur-Rayleigh-Ritz step (`target_completeness = "repaired"`);
  otherwise the result reports `"failed"` or `"inconclusive"` and
  `passed = FALSE`. A clean probe reports `"probed"` (evidence, not
  proof; the margin does not cover pseudospectral effects of strongly
  non-normal matrices). Dense LAPACK general routes report `"exact"`.
  Fixes O16 (pairs outside the LI/SI/LM target set certified), O18
  (matrix-free smallest_magnitude) and C60 (random sparse n = 20000,
  largest_magnitude k = 6 missed the largest-modulus conjugate pair; now
  repaired). Options `eigencore.nonsym_probe_wanted` (6),
  `eigencore.nonsym_probe_subspace` (60),
  `eigencore.nonsym_probe_exhaust` (64),
  `eigencore.nonsym_probe_restarts` (1000) and
  `eigencore.nonsym_probe_screen_tol` (1e-4, the tolerance of a first
  screening pass) tune the probe. The probe costs roughly one more
  Krylov-Schur solve on hard (clustered) spectra; a 20000 x 20000 sparse
  [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md)
  k = 6 solve went from 8.7 s to 16.2 s (C60, repaired) and a dense 1500
  [`largest_real()`](https://bbuchsbaum.github.io/eigencore/reference/largest_real.md)
  k = 10 solve from 6.6 s to 6.9 s (single thread).

### SVD target completeness

- SVD results now carry a target-completeness verdict, so
  `certificate$passed` (residuals certified AND the returned triplets
  are the requested set) can be TRUE for
  [`svd_partial()`](https://bbuchsbaum.github.io/eigencore/reference/svd_partial.md),
  [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html) on SVD
  plans and
  [`svds()`](https://bbuchsbaum.github.io/eigencore/reference/svds.md)
  (also with `nu = 0` / `nv = 0`). Dense LAPACK routes and Gram routes
  that decompose the formed Gram matrix with LAPACK are `"exact"`.
  Krylov routes (Golub-Kahan, retained/block Golub-Kahan, randomized,
  implicit Gram, matrix-free, centred/scaled operators) are checked by
  an inertia count on the augmented matrix `[0 A; A' 0]` when `A` is an
  explicit matrix and the factorisation is cheap (`"inertia_verified"` /
  `"inertia_failed"`; cost gate
  `eigencore.svd_completeness_inertia_seconds` = 0.25 s and
  `eigencore.svd_completeness_inertia_ratio` = 0.1 of the solve time,
  only for `m + n <= eigencore.svd_completeness_inertia_max_dim` =
  20000; `options(eigencore.target_completeness = "inertia")` always
  counts), and otherwise by the deflated-complement probe on the Gram
  operator `A'A` (or `AA'`, smaller side) with a repair round when a
  missing value is found (`"probed"` / `"repaired"` / `"failed"`). A
  short result (fewer triplets than requested, e.g. a Krylov space
  exhausted by repeated singular values) is completed from the deflated
  Gram complement and kept when it certifies.
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md)
  SVD targets have no probe: matrix-free interior SVD results stay
  `"not_checked"` (`passed = FALSE`, `residual_passed = TRUE`). Fixes
  oracle finding O8 (missing copies of repeated singular values).

### Interval targets and spectrum slicing

- New `interval(a, b)` target: `eig_partial(A, target = interval(a, b))`
  returns every eigenvalue of a Hermitian matrix (or of a pencil with
  symmetric positive definite `B`) in the closed interval `[a, b]`; one
  end may be infinite. `k` may be omitted (it is inferred from an
  inertia count); a supplied `k` is an upper bound and an error if the
  interval holds more. Dense matrices (and sparse ones with
  `n <= eigencore.interval_dense_limit`,
  800. use LAPACK `dsyevr` with a value range (generalized: after the
       Cholesky reduction); the selection is exact
       (`target_completeness = "exact"`). Sparse matrices are counted at
       both end points, split into slices by bisection on inertia counts
       (60-200 eigenvalues per slice, chosen from CHOLMOD’s predicted
       factor cost, or `eigencore.interval_slice_size`), each slice
       solved by (LDL^T) shift-invert Lanczos at its centre on one
       shared symbolic analysis (block Lanczos when copies of a repeated
       eigenvalue are missing), and the slices merged (Rayleigh-Ritz on
       pairs near a slice boundary removes duplicates). The result is
       certified by residuals and by the count: `"inertia_verified"`
       when the returned values provably are all `m` eigenvalues of the
       interval, `"inertia_failed"` (`passed = FALSE`) when the returned
       count differs, `"inertia_inconclusive"` when an eigenvalue sits
       within the residual bound just outside an end point. Values
       within the residual bound of an end point are reported in
       `certificate(fit)$completeness$boundary_ambiguous`, never
       dropped. `fit$interval` holds the counts and a per-slice table.
- [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)
  / [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html) /
  [`plan_solver()`](https://bbuchsbaum.github.io/eigencore/reference/plan_solver.md)
  for eigenproblems: `k` now defaults to `NULL` and is required (with a
  clear error) except for interval targets.
- C60:
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  on a large sparse symmetric matrix with positive diagonal and a cheap
  factor (`n >= eigencore.smallest_ldl_min_n`, 10000; CHOLMOD-predicted
  fill at most `eigencore.smallest_ldl_max_fill` = 20 times `nnz(A)` and
  at most `eigencore.smallest_ldl_max_flops` = 5e10 flops) is planned as
  (LDL^T) shift-invert below the spectrum instead of Lanczos. The solve
  proves the shift below the spectrum with a positive definite factor at
  0 (or slightly below 0 for a singular PSD matrix) and otherwise falls
  back to the Lanczos route
  (`fallback_reason$code == "spd_shift_rejected"`).
  `options(eigencore.smallest_ldl_route = FALSE)` disables the route.
  2-D Laplacian n = 250000, k = 10 (CPU seconds, best of 2, machine
  under heavy external load): Lanczos route 150 s and uncertified (error
  3.5e-4) -\> 12.7 s certified with `inertia_verified` (RSpectra
  `sigma = 0`: 4.3 s, no certificate).
- Shift-invert Lanczos applies the sparse (LDL^T) solve natively (a
  native composite-kernel leaf calling CHOLMOD’s `cholmod_solve2`
  through the ABI-guarded Matrix C API, or eigencore’s own triangular
  solves on the simplicial factor;
  `options(eigencore.native_ldl_solve = "auto" / "cholmod" / "eigencore" / FALSE)`),
  also for generalized problems as `R (A - sigma B)^{-1} R'`. A shift
  below the Gershgorin bound is factored with a supernodal (LL^T)
  (converted to simplicial (LDL^T)), which is 2-3 times faster than the
  simplicial (LDL^T) and proves positive definiteness. On the 2-D
  Laplacian n = 250000 (`shift_invert(0)`, k = 10) the native solve did
  not measurably change total CPU time (the Lanczos steps are dominated
  by the triangular solves themselves); the remaining gap to RSpectra
  (6.6 s without the completeness count vs 4.3 s) is the factorisation,
  its validation probe and the certificate.
- The shift-invert factor and its inertia at `sigma` seed the inertia
  completeness certificate (symbolic analysis reused by
  `Matrix::update()`, a count at `sigma` itself is free;
  `completeness$reused_symbolic`, `completeness$reused_counts`).

### Eigenvalue counting, LDL’ shift-invert and counting certificates

- New `eigen_count(A, sigma, B = NULL)` counts the eigenvalues of a real
  symmetric or complex Hermitian matrix (or a pencil with symmetric
  positive definite `B`) below, at and above `sigma` from the inertia of
  an (LDL^T) factorisation of `A - sigma B` (Sylvester’s law): dense
  Bunch-Kaufman (`dsytrf`), CHOLMOD simplicial (LDL^T) with an AMD
  ordering for sparse input (symbolic analysis reused across shifts), a
  Sturm sequence for tridiagonal input, exact comparison for diagonal
  input. Each count reports its method, pivot growth, smallest pivot and
  a backward-error bound, and a `reliable` flag; a shift at (or
  numerically at) an eigenvalue is moved to `sigma -/+ delta` with the
  eigenvalues in that band counted as `zero`, an unpivoted sparse
  breakdown falls back to dense Bunch-Kaufman for `n <= 4000`, and an
  unresolved count is reported with `reliable = FALSE`.
- Sparse Hermitian shift-invert
  ([`shift_invert()`](https://bbuchsbaum.github.io/eigencore/reference/shift_invert.md),
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md),
  `eigs_sym(sigma = )`) factors `A - sigma B` with CHOLMOD (LDL^T)
  instead of
  [`Matrix::lu`](https://rdrr.io/pkg/Matrix/man/lu-methods.html). Factor
  time / fill: random sparse n = 5000 0.56 s / 1.1M vs 8.7 s / 8.5M; 2-D
  Laplacian n = 250000 1.7 s / 9.2M vs about 420 s / 209M.
  `eigs_sym(S, 5, sigma = )` end to end: 9.1 s -\> 0.72 s and 427 s -\>
  5.1 s (RSpectra: 4.3 s and 3.2 s). The factor is validated (pivot
  growth, a probe solve’s backward error, one step of iterative
  refinement when needed); otherwise the solve falls back to
  [`Matrix::lu`](https://rdrr.io/pkg/Matrix/man/lu-methods.html), labels
  the result “(sparse LU solve callback)” and records a
  `factorization_unreliable` fallback reason. Route labels now read
  “(sparse LDL’ solve callback)” and the factorisation contract provider
  is `Matrix::Cholesky_LDL_reference_factorization`. Generalized
  shift-invert also accepts a sparse, non-diagonal SPD `B`.
- Deterministic target completeness (C50): for Hermitian problems with
  an explicit matrix, the returned set of a certified
  [`largest()`](https://bbuchsbaum.github.io/eigencore/reference/largest.md),
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  or
  [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md)
  solve (and, with `completeness = "inertia"`, a
  [`nearest()`](https://bbuchsbaum.github.io/eigencore/reference/nearest.md)
  solve) is now proved complete by eigenvalue counting. Kahan’s residual
  bound places every returned value within `rho` of its own eigenvalue,
  and an inertia count beyond the returned edge equal to `k` gives
  `target_completeness = "inertia_verified"`; a count proving a missing
  value repairs the set (deflated complement solve) or gives
  `"inertia_failed"` with `passed = FALSE`; an eigenvalue cluster
  straddling the edge within the residual bound gives
  `"inertia_inconclusive"` (no claim; `passed` unaffected). Generalized
  problems count `A - t B`, using an inertia lower bound of
  `lambda_min(B)`.
- Behaviour change: completeness modes are now `"auto"` (new default),
  `"inertia"`, `"probe"` and `"none"` (`lanczos(completeness = )`,
  `options(eigencore.target_completeness = )`). `"auto"` counts when the
  matrix is explicit and the predicted factorisation time (CHOLMOD
  symbolic analysis; `n^3/3` flops dense) is at most
  `max(0.5 s, solve time)` (`eigencore.completeness_inertia_seconds`,
  `eigencore.completeness_inertia_ratio`), and runs the probabilistic
  probe otherwise and for matrix-free operators. Results that used to
  report `"probed"`/`"repaired"` on explicit matrices now report
  `"inertia_verified"` (or `"inertia_inconclusive"` when `k` splits a
  multiple eigenvalue). Overhead: dense n = 1500, k = 10: +0.05 s (0.13
  -\> 0.18 s); sparse random n = 20000 (fill too large, probe kept):
  +0.1 s for the symbolic analysis.
- `Matrix (>= 1.6-2)` is now also a `LinkingTo` dependency (CHOLMOD
  symbolic analysis through Matrix’s C API; used only when the loaded
  Matrix ABI matches the one eigencore was built against).

### Behaviour change: two-norm backward errors

- Certificate backward errors now use the standard normwise 2-norm
  definition,
  `||A x - lambda B x|| / ((||A||_2 + |lambda| ||B||_2) ||x||)` for
  eigenpairs and `sqrt(||A v - s u||^2 + ||A^H u - s v||^2) / ||A||_2`
  for singular triplets, instead of dividing by Frobenius norms (up to
  `sqrt(rank)` times larger, so certificates were correspondingly more
  lenient). Reported backward errors are larger than before, and results
  whose residuals only met the Frobenius-scaled tolerance now fail.
- The denominator is exact where cheap (diagonal matrices, a full
  computed spectrum, `metadata$two_norm`) and otherwise a lower bound on
  `||A||_2`: the largest column norm, `||A x|| / ||x||` of the certified
  vectors, or, only when it could flip a failing pair, a short
  deterministic Lanczos estimate memoised per operator (it does not use
  the random-number stream). A lower bound over-states the backward
  error, so `passed` stays sound.
- `norm_bound_type` values are now `"two_norm_exact"`,
  `"two_norm_lower_bound"` and `"identity_exact"` (replacing
  `frobenius_exact`, `frobenius_metadata` and
  `frobenius_hutchinson_estimate`); new fields `norm_source` and
  `norm_values` record where the scale came from. The stochastic
  Hutchinson norm estimate is gone, so matrix-free operators without
  norm metadata now certify (`scale_is_estimate` is always `FALSE` for
  built-in certificates). The planner accordingly routes matrix-free
  smallest and nearest (interior) SVD targets to the native matrix-free
  Golub-Kahan routes without requiring `metadata$frobenius_norm` (the
  plan control `requires_nonestimated_norm_scale` is now `FALSE`);
  before, a callback operator without metadata got the largest-target
  route or an unsupported-interior error. Native solvers use the same
  lower bounds for their internal convergence scales; the implicit Gram
  SVD kernel runs at `tol / 2` and, if the exact certificate still
  fails, retries once at a tighter tolerance.
- Certificates for complex eigenvectors of real sparse or matrix-free
  operators apply the operator to real and imaginary parts instead of
  densifying the source.

### Correctness fixes

- Wide matrices (`nrow < ncol`) with smallest or nearest singular-value
  targets now run native Golub-Kahan on the adjoint view (sparse
  transpose, dense transpose, or swapped callbacks; nothing is
  densified) so the start vector lives in the small side. Starting in
  the large side let its null space leak into the Krylov basis, and
  condition numbers above ~3e4 stalled near 1e-5 backward error and came
  back uncertified while the tall case certified. Certificates are still
  computed on the original matrix.

- The retained IRLBA/LBD Golub-Kahan native attempt is robust: its
  augmented tail is seeded from the dominant Ritz residual (it
  previously started from a rounding-noise residual column), and it
  thick-restarts from the kept Ritz block instead of giving up when its
  fixed basis fills. On a 320-case seeded sweep it now certifies every
  case without fallback (before: 177 fallbacks, 67 of them uncertified).
  Adaptive Golub-Kahan restarts from a fresh vector after an
  invariant-subspace breakdown, so a converged warm start no longer
  returns spurious zero singular values. Golub-Kahan norms use the BLAS
  helper instead of `long double` accumulation.

- Target completeness (C50): a single-vector Krylov solve could miss a
  copy of an exactly repeated eigenvalue (spectrum `9, 9, 7, 7, 7`
  returned as `9, 9, 7, 7, 5`) and still certify, because residuals
  prove each pair but not the returned set. Certified Hermitian Krylov,
  LOBPCG and edge shift-invert results (standard, and native generalized
  SPD Lanczos in its transformed space) for
  [`largest()`](https://bbuchsbaum.github.io/eigencore/reference/largest.md),
  [`smallest()`](https://bbuchsbaum.github.io/eigencore/reference/smallest.md)
  and
  [`largest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/largest_magnitude.md)
  targets are now followed by a deflated complement probe: a short
  native block Lanczos run on the operator restricted to the complement
  of the returned vectors, from a fixed-seed start that leaves R’s
  random stream untouched. An intruding eigenvalue triggers a deflated
  complement solve and Rayleigh-Ritz merge, then a re-probe. The outcome
  is recorded in `certificate$target_completeness` (`"probed"`,
  `"repaired"`, `"failed"`, `"exact"`, `"not_checked"`) with details in
  `certificate$completeness`; `"failed"` makes `passed` `FALSE`
  (`residual_passed` keeps the residual verdict). Opt out with
  `lanczos(completeness = "none")` or
  `options(eigencore.target_completeness = "none")`. The probe is
  probabilistic: it can prove a returned set incomplete but not
  complete.

- `center(rows = TRUE, columns = TRUE)` now double centers correctly.
  Row means were taken from the uncentered matrix, so the grand mean was
  subtracted twice on the dense, callback, and native CSC paths.

- Column-centered `dgCMatrix` operators carry their exact Frobenius
  norm, so their SVD certificates can pass instead of always reporting
  an estimate.

- Complex Frobenius norms no longer drop imaginary parts, and sparse
  sources are no longer densified to compute a certificate norm.

- Complex Hermitian eigenproblems and Hermitian-definite pencils use the
  `zheev`-based kernels, so repeated eigenvalues keep an orthonormal
  (B-orthonormal) eigenbasis.

- `eig_full(A, B)` with a symmetric but indefinite or singular `B` falls
  back to QZ instead of failing in `dpotrf` (unless
  `structure = hermitian()` is requested explicitly).

- The Gram SVD zero threshold is relative to the matrix scale instead of
  `max(1, d)`, so tiny-norm matrices no longer return zero singular
  values.

- NA, NaN, and Inf matrix inputs are rejected when the operator is
  built.

- `k`/`rank` are validated once (whole number in `1..n`), eigenproblems
  require a square operator, and `both_ends(k_low, k_high)` must match
  `k`.

- `seed =` in
  [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)/[`svd_partial()`](https://bbuchsbaum.github.io/eigencore/reference/svd_partial.md)
  restores the global random stream on exit.

- [`shifted_tridiagonal_preconditioner()`](https://bbuchsbaum.github.io/eigencore/reference/shifted_tridiagonal_preconditioner.md)
  accepts symmetric storage and reads the bands without an R-level loop.

- Native kernels use 64-bit offsets for basis and certificate indexing,
  so problems with more than 2^31 basis or vector entries no longer
  overflow.

- Block Lanczos and block Golub-Kahan always run two Cholesky-QR passes
  (previously only for n \< 64), keeping new blocks orthonormal when the
  residual block is ill-conditioned.

- Scalar Lanczos and Golub-Kahan stop with a clear error on non-finite
  values; NaN no longer passes the native symmetry and positive-diagonal
  checks, and is no longer hidden in maximum backward-error summaries.

- The native Gram SVD start vector is no longer an exact alternating
  sign pattern (orthogonal to the constant vector), and its zero
  threshold is scale invariant.

### Iteration limits, subspace sizes and nonsymmetric targets

- **Behaviour change:** `maxit` in
  [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md),
  [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html) and
  [`plan_solver()`](https://bbuchsbaum.github.io/eigencore/reference/plan_solver.md)
  is now what its documentation always said, an iteration limit. It used
  to set the Krylov subspace size. It now caps thick-restart cycles
  (scalar, block, generalized and shift-invert callback Lanczos),
  Krylov-Schur restarts (nonsymmetric Arnoldi), restart cycles
  (reference Arnoldi), LOBPCG iterations, and Lanczos steps on
  unrestarted routes. The resolved limit is recorded in
  `plan$controls$iteration_limit` and
  `plan$controls$iteration_limit_kind`. To set the subspace size, use
  `max_subspace` on the method descriptor:
  [`lanczos()`](https://bbuchsbaum.github.io/eigencore/reference/lanczos.md),
  [`golub_kahan()`](https://bbuchsbaum.github.io/eigencore/reference/golub_kahan.md),
  the new `auto(max_subspace =)` (honoured by whichever Krylov route the
  planner picks, including shift-invert and the SVD Golub-Kahan /
  implicit-Gram routes), and the new `shift_invert(max_subspace =)`.
  Code that passed `maxit = m` to get an `m`-dimensional subspace should
  pass `method = auto(max_subspace = m)` or `lanczos(max_subspace = m)`
  instead. If `lanczos(max_restarts =)` or `lobpcg(maxit =)` disagrees
  with `maxit`, that is now an error.
  [`lobpcg()`](https://bbuchsbaum.github.io/eigencore/reference/lobpcg.md)
  now defaults to `maxit = NULL`, which means the solve’s `maxit` or the
  `eigencore.lobpcg_maxit` option (200).
- RSpectra shims: `opts$ncv` now maps to `auto(max_subspace = ncv)` (or
  `lanczos(max_subspace = ncv)` with `initvec`), so the route is the
  same as without it. In
  [`eigs()`](https://bbuchsbaum.github.io/eigencore/reference/eigs.md)/[`eigs_sym()`](https://bbuchsbaum.github.io/eigencore/reference/eigs_sym.md),
  `opts$maxitr` maps to `maxit` instead of being ignored.
  [`svds()`](https://bbuchsbaum.github.io/eigencore/reference/svds.md)
  still ignores `maxitr` and warns about it.
- [`eigs()`](https://bbuchsbaum.github.io/eigencore/reference/eigs.md)
  computes left eigenvectors only when asked, as
  [`RSpectra::eigs()`](https://rdrr.io/pkg/RSpectra/man/eigs.html) does.
  The new `left = FALSE` argument skips the adjoint Arnoldi solve and
  its certificate, which roughly halves the cost.
  [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)
  and [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html)
  take a new `left_vectors = c("auto", "none", "compute")` argument. The
  default `"auto"` keeps the two-sided certificate.
- The default scalar thick-restart Lanczos subspace is now ARPACK-like
  (`max(2k + 1, 20)`, capped at `n`) instead of `3k + 20`.
- Thick-restart Lanczos and implicit-Gram SVD results are sorted by
  target order. Previously values came back in lock order (for example
  9, 7, 9).
- Nonsymmetric
  [`smallest_magnitude()`](https://bbuchsbaum.github.io/eigencore/reference/smallest_magnitude.md)
  is supported. Dense and sparse inputs run through shift-invert Arnoldi
  at `sigma = 0`. If `A` is singular, the shift is perturbed and the
  change is recorded. Matrix-free operators use the Krylov-Schur
  smallest-magnitude ranking directly.
- Nonsymmetric `nearest(sigma)` and `shift_invert(sigma)` run
  Krylov-Schur Arnoldi on a factorised `A - sigma I`: dense LAPACK QR,
  sparse LU with AMD ordering, or a user `solve`. Eigenvalues are
  recovered as `lambda = sigma + 1/theta`. Right and left residuals are
  certified on the original `A`, and transposed solves reuse the forward
  factorisation. As a result, `eigs(A, k, sigma =)` now works for
  nonsymmetric `A` with a real `sigma`.
- Factorization labels now match the code. Tridiagonal shift-invert and
  metric solves use pivoted LU (`dgttrf`/`dgttrs`), so the labels
  changed from `tridiagonal_thomas_*` to `tridiagonal_lu_*`, and
  `native_sparse_tridiagonal_thomas` became
  `native_sparse_tridiagonal_lu`. Shift-invert routes that run the
  native thick-restart Lanczos callback are now labelled
  `native thick-restart ... Lanczos shift-invert (... solve callback)`
  instead of `reference ...`.

### Multithreaded sparse kernels

- Native sparse (`dgCMatrix`) products now run on OpenMP threads:
  `A^T X` as a per-column gather, `A X` as a gather over a CSR copy (or
  per-thread row slabs for tall matrices) built once per solve, the
  centred and centred-scaled operators, and the implicit `A^T A` /
  `A A^T` operators of sparse
  [`svds()`](https://bbuchsbaum.github.io/eigencore/reference/svds.md) /
  [`svd_partial()`](https://bbuchsbaum.github.io/eigencore/reference/svd_partial.md).
  Sparse products are bitwise identical for every thread count. The
  thread count is `getOption("eigencore.threads")`; the default is 1
  under `R CMD check` or `_R_CHECK_LIMIT_CORES_`, otherwise
  `OMP_NUM_THREADS` or the processor count capped at 8. Builds without
  OpenMP (Apple clang) stay serial. See
  [`?"eigencore-threads"`](https://bbuchsbaum.github.io/eigencore/reference/eigencore-threads.md).
- During a multithreaded sparse solve, a spinning-thread BLAS (OpenBLAS
  pthreads, FlexiBLAS) is switched to one thread and restored
  afterwards, and the Lanczos reorthogonalisation runs on eigencore’s
  own OpenMP kernels, so BLAS and OpenMP threads do not compete. Results
  with one and several threads agree to rounding.
- Multi-column sparse products use row-major panels, and the
  centred-scaled sparse operator no longer applies one column at a time.
  R-level block applies no longer duplicate `Y` when `beta = 0` and
  accept `Y = NULL`.

### RSpectra compatibility

- [`eigs()`](https://bbuchsbaum.github.io/eigencore/reference/eigs.md),
  [`eigs_sym()`](https://bbuchsbaum.github.io/eigencore/reference/eigs_sym.md)
  and
  [`svds()`](https://bbuchsbaum.github.io/eigencore/reference/svds.md)
  follow the RSpectra signatures: `sigma` (nearest eigenvalues),
  function inputs (`n`/`args`, `Atrans`/`dim`), `eigs_sym(lower =)`
  reading one triangle, default `which = "LM"` for
  [`eigs_sym()`](https://bbuchsbaum.github.io/eigencore/reference/eigs_sym.md),
  decreasing value order from
  [`eigs_sym()`](https://bbuchsbaum.github.io/eigencore/reference/eigs_sym.md),
  and `opts$tol`, `ncv`, `retvec`, `initvec`, `center`, `scale`. Unused
  or unknown `opts` entries and unknown `which` codes are reported
  instead of being ignored, `nu`/`nv` are honoured, and non-convergence
  warns.

### Documentation and infrastructure

- New reproducible benchmark suite, `inst/benchmarks/run-suite.R`
  (profiles `quick`, `standard`, `scaling`; filters for families,
  methods, threads and repetitions; optional SuiteSparse cases). It
  times eigencore, RSpectra, irlba, PRIMME and dense base R on
  deterministic problem families, records operator applications, memory
  and the full environment (CPU, BLAS, threads, package versions, git
  SHA, load), and checks every method’s output independently: two-sided
  residuals, 2-norm backward error against a high-accuracy `||A||_2`,
  value error against analytic, dense or cross-checked certified
  references, and whether the wanted set was returned. Results are
  stored under `inst/benchmarks/results/`; `inst/benchmarks/report.R`
  summarises them. The README table and the benchmarks article now
  render from those stored results instead of timing at build time, and
  a manual `benchmarks` GitHub workflow runs the suite and uploads the
  results. `inst/benchmarks/bench-readme.R` is a thin wrapper around the
  suite.

## eigencore 1.3.0 (2026-08-25)

### Certified positive-semidefinite geometry

- Add a frozen, additive real-double PSD surface:
  [`psd_tolerance()`](https://bbuchsbaum.github.io/eigencore/reference/psd_tolerance.md),
  [`psd_policy()`](https://bbuchsbaum.github.io/eigencore/reference/psd_policy.md),
  [`psd_identity()`](https://bbuchsbaum.github.io/eigencore/reference/psd_identity.md),
  [`psd_factor()`](https://bbuchsbaum.github.io/eigencore/reference/psd_factor.md),
  [`psd_gram_factor()`](https://bbuchsbaum.github.io/eigencore/reference/psd_gram_factor.md),
  [`psd_laplacian()`](https://bbuchsbaum.github.io/eigencore/reference/psd_laplacian.md),
  [`psd_capabilities()`](https://bbuchsbaum.github.io/eigencore/reference/psd_capabilities.md),
  [`psd_spectrum()`](https://bbuchsbaum.github.io/eigencore/reference/psd_spectrum.md),
  [`psd_rank()`](https://bbuchsbaum.github.io/eigencore/reference/psd_rank.md),
  [`psd_nullity()`](https://bbuchsbaum.github.io/eigencore/reference/psd_nullity.md),
  [`psd_apply()`](https://bbuchsbaum.github.io/eigencore/reference/psd_apply.md),
  [`psd_operator()`](https://bbuchsbaum.github.io/eigencore/reference/psd_operator.md),
  [`psd_reduce()`](https://bbuchsbaum.github.io/eigencore/reference/psd_reduce.md),
  [`psd_lift()`](https://bbuchsbaum.github.io/eigencore/reference/psd_lift.md),
  [`psd_solve()`](https://bbuchsbaum.github.io/eigencore/reference/psd_solve.md),
  [`psd_gram()`](https://bbuchsbaum.github.io/eigencore/reference/psd_gram.md),
  [`psd_orthonormalize()`](https://bbuchsbaum.github.io/eigencore/reference/psd_orthonormalize.md),
  and
  [`psd_reduced_operator()`](https://bbuchsbaum.github.io/eigencore/reference/psd_reduced_operator.md).
  Identity, diagonal, dense spectral, and dense Gram factors expose
  complete numerical actions with typed validation, provenance,
  certificates, work, retained-memory, and RDS integrity records.
- Define the singular geometry explicitly: the source is a seminorm in
  its original coordinates, while canonical reduction represents the
  metric on `image(K)` or the quotient by `null(K)`. Roots, inverse
  roots, pseudoinverses, complementary projectors, reduction/lift, block
  orthonormalization, and reduced operators satisfy independently
  certified postconditions.
  [`psd_solve()`](https://bbuchsbaum.github.io/eigencore/reference/psd_solve.md)
  is a strict equation solver and rejects RHS null components;
  pseudoinverse application remains total.
- Freeze separate Frobenius-relative tolerances for symmetry,
  positivity, numerical rank, and RHS compatibility. Classification
  retains original and repaired spectra, exact threshold categories, and
  repair defects. No `max(1, scale)` floor is inserted, so
  zero-absolute-tolerance classification remains invariant under finite
  positive rescaling.

### Structural sparse paths

- Add non-densifying `dgCMatrix` Gram factors that certify form and Gram
  actions from a supplied factor while withholding unsupported roots,
  rank, projectors, reduction, and solves.
- Add `dgCMatrix`/`dsCMatrix` graph-Laplacian validation for symmetry,
  non-positive off-diagonals, zero row sums, optional canonical diagonal
  repair, and connected-component algebraic nullity. The structural
  route exposes form and Gram actions without claiming a complete
  spectrum.
- Generic sparse symmetric matrices and opaque callbacks remain
  unsupported PSD-factor sources. Capability failures are typed and
  occur before callback probing, dense conversion, or undocumented
  approximation. The existing generalized-eigen `B`/`metric=` API
  remains SPD-only; singular PSD problems use explicit image-space
  reduction.

### Certification and downstream conformance

- Add adversarial numerical coverage for exact threshold neighbors,
  scales from `1e-12` through `1e12`, repeated eigenspaces, null
  contamination, permutation and block metamorphisms, mutation adequacy,
  strict-solve compatibility, serialization integrity, and fail-closed
  capability paths.
- Certify 50,000-row sparse Gram and path-Laplacian fixtures without
  dense `n` by `n` state, recording retained bytes, cumulative R
  allocation, isolated-process peak RSS, and reusable-action timing
  separately.
- Add a provenance-required installed-consumer gate using exported APIs
  only. gprocrustes O/SO and quotient-space checks and DKGE root,
  projector, orthonormalization, and K-Procrustes differential checks
  pass. A pre-existing DKGE tiny-scale threshold divergence remains
  explicit rather than weakening eigencore’s relative policy. rfugw
  adoption is deferred because its candidate spectral auxiliaries do not
  require the PSD factor algebra.

## eigencore 1.2.0 (2026-08-25)

### Reusable solver workflows

- [`plan_solver()`](https://bbuchsbaum.github.io/eigencore/reference/plan_solver.md)
  now returns a schema-versioned executable plan containing the problem,
  original method descriptor, selected route, canonical controls,
  execution arguments, all 20 route-affecting package options, operator
  identity/revision records, serialization capability, and
  retained-memory metadata. `solve(plan)` validates and executes that
  frozen route without invoking the planner. `replan = TRUE` is the
  explicit opt-in to a fresh decision under current policy; execution
  arguments cannot be overridden.
- [`linear_operator()`](https://bbuchsbaum.github.io/eigencore/reference/linear_operator.md)
  gains `operator_id`, `revision`, and `portable` provenance.
  Matrix-backed and built-in composite operators derive deterministic
  portable identities from dimensions, structure, transformation
  parameters, and values. Callback operators without explicit provenance
  receive opaque session-local identities and restored cross-session
  plans fail before the callback is invoked.
  [`operator_identity()`](https://bbuchsbaum.github.io/eigencore/reference/operator_identity.md)
  exposes the typed records.
- Eigen and SVD results distinguish `planned_method` from
  `actual_method` (`method` remains the compatibility alias for the
  latter), report `fallback_used` and a typed `fallback_reason`, and
  retain the exact immutable plan that governed execution. Legacy result
  fields remain available.
- [`work()`](https://bbuchsbaum.github.io/eigencore/reference/work.md)
  returns a schema-versioned `eigencore_work` record with separate
  logical block-call and column counts for the operator, adjoint,
  metric, preconditioner, and current-certificate phases, plus
  iterations, restarts, and phase timings. Callback counts are captured
  at the operator boundary, including native callback cycles; `matvecs`
  remains unchanged as `legacy_matvecs`. Routes whose native controller
  cannot yet prove a split use `NA` and `complete = FALSE` rather than
  inventing equivalent work.
- [`restart_state()`](https://bbuchsbaum.github.io/eigencore/reference/restart_state.md)
  constructs immutable, schema-versioned basis states only from freshly
  certified eigen or SVD results, while
  [`retained_bytes()`](https://bbuchsbaum.github.io/eigencore/reference/retained_bytes.md)
  reports their exact version-1 R retention.
  `solve(plan, restart_state = ...)` admits basis reuse only for
  standard real Hermitian Lanczos on dense double, CSC, and callback
  operators. Exact-revision reuse may retain a deterministic,
  target-safe fitted start block, but never recurrence, locks, cached
  operator actions, convergence, or certificates. Changed revisions and
  lineages use only the public basis; incompatible and unsupported
  routes fail before the current operator is applied.

### Sparse operator performance

- `scale_cols(center(A, columns = TRUE), weights)` now recognizes a real
  `dgCMatrix` and builds one fused native operator for `(A - 1 mu^T) D`.
  Forward and adjoint block application, including `alpha`/`beta`
  accumulation, stay in C++; native Golub-Kahan consumes the sparse
  matrix, means, and weights directly, without materializing the
  centered matrix or crossing an R callback boundary inside the
  iteration. One CSC moments pass supplies exact centered-and-scaled
  Frobenius metadata, so the resulting two-sided SVD certificate reports
  `norm_bound_type = "frobenius_metadata"` and
  `scale_is_estimate = FALSE`. Zero columns, zero/negative/extreme
  finite weights, transpose algebra, planner provenance, and strict
  installed-package execution are covered by the v1.2 sparse-PCA gate.

## eigencore 1.1.0 (2026-08-24)

### New features

- [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)
  and [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html)
  gain an `initial_subspace` argument: a public, certified warm-start
  seam for standard real Hermitian Lanczos — the native paths on
  explicit dense double and `dgCMatrix` operators, the native
  matrix-free callback path selected by `lanczos(block > 1)`, and the
  scalar matrix-free reference path selected by `lanczos(block = 1)`.
  The supplied subspace is orthonormalized at the solver boundary and
  fitted to the method’s start block: accepted directions are augmented
  deterministically when short, and when the accepted rank exceeds the
  block width the block is a seeded random rotation of the full accepted
  basis, so every supplied direction contributes generic weight (a
  k-column continuation subspace handed to a scalar method warm-starts
  all k targets, not just the first). Rank detection is invariant to
  column scaling, and the fitted start block is orthonormal. The start
  is treated only as a hint — every solve recomputes projected
  quantities, residuals, orthogonality, convergence, and a fresh
  current-operator certificate. A fully supplied subspace already
  invariant at the requested tolerance is discarded to a cold start:
  residual certification proves eigenpair accuracy, not that an
  invariant block contains the requested extremal pairs.
  `initial_subspace = NULL` preserves cold behavior exactly. Unsupported
  generalized, shift-invert, and dense-fallback plans error. Results,
  plans, and
  [`diagnostics()`](https://bbuchsbaum.github.io/eigencore/reference/diagnostics.md)
  report start provenance plus exact operator block calls, operator
  columns, and certification columns. Reusable restart-state objects and
  generalized/transformed promotion remain future work.
- [`lanczos()`](https://bbuchsbaum.github.io/eigencore/reference/lanczos.md)
  gains `check_stride`. The default `0L` preserves full-sweep
  convergence checks exactly; a positive stride lets native block
  thick-restart paths, including real Hermitian matrix-free callbacks,
  check and stop within a sweep without additional operator
  applications.

### Performance

- Operator identities and workflow tokens use a native 128-bit
  structural hash over the data buffers instead of hashing
  [`serialize()`](https://rdrr.io/r/base/serialize.html) output, about
  10x faster (dense 1500 x 1500 source: 0.047 s -\> 0.005 s; 4000 x
  4000: 0.54 s -\> 0.04 s). Equal values hash equal (`-0`/`0`, NaN
  payloads), attributes count regardless of order, and digests are the
  same across sessions and platforms. **Identity format change:**
  built-in operator identities, plan tokens and restart-state tokens all
  change value. Plans and restart states now record
  `serialization$hash_format`; ones saved by an earlier version are
  rejected with code `identity_format_changed` and a message asking to
  re-plan, rather than a generic identity mismatch. PSD factors
  ([`psd_factor()`](https://bbuchsbaum.github.io/eigencore/reference/psd_factor.md),
  [`psd_gram_factor()`](https://bbuchsbaum.github.io/eigencore/reference/psd_gram_factor.md),
  …) record the same `serialization$hash_format`; a factor persisted by
  an earlier version fails with an `eigencore_psd_corrupt_state`
  condition of code `identity_format_changed` asking to re-factor,
  instead of a generic integrity-token error. The unused legacy FNV
  entry point `eigencore_stable_raw_hash` is removed.
- Dense matrix operator construction screens finiteness and symmetry in
  one native pass instead of an R-level `all(is.finite())` plus a
  separate symmetry scan (dense `Matrix` classes are no longer screened
  twice).
  [`as_operator()`](https://bbuchsbaum.github.io/eigencore/reference/as_operator.md)
  at n = 4000: 0.17-0.21 s -\> 0.058 s;
  [`plan_solver()`](https://bbuchsbaum.github.io/eigencore/reference/plan_solver.md):
  0.20 s -\> 0.10 s (the rest is the identity hash). Errors and the
  relative symmetry tolerance are unchanged.
- [`compose()`](https://bbuchsbaum.github.io/eigencore/reference/compose.md),
  [`crossprod_operator()`](https://bbuchsbaum.github.io/eigencore/reference/crossprod_operator.md)
  and operator sums no longer form a dense product twice, and they
  materialise a product only when it is cheap and memory-safe: always
  for a product with at most 65,536 entries; a larger dense product only
  when it holds no more entries than its factors (for
  [`crossprod_operator()`](https://bbuchsbaum.github.io/eigencore/reference/crossprod_operator.md),
  no more columns than rows) and costs at most 2^30 multiply-adds; a
  larger sparse product only when a structural nonzero bound stays
  within 4x the factors’ nonzeros and below a quarter of its entries, so
  a sparse product is never densified. Otherwise the result is a lazy
  composition (e.g. a 3000 x 5 times 5 x 3000 dense composition: 0.12 s
  and 69 MB -\> 0.001 s and no stored product).
- Lazy compositions whose operands all have native kernels
  ([`compose()`](https://bbuchsbaum.github.io/eigencore/reference/compose.md),
  [`crossprod_operator()`](https://bbuchsbaum.github.io/eigencore/reference/crossprod_operator.md),
  operator sums and scalar multiples,
  [`scale_rows()`](https://bbuchsbaum.github.io/eigencore/reference/scale_rows.md)/[`scale_cols()`](https://bbuchsbaum.github.io/eigencore/reference/scale_cols.md),
  [`center()`](https://bbuchsbaum.github.io/eigencore/reference/center.md),
  [`adjoint()`](https://bbuchsbaum.github.io/eigencore/reference/adjoint.md),
  over dense, CSC, centered / centered-scaled CSC and diagonal
  operators, nested freely) are compiled into one native
  composed-operator kernel (`metadata$storage == "native_composite"`):
  product chains, weighted sums, rank-one centering terms and adjoints,
  with reused buffers for intermediates. R-level applies are one `.Call`
  instead of nested R closures, and the matrix-free native solvers
  (Golub-Kahan, Arnoldi, block Lanczos) apply the kernel directly
  instead of calling back into R; typed work accounting is unchanged.
  The fused centered CSC operator gets the same treatment.
  `options(eigencore.native_composite = FALSE)` restores the R
  composition. Applying a 50000 x 2000 sparse-plus-scaled-low-rank sum
  is 2-3x faster, and its rank-10
  [`svd_partial()`](https://bbuchsbaum.github.io/eigencore/reference/svd_partial.md)
  went from 3.5 s to 2.8 s (single-threaded). A dense `compose(A, B)` of
  two 1500 x 1500 factors does not speed up: its applies are
  memory-bound `dgemv`s either way. It still plans onto the matrix-free
  Golub-Kahan cycle, which uses about 190 forward/adjoint pairs and runs
  about 3.5x slower than the implicit Gram route used for the explicit
  product. Closing that gap needs an SVD planner route for composites,
  which is not part of this change.
- R-level dense, complex dense, CSC, diagonal and centered CSC block
  applies no longer allocate a zero `Y` when `beta == 0`; the native
  entry points allocate the output themselves.
- Sparse tridiagonal shift-invert now parses and validates the three
  matrix bands once per solve and reuses that immutable representation
  for planning, shift perturbation, factorization, and certification.
  The native kernel forms and returns only the requested Ritz vectors
  instead of exposing its full Krylov basis to R. On the installed
  `path_laplacian:1000`, `k = 20` release row this reduced cumulative R
  allocation from 3.82 MB to 1.51 MB while retaining a 20/20
  original-coordinate certificate. The G1 gate now uses retained result
  size for its bounded memory envelope and reports `bench::mem_alloc`
  separately as diagnostic evidence, because R allocation counters do
  not observe native C/C++ working heaps in any compared engine.
- New production `auto` route for largest-target partial SVD: a native
  implicit normal-equations (Gram) thick-restart Lanczos that runs on or
  as an operator, without materializing the Gram matrix. It covers dense
  matrices and sparse operators whose smaller side exceeds the
  explicit-Gram caps — regimes that previously fell back to a full
  LAPACK SVD (dense) or a single unrestarted Golub-Kahan sweep (sparse).
  Representative same-machine speedups at `tol = 1e-8` with certificates
  still passing: dense 4000x1000 `k = 10` ~12x, dense 2000x2000 `k = 10`
  ~80x, sparse 20000x5000 `k = 10` and `k = 50` ~2x. Results keep the
  exact two-sided residual certificate in original coordinates, and
  uncertified results still fall back to the native Golub-Kahan path.
- The scalar Golub-Kahan kernel now uses BLAS (dgemv) classical
  Gram-Schmidt reorthogonalization on the sparse CSC, matrix-free, and
  retained-restart paths, matching the dense path; previously these used
  scalar loops.
- The projected Golub-Kahan convergence check now runs `dbdsqr` directly
  on the projected bidiagonal, tracking only the last row of the left
  singular vectors, instead of a dense `dgesvd` with full vectors;
  scratch buffers are reused across checks. The check drops from
  O(iter^3) plus per-check allocations to O(iter^2).
- The scalar Lanczos convergence estimate (used by the shift-invert
  paths) computes eigenvalues with `dsterf` and recovers only the
  selected eigenvectors with `dstevr` instead of a full `dstev`
  decomposition each iteration, with scratch reuse across iterations.
- The CSC sparse matrix-multiply kernel now processes wide blocks in
  cache-friendly chunks of 10 columns instead of a strided generic loop.
- [`as_operator()`](https://bbuchsbaum.github.io/eigencore/reference/as_operator.md)
  no longer forces a full copy of an already-double dense matrix
  (`storage.mode<-` is now conditional), removing an O(m\*n) copy plus
  GC churn from every problem construction — operator construction on a
  2000x2000 input drops from ~52ms to ~6ms.
- The scalar thick-restart Hermitian Lanczos default subspace grows from
  `3k+20` to `max(3k+20, 5k)`: unchanged for small `k`, and at `k = 30`
  on a general sparse operator it cuts operator applications by ~25%.

### Portability

- The package again compiles on R \< 4.4: guarded compatibility typedefs
  for `La_INT`/`La_LGL` and declarations for the complex QZ drivers
  (`zggev`, `zgges`) were added for headers that predate them, and
  `crossprod`/`tcrossprod` are now imported from Matrix so sparse-matrix
  dispatch does not rely on the base generics added in R 4.4.

### Bug fixes

- Generalized result contracts are now consistent across dense pencils,
  QZ, transformed sparse pencils, and GSVD. Every classified result
  exposes a `classification_policy`; GSVD records exact structural-zero
  semantics and documents its length-`n` `Inf`/`NA` value layout. Dense
  general-pencil left vectors now carry an original-coordinate
  adjoint-residual certificate and `W^H B V` diagnostics, and
  [`diagnostics()`](https://bbuchsbaum.github.io/eigencore/reference/diagnostics.md)
  consistently exposes the same `left_vectors` matrix returned by
  [`left_vectors()`](https://bbuchsbaum.github.io/eigencore/reference/left_vectors.md).
- Benchmark/validation timing helpers no longer error on R builds
  without memory profiling (e.g. r-devel Linux fedora, configured
  without `--enable-memory-profiling`).
  [`bench::mark()`](https://bench.r-lib.org/reference/mark.html) memory
  measurement is now requested only when `capabilities("profmem")` is
  `TRUE`; timing still runs otherwise and `mem_alloc` is reported as
  `NA`. Benchmark smoke tests also use
  [`testthat::skip_on_cran()`](https://testthat.r-lib.org/reference/skip.html).
  Backported in 1.0.1 and completed in 1.0.2.

## eigencore 1.0.2

CRAN release: 2026-07-25

- Complete the no-memory-profiling fix from 1.0.1. The CRAN benchmark
  vignette and the installed README benchmark now also request
  [`bench::mark()`](https://bench.r-lib.org/reference/mark.html) memory
  measurements only when `capabilities("profmem")` is true. The
  vignette’s summary tables also report unavailable results instead of
  failing when a benchmark regime has no successful methods.
- Add a regression test that audits every shipped benchmark entry point
  for unconditional `memory = TRUE` and exercises the package timing
  helper on the current R build.

## eigencore 1.0.1

CRAN release: 2026-07-24

- Fix an R CMD check ERROR on R builds without memory profiling (for
  example the r-devel Linux fedora flavors, which are configured without
  `--enable-memory-profiling`). The internal benchmark/validation timing
  helpers passed `memory = TRUE` to
  [`bench::mark()`](https://bench.r-lib.org/reference/mark.html), which
  calls [`utils::Rprofmem()`](https://rdrr.io/r/utils/Rprofmem.html) and
  aborts with “memory profiling is not available on this system” on
  those platforms. Memory measurement is now requested only when
  `capabilities("profmem")` is `TRUE`; elsewhere timing still runs and
  `mem_alloc` is reported as `NA`.
- Benchmark smoke tests now use
  [`testthat::skip_on_cran()`](https://testthat.r-lib.org/reference/skip.html)
  so they are skipped on CRAN as intended (the previous
  `Sys.getenv("CRAN")` guard never fired on the CRAN check farm).

## eigencore 1.0.0

CRAN release: 2026-07-23

First CRAN release.

- [`svd_partial()`](https://bbuchsbaum.github.io/eigencore/reference/svd_partial.md)
  and
  [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)
  compute the top-*k* singular triplets or eigenpairs of large dense,
  sparse (CSC), diagonal, banded/tridiagonal, and matrix-free operators
  through native C++ kernels.
- Every result carries a numerical certificate: residuals for both
  singular relations, a backward-error bound, orthogonality loss, a
  labeled norm bound, and a single `passed` flag. Bounds that can only
  be estimated (for example stochastic norm estimates on centered sparse
  operators) are reported as estimates and never produce an unqualified
  `passed`.
- Operator algebra —
  [`center()`](https://bbuchsbaum.github.io/eigencore/reference/center.md),
  [`scale_cols()`](https://bbuchsbaum.github.io/eigencore/reference/scale_cols.md),
  [`compose()`](https://bbuchsbaum.github.io/eigencore/reference/compose.md),
  [`crossprod_operator()`](https://bbuchsbaum.github.io/eigencore/reference/crossprod_operator.md),
  [`linear_operator()`](https://bbuchsbaum.github.io/eigencore/reference/linear_operator.md)
  — solves centered, scaled, and composed problems without forming dense
  matrices.
- Transparent method selection:
  [`plan_solver()`](https://bbuchsbaum.github.io/eigencore/reference/plan_solver.md)
  reports the chosen kernel before a solve, and `fit$method` names the
  path that actually ran. Problem classes without a production kernel
  carry explicit `reference` labels.
- RSpectra-compatible wrappers
  [`eigs()`](https://bbuchsbaum.github.io/eigencore/reference/eigs.md),
  [`eigs_sym()`](https://bbuchsbaum.github.io/eigencore/reference/eigs_sym.md),
  and
  [`svds()`](https://bbuchsbaum.github.io/eigencore/reference/svds.md)
  accept the same `which` codes and additionally return certificates.
- Benchmarked against ‘RSpectra’, ‘irlba’, and ‘PRIMME’; reproduce with
  `Rscript inst/benchmarks/bench-readme.R`.
- Generalized eigen support:
  [`eig_full()`](https://bbuchsbaum.github.io/eigencore/reference/eig_full.md)
  for dense SPD and general pencils,
  [`generalized_schur()`](https://bbuchsbaum.github.io/eigencore/reference/generalized_schur.md)
  and
  [`generalized_svd()`](https://bbuchsbaum.github.io/eigencore/reference/generalized_svd.md)
  for dense QZ/GSVD, partial sparse general pencils with nonsingular
  diagonal `B` via transformed native Arnoldi, left eigenvectors and
  conditioning diagnostics on supported dense paths, and
  `pencil_norm_scaled` alpha/beta classification. Sparse SPD partial
  paths remain under
  [`eig_partial()`](https://bbuchsbaum.github.io/eigencore/reference/eig_partial.md)
  / LOBPCG / B-orthogonal Lanczos; general sparse QZ and non-diagonal
  sparse `B` are explicit unsupported boundaries. The real dense GSVD
  path currently requires a linked LAPACK that provides the deprecated
  `dggsvd` routine.
- The exported API is stable as of 1.0.0; breaking changes from here
  follow semantic versioning.

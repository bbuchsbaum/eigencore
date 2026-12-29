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

## Repeated eigenvalues

A scalar Lanczos start can miss independent directions for an exactly
repeated root. The ordinary short probe can also miss them when nearby
roots compete for its few starting directions. For a repeated window the
solver can therefore request a second solve in the complement, with as
many starting vectors as requested eigenpairs. That solve can spend most
of its time resolving tightly spaced roots below the cutoff.

On the direct, automatic sparse route the solver first tests whether
**all** those starting vectors decay, together with four from another
random stream. This extra check requires a certified set and a clean
short probe. It uses a fresh QR. A failed inertia count, a direction
already detected by the short probe or a disabled repair budget bypasses
the check. It is available for 8 through 64 requested roots, at least
1,024 rows and at least 16 rows per start. Each block is limited to
$2^{22}$ doubles.

Let $Q$ span the returned vectors, $P=I-QQ^T$ and $C=PAP$. Choose $b$
to be the smallest returned modulus for a magnitude target, the lowest
returned value for a largest-algebraic target, or the negative of the
highest returned value for a smallest-algebraic target. Subtract eight
times the residual margin. Only $10^{-100}\le b\le10^{100}$ is eligible.

The initial block $X_0$ contains the projected Gaussian starts without
normalization. Its Gram eigenvalues must be between $n/4$ and $4n$.
For $\rho^2=3/4$, the polynomial at step $j$ is

$$
X_j = \frac{T_j(C/(\rho b))}{T_j(1/\rho)} X_0,
$$

where $T_j$ is the Chebyshev polynomial of the first kind. Start with
$X_1=CX_0/b$. Each subsequent step uses
$X_j=a_j C X_{j-1}/b+(1-a_j)X_{j-2}$ with $a_2=8/5$ and
$a_j=(1-3a_{j-1}/16)^{-1}$ for $j>2$.

For any eigenvalue of $C$ with modulus at least $b$, the multiplier has
modulus at least one. Thus in exact arithmetic that direction retains at
least its original overlap with the starting block. Components at most
$\rho b$ in magnitude shrink by a factor bounded above by $2\,3^{-j/2}$.
The check requires Frobenius norms at most the square root of machine
epsilon at two successive checks, four steps apart. Either end can
prevent acceptance, even for a one-sided request.

A failure to shrink within 56 steps, growth or stagnation returns to the
full repair. The work record includes every attempted block. The two
norms and step count appear in `certificate$completeness$repeated_probe`.
A pass keeps the original certified vectors and the status `probed`.
Finite precision and the possibility of tiny overlap make this evidence
from a probe. Only an independent eigenvalue count can give the
`inertia_verified` verdict.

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
- [The repeated-root check](../benchmarks/check-sparse-repeats.R) supplies
  exact eigenvectors. It hides up to 26 preferred directions from all
  the original starts and checks ties, close gaps and separated controls
  across three targets and scales from $2^{-250}$ to $2^{250}$.

## Measured cost of checking repeated roots

[Six constructed problems](../benchmarks/eigen-2.0.0-repeats.csv)
compare the solver in `545451c` with the same code plus the
[wide check](../R/completeness_hermitian.R). Each solve requested one
of the three extreme targets, used one thread and forced probe mode.
The original returned sets already contained every requested root.
Each of the 18 baseline solves performed a repair. Each modified solve
passed the extra check. Both versions passed all the independent
set, residual and orthogonality checks.

| Configuration | Geometric mean speedup | Order 32,771 and rank 60 before | After |
|---|---:|---:|---:|
| macOS Accelerate | 22.57× | 65.13 s | 1.51 s |
| macOS OpenBLAS | 29.66× | 118.10 s | 1.85 s |
| Linux arm64 OpenBLAS | 27.44× | 136.00 s | 2.10 s |

These are single paired timings on one Apple silicon computer. They
measure the cost of an unnecessary repair. They do not estimate the
speedup for a missing eigenvalue or for the general sparse workload.

To reproduce the inputs, run the same [spectrum script](../benchmarks/check-sparse-lanczos.R)
with `--rotations` against each installed library. The CSV indexes the
rows by `rotation_case`. For the timed comparison each process ran
case 1 once to warm up. Cases 37, 45 and 50 ran first on the baseline,
then on the modified solver. Cases 41, 48 and 52 ran in the reverse
build order. Only the solve was timed. The input column records the
package digest of the stored matrix slots x, i and p, the rank and
the solve seed, in that order.

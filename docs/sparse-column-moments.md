# Column statistics for sparse matrices on Linux arm64

The CSC operator stores four statistics for each column. They are the
sum, sum of squares, mean and centered sum of squares. For a column of
$m$ rows with at most half its entries stored, the implementation uses
$S = \sum x_i$, $Q = \sum x_i^2$, $M = S/m$ and $C = Q - MS$. The row
count includes implicit zeros. By Cauchy–Schwarz, $MS \le Q/2$, so the
last subtraction loses little accuracy. More heavily occupied columns
keep the calculation around a shifted origin.

On Linux arm64 the usual 113-bit significand of `long double` can make
those four statistics more expensive than solving for several
eigenvectors of a triangular matrix. The [short-column calculation](../src/short_moments.h)
uses doubles and checks whether each answer must round to the same
double as the original calculation. Any uncertain answer sends **all
four statistics** back through the [original loop](../src/native_operators.cpp).

## When the check applies

* The platform is Linux arm64 with binary64 doubles, 113-bit
  `long double`, no excess precision, ordinary arithmetic and rounding
  to nearest. The solver checks the rounding mode once per matrix.
  TwoSum requires the compiler to respect the order of additions and
  subtractions. The shortcut stays off when the compiler advertises
  unsafe reassociation, reciprocal approximations or fast math.
* The column has 1 to 64 stored values and occupies at most half its
  rows. Each stored magnitude lies between $2^{-128}$ and $2^{128}$.
  These restrictions exclude stored zeros, infinities and NaNs. They
  leave the existing handling of extreme scales and overflows intact.

## Why the rounded results agree

Write $B = \max_i |x_i|$ and $u=2^{-53}$. Each use of TwoSum gives two
doubles whose sum is exact. A product rounded once and its fused
multiply-add remainder also give an exact pair. The input range keeps
these operations away from overflow and underflow. For example, inputs
are multiples of $2^{-180}$ and their products are multiples of
$2^{-360}$. Even dividing by up to $2^{31}-1$ rows and forming a
correction to the quotient leaves the nonzero low terms in normal
range.

The code adds the rounding errors of the successive additions to a
second accumulator. For squares it also adds each multiplication error.
The following loose bounds are absolute, including for a sum near zero.

1. For $k \le 64$ terms the high parts of the sums stay below
   $(k+1)B$ and $(k+1)B^2$ in magnitude. Each low contribution is
   bounded by $67u$ times the corresponding scale. At most 65 additions
   along any path accumulate those low contributions. With
   $\gamma_j=ju/(1-ju)$, the error is bounded by
   $64\cdot67u\gamma_{65} < 2^{20}u^2$ times that scale.
2. Renormalize the sum as $s+h$ with $|h|\le 65uB$. Divide $s$ by $m$
   to get $q$. The fused remainder $s-qm$ plus $h$, divided by $m$,
   gives the correction $d$. The two terms before division are each
   bounded by $66uB$. Including the sum error from step 1, $q+d$ is
   within $2^{21}u^2B/m$ of $M$.
3. Subtract the high part of $sq$ from the square sum with TwoSum.
   Combine both low parts, the product remainder, $hq$ and $sd$.
   Here $|q|\le (k+2)B/m$, $|d|\le 134uB/m$, and $m \ge 2k$.
   The omitted $hd$ is at most $65\cdot134u^2 B^2/m$. The absolute
   magnitudes in the low-term additions sum to less than
   $2^{14}u B^2$. Even allowing ten roundings there, the error from
   these additions, the omitted term and the errors carried from
   steps 1 and 2 is below $2^{24}u^2B^2$.

The ordinary calculation uses unit roundoff $2^{-113}$. Applying the
same sum bound to at most 64 terms, one division and the centering
product and subtraction gives less than $2^{18}2^{-113}$ times the
appropriate scale. The scales for $S,Q,M,C$ are respectively
$B,B^2,B/m,B^2$.

For each pair the check adds and subtracts $2^{-72}$ times that scale
from its low part, then adds the high part. This allowance exceeds
both errors together by more than two orders of magnitude, including
rounding when computing the two endpoints. Each low part is below
$2^{14}u$ times its scale, so rounding either perturbation costs less
than $2^{15}u^2$ times the scale. If both endpoints round to the
same double, monotonicity of rounding places the extended result there
too. For the sum alone there is one additional exact test below.
If any result remains uncertain, the original code computes all four.
This argument concerns the returned numbers. The intermediate
operations may set different floating-point exception flags.

## Exact sums at a rounding boundary

Suppose the largest stored magnitude is at most $2^{38}$ times the
smallest. Let $e$ be the base-two exponent of the smallest magnitude
and $h=2^{e-52}$. Each entry is an integer multiple of $h$ with
magnitude below $2^{91}h$. Every exact partial sum of up to 64 entries
fits in 97 bits, so the binary128 loop accumulates it exactly.

In the compensated loop, rounding a multiple of $h$ to binary64 still
gives a multiple of $h$. Larger magnitudes have spacing at least $h$,
and smaller ones are exactly representable on this grid. The high
sums, including the next term before rounding, stay below $2^{98}h$
by the 65-term bound above. Each TwoSum error is therefore a multiple
of $h$ smaller than $2^{45}h$ in magnitude. Even their absolute sum
is below $2^{51}h$, so summing the errors in binary64 is exact too.
Adding the two accumulators once gives the same rounded sum as a
single conversion from binary128, including an exact halfway case.
The interval tests for the other three statistics still apply.

## Computing the Frobenius norm

The [CSC operator](../R/operator.R) takes the square root of the sum
of the rounded column squares. When R uses 113-bit extended arithmetic
and the platform checks above pass, the sum can use chunks of 64.
The input contains at most $2^{16}$ nonnegative doubles. Each nonzero
term lies between $2^{-400}$ and $2^{400}$, and none is smaller than
$2^{-38}$ times the largest. Zeros contribute nothing. If any check
fails, R computes the full sum as before.

For a nonzero maximum in $[2^e, 2^{e+1})$, each input is a multiple
of $h = 2^{e-90}$. Even the entire sum is below $2^{107}h$, so both
R's sequential binary128 sum and a sum of exact chunks in binary128
are exact. Within each chunk the same argument as for the column sum
above applies. TwoSum accumulates the high parts and a second double
collects the low parts exactly. Adding these parts in binary128 and
rounding only the final total gives the same result as R.

## Checking sparse row order

For a square matrix with at least 256 stored entries the [symmetry
test](../src/native_operators.cpp) counts adjacent pairs for which the
row index stays the same or falls. Only the boundary between two
nonempty columns can contain such a pair. Subtracting these boundaries
once each gives the number of violations, even across a run of empty
columns. A separate scan finds the largest absolute entry in groups
of eight and includes any remaining tail. An invalid order or a
nonfinite value sends the input through the original column loop to
preserve the order of diagnostics. Row bounds and column pointers
are always checked first.

## Checking the calculation

From the repository root on Linux arm64, run the [standalone comparison](../benchmarks/check-short-moments.cpp).

```sh
c++ -std=c++17 -O2 benchmarks/check-short-moments.cpp -o check
./check
```

The program compares each retained result bit for bit with the extended
calculation. It covers rounding ties, cancellation, directed rounding,
mixed signs, extreme exponents, nearly constant columns and row counts
up to the integer limit. It also compares totals with up to 65,536
columns and checks the exponent boundary. On other platforms it checks that the shortcut
is disabled. The [R tests](../tests/testthat/test-sparse-moments.R)
compare the operator’s statistics with explicit dense columns.

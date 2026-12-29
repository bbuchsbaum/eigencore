# Counting one extreme eigenvalue from a few residuals

For an exactly symmetric real matrix, eigencore can sometimes verify the
leading vector without factoring the matrix. This helps when a few
eigenvalues account for most of the squared Frobenius norm. A rapidly
decaying spectrum is one example. The check applies to the automatic
dense search for one largest, smallest or largest-magnitude eigenpair.

## The count

Let $c$ be the mean of the diagonal and let $F$ bound the centered norm.
For a real symmetric $A$,

$$
\sum_j (\lambda_j-c)^2 = \|A-cI\|_F^2 \le F^2.
$$

For any real $u \ne 0$, set $r = Au - t u$. There is an eigenvalue in
$[t-\rho,t+\rho]$ whenever $\rho \ge \|r\|_2/\|u\|_2$. To see this,
expand $u$ in an orthonormal eigenbasis. The squared residual divided
by $\|u\|_2^2$ is a weighted mean of the squared distances from $t$ to
the eigenvalues, so the smallest distance cannot exceed the bound.

Write $f(t)$ for the preference used in the count. It is $-t$ for
largest, $t$ for smallest and $-|t|$ for largest magnitude. A smaller
value of $f$ is preferable. For the returned value $\theta$ and residual
radius $\rho$, set $T = f(\theta) + \rho + m$ with a positive margin
$m$. At least one eigenvalue satisfies $f(\lambda) < T$ because each
preference function has Lipschitz constant one. Its distance from $c$
is at least $a = |\theta-c|-\rho$.

Suppose a second eigenvalue, counting multiplicity, also satisfied that
inequality. Its distance from $c$ would be at least $b$ as given below.

| Request | Counted tail | Lower bound $b$ |
|---|---|---|
| Largest | $\lambda > -T$ | $-T-c$ |
| Smallest | $\lambda < T$ | $c-T$ |
| Largest magnitude | $\lvert\lambda\rvert > -T$ | $-T-\lvert c\rvert$ |

The original check succeeds if $a$ and $b$ are positive and
$\sqrt{a^2+b^2} > 1.01 F$. A second eigenvalue would exceed the available
squared norm.

If that test falls short, an additional vector can still help. For each
auxiliary Rayleigh quotient $t_i$ and residual radius $r_i$, require the
closed intervals $[t_i-r_i,t_i+r_i]$ to be pairwise disjoint. Also require
$f(t_i)-r_i > T$ and $d_i = |t_i-c|-r_i > 0$. These intervals each
contain a different eigenvalue outside the counted tail. In particular,
a root at the opposite end cannot be used as an interior root when its
magnitude competes with the requested value. The test then succeeds if

$$
\sqrt{a^2+b^2+\sum_i d_i^2} > 1.01 F.
$$

The count is exactly one. The argument uses neither the order of the
interior roots nor orthogonality between the auxiliary vectors. Overlapping
intervals, even if they only touch, cannot be counted separately.

## When to measure the additional vectors

[The scalar Lanczos search](../src/lanczos_edge.h) considers up to eight
interior directions. It usually checks the projection at steps 10 and
14 or at an earlier breakdown. If narrower intervals could close the
gap, it can check every four steps through step 26 within the iteration
limit. See [when to extend the search](dense-edge-search.md#counting-other-roots-before-factoring).

The projected values only schedule work. The solver measures each
auxiliary Rayleigh quotient and residual on the original double matrix,
including after a packed single-precision search. Each such product
contributes to `edge_trial$residual_checks` and the operator work totals.

[The final check](../R/completeness_inertia.R) uses the actual returned
pair and the measured auxiliary residuals. The vector norms exceed
one half. The radius for each interval is twice its residual norm plus
$64 n\epsilon\|A\|_F$ for double arithmetic. The margin is at least
the returned pair's radius. The [centered norm calculation](../R/reference_lanczos.R)
also allows for cancellation when the matrix is nearly scalar.

When the check needs the extra intervals, the certificate records their
centers, radii and contributions in `completeness$interior`. A rejected
trial supplies no such evidence. If the count cannot be established,
the ordinary factorization or complement check still applies. A numerical
probe can miss a root. The [regression tests](../tests/testthat/test-lanczos-edge.R)
cover both signs, exact ties, overlapping intervals, changes of scale,
the final residual and product counts.

# The original short-gap statistic with all cofactors below the square-root level

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Checks** [Rational bounds](../../scripts/window_bounds_20261219.py)

Use the assumptions of [short gaps](chatgpt-2026-12-19-short-gaps.md) and its
exact $A_4$ normalization, including $H_4=8\rho L^2$, $\rho=\varphi(N)/N$.
Write $A_4^{\le y}$ for the restriction to $P^{.00001}\le d\le P^y$
coprime to $N$. Set $y=.499$. Using also [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md),
we obtain the following strict lower bounds for all sufficiently large $P$.
They apply to the original internally deficient set $C$ and thus also to the full index set $I$.

| Range of $K$ | Lower bound for $A_4^{\le .499}(C)$ |
|---|---:|
| $[5/3,1.67]$ | .357 |
| $[5/3,1.675]$ | .330 |
| $[5/3,1.68]$ | .300 |

Each contributing row has exactly two distinct prime factors above $\sqrt P$,
since the remaining factor is below $\sqrt P$. In this normalization the
geometric comparison, with $g$ defined in [exact gcd](chatgpt-2026-12-19-gcd-energy.md), $4\int_{K-y}^K g(v)^2\,dv$ is below $.273$ throughout
the table. This integral omits local arithmetic factors and is not asserted
to predict the true mean.

## The cost of every excluded large cofactor

Use $R=K-.94$, $B(K)=.20506+.97(K-5/3)$ and the weight
$\omega_K(v)=\max(v-.94,R/3)$ from §1 of the short-gap note.
If $d>P^y$ then $v_d=K-\log_P d<K-y$, and $\omega_K(v_d)=R/3$
since $y>2R/3$. Moreover the two factor exponents $u<v$ satisfy
$u+v\le K-y=:z$ because the row is $N-i<N$.

Put $c=(3-K)/2$. On this triangle $u\le z/2\le.5905<c$.
The hybrid bound with multiplier $2/(c-u)$ holds for $v<K-1$.
For $v>K-1$ the first hybrid region gives an upper bound at least as strong
because $1-K/2\ge c-u$. The extension to this triangle follows by
continuous upper approximation, trimming near $u=1/2$ and $v=K-1$
by Brun–Titchmarsh and the bounded number of partners. Use the overlapping
ordered boxes described in the hybrid note at the diagonal. The upper bound
$v\le z-1/2\le.681$ keeps these cutoffs away from the terminal range.
The same proof applies along any sequence $K\to K_*$ in this compact interval
by first enlarging the triangle slightly and trimming at the limiting boundary.

The lost score in (3) of the short-gap note, after normalization by $M$, is
therefore at most $E(K)+o(1)$ with
$$
 E(K)=\frac{2R}{3}\int_{1/2}^{z/2}
       \frac{\log((z-u)/u)}{u(c-u)}\,du .
$$
The function $E$ is convex on the full range. Indeed one may integrate up
to $.5905$ using the positive part of the logarithm. Where that logarithm
is positive, the second derivative in $K$ of $\log((z-u)/u)/(c-u)$ equals
$$
 \frac1{c-u}\left(
 -\frac1{(z-u)^2}+\frac1{(z-u)(c-u)}
 +\frac{\log((z-u)/u)}{2(c-u)^2}\right)\ge0
$$
since $z\ge c$. Taking the positive part preserves convexity here, with
the derivative increasing at the join. Multiplication by the positive
increasing affine function $R$ preserves convexity for this increasing
nonnegative integrand. Hence $B-E$ is bounded below by its smaller endpoint
value on every line of the table.

## Localizing the sliding-window argument

Repeat (5) of the short-gap note with this first moment and only the retained
cofactors. The harmonic sums of the constant and first two weight powers
are bounded by $y+o(1)$, $J_y+o(1)$ and $D_y+o(1)$, where
$$
 J_y=\int_0^y\max(R-x,R/3)\,dx=2R^2/9+yR/3,\qquad
 D_y=20R^3/81+yR^2/9 .
$$
This gives
$$
 A_4^{\le y}(C)\ge
 \frac4{D_y}\left(B(K)-E(K)-J_y/16\right)_+^2-y/64-o(1).
$$
The rational checker `window_bounds_20261219.py` evaluates $B-E$ at the two endpoints
and uses $J_y,D_y$ at the right endpoint. For the upper sums for $E$ use
the left endpoint of each mesh interval for the logarithm and the right
endpoint for $1/(u(c-u))$, increasing since $u>c/2$.
The lower bounds before the vanishing errors exceed $.35722$, $.33022$ and
$.30082$ respectively. For the geometric integral, $g(K)<g(K-y)$ at $K=5/3$
and the left side decreases while the right side increases on the range.
An upper sum at $5/3$ thus suffices for the stated comparison.

An upper bound on the truncated score below the displayed thresholds at
a prescribed height would contradict restricted support. Even though each
$d$ is below the Bombieri–Vinogradov cutoff, the restrictions on the two
complementary products and the common short shift remain to be estimated.

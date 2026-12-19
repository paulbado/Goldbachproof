# A sector with two large primes and a cofactor below the square-root level

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Checks** [Rational bounds](../../scripts/window_bounds_20261219.py)

Assume the restricted support of [paired rows](chatgpt-2026-12-19-paired-rows.md).
Write $L=\log P$, $M=P/L$, $K=\log_P N$ and let $C$ be that note's final family.
We use the single-factor profiles of [factorable shift](chatgpt-2026-12-19-factorable-shift.md)
and [collisions](chatgpt-2026-12-19-collisions.md), §3, and both regions of
[hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md).
The constants use the rational check in `window_bounds_20261219.py`.

For each applicable line of the table and all sufficiently large $P$, more than
$\delta M$ **different indices** $i\in C$ have
$$
 N-i=dqr,\qquad P^{.00001}\le d\le P^{.499},\qquad
 P^{.500001}<q<r\le P^{.999998},\qquad r>P^b,
$$
where $q,r$ are primes.

| Range of $K$ | $b$ | $\delta$ |
|---|---:|---:|
| $[5/3,1.68]$ | .681 | .0015 |
| $[5/3,1.67]$ | .675 | .016 |
| $[5/3,1.67]$ | .671 | .025 |

These rows have exactly two primes above $\sqrt P$. At least one is strictly inside
the first hybrid region, $\log_P r>K-1+.00099$.
The cofactor falls below every level $\sqrt P/L^B$ for fixed $B$ and large $P$.
That fact alone gives no asymptotic formula for the quotient being a product of two primes.

## Charging only the complementary sector

Let $a=.96$, $s=a/2=.48$, $z=1.164$, and use $t=\log_P p$ for a prime factor.
For $1/2<t\le b$ put
$$
 f(t)=(t-s)\mathbf1_{t\ge.55},\qquad p_0(t)=(t-s)\mathbf1_{t<.55}.
$$
For $1/2<u<v\le b$ let $p_{uv}=p_0(u)+p_0(v)$ and put
$$
 W_K(u,v)=\max\left\{p_{uv},\ \frac{p_{uv}}2+
             \frac{s(z-u-v)_+}{3z-2K}\right\}.
$$
The denominator is positive throughout the ranges of the table.

On every row let $A$ be the distinct prime factors above $\sqrt P$, and consider
the score $\sum_{p\in A}\min(t_p,a)-a$. Nonpositive scores need no charge.
For $|A|=2$ with both exponents at most $b$, the two values of $f$ and the
pair charge $W_K$ cover the score. For $|A|=3$ all exponents are below
$K-1<b$. Summing the second branch of $W_K$ over the three pairs pays
$\sum p_0(t)$ and at least $s$ more, because
$$
 \sum_{\{u,v\}}(z-u-v)_+\ge3z-2\sum_{p\in A}t_p\ge3z-2K .
$$
This is precisely the extra charge required after subtracting $s$ three times.
All remaining positive-score rows have exactly two large factors and the larger
one exceeds $P^b$. Bound each of those scores simply by $K-a$.

Over all deficient rows the normalized sum of scores is at least
$$
 K-1/2-a-H(K)-o(1),\qquad
 H(K)=\int_a^1\frac{16(t-a)}{t(5-K-2t)}dt .
$$
Use the lower bound on the large-prime log mass from §2 of the paired-row note
and (6a) of the collision note for the tail.
Rows with at most one large prime have nonpositive score. Restricting to $C$
therefore loses at most $.000085+o(1)$ by the row counts in §3 of the paired-row note,
since the score is bounded above by $.72$.

The normalized cost of the single charges on $C$ is at most $J(K)+o(1)$, where
$$
 J(K)=\int_{.55}^{.60}\frac{8(t-s)}{t(6-7t)}dt
       +\int_{.60}^b\frac{28(t-s)}{t(14-K-10t)}dt .
$$
These are the two profiles used in §2 of the factorable-shift note.
The pair cost is at most $U(K)+o(1)$, where
$$
 U(K)=\iint_{1/2<u<v<b}
   \frac{2W_K(u,v)}{((3-K)/2-u)uv}\,du\,dv.                         \tag{1}
$$
The integrand is set to zero for $u\ge z/2=.582$, since both terms of $W_K$
vanish there. Indeed when $v<K-1$ the second hybrid estimate applies since
$u<.582<(3-K)/2$. When $v>K-1$ the first estimate is at least as strong, since
$1-K/2\ge(3-K)/2-u$. The needed compact approximation is uniform along any
sequence $K\to K_*$ in the indicated range. Strip off small neighborhoods of
$u=1/2$, $v=K_*-1$, both cuts at $.55$ and the upper endpoint $b$ using
Brun–Titchmarsh and boundedly many partners per row. The diagonal is handled
by the ordered-box version in the scope paragraph of the hybrid note.
There is a fixed gap from $u+v=K$. Shrink the neighborhoods after taking the limit.
This argument also handles the changes of $W_K$ through convergence to $W_{K_*}$.

Each scored row with $r>P^b$ automatically satisfies
$d<P^{K-b-.500001}\le P^{.499}$. At most $(.000041+o(1))M$ of them have
$d<P^{.00001}$ by (1) of [small parts](chatgpt-2026-12-19-cofactor-cdf.md),
since $d$ is their whole small part. Thus the number left divided by $M$ is at least
$$
 \frac{K-1/2-a-H(K)-J(K)-U(K)-.000085}{K-a}-.000041-o(1).
$$

## Verification on the whole interval

At fixed $b$, the gain $K-1/2-a-H-J-U$ is concave in $K$.
Indeed each cost is convex. In (1) the reciprocal factor and the second
branch of $W_K$ are nonnegative increasing convex functions of $K$.
The product has the same properties, as does the maximum with the first branch
multiplied by the reciprocal factor. It suffices to check the two endpoints.
In table order the rational lower bounds for the gain are $.00125$, $.0119$, $.0181$.
Using $K-a\le .72,.71,.71$ respectively proves the three conclusions.

The function `sector` of the checker uses a mesh of width $1/12000$.
All cut points align with that mesh. Bound the one-dimensional integrands
by their right endpoints. For each pair box use the upper endpoints in $p_0$
on its active piece and in the reciprocal of $(3-K)/2-u$, and the lower
endpoints for $1/(uv)$ and $(z-u-v)_+$. A diagonal box has half the area.
All upper contributions are rounded upwards in units of $10^{-16}$.
No numerical integration library is used.

## A common short shift entirely inside this sector

Put $\rho=\varphi(N)/N$ and $H=\rho L^2/\delta$.
Order the products $qr$ at each of these cofactors $d$ in their actual window.
All but at most $1+P/(dH)$ of the consecutive gaps, counting the unit loss
from the number of rows, are at most $H$. Summing the losses over $d$
costs at most $(.499\delta+o(1))M$ by the coprime harmonic sum in §1 of
[short gaps](chatgpt-2026-12-19-short-gaps.md), since $d$ is coprime to $N$
by repetition inside $C$. Each index is now counted at only one cofactor.
Alternating edges along paths leaves more than $.25\delta M$ disjoint pairs.
The shifts are even and $H\le L^2/(2\delta)$, so some common even shift
$h\le H$ works on more than $\delta^2 P/L^3$ disjoint index pairs.
All four quotient primes within each such pair are distinct because
$h<\sqrt P$. Both products have their larger prime above $P^b$.

This forces simultaneous occurrence of the stated configurations. Their exclusion
would require an additional estimate. In particular no excess above the ordinary
sector density is asserted by the numerical lower bounds here.

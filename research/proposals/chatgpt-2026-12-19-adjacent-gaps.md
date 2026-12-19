# A bounded test using consecutive pairs of deficient rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions and unconditional comparisons for review. An individual exceptional height is not excluded.
- **Checks** [Rational bounds](../../scripts/adjacent_gaps_20261219.py)
- **Inputs** [Logarithmic triple charge](chatgpt-2026-12-19-triple-charge.md), [small-part distribution](chatgpt-2026-12-19-cofactor-cdf.md), [paired rows](chatgpt-2026-12-19-paired-rows.md) and, for ordinary heights only, [pair mean square](chatgpt-2026-12-19-pair-mean.md).

## 1. Test and bounds

Let $N$ be even, $5/3\le K=\log_P N\le1.68$, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$. Put
$$
 a=.954,\quad y=.499,\quad \epsilon_0=.00001,\quad R=K-a,\quad
 x_d=\log_P d,\quad v_d=R-x_d .
$$
Use $P^{\epsilon_0}\le d\le P^y$ with $(d,N)=1$. At each $d$, list in increasing order the products $m_1,\ldots,m_{B_d}$ of two distinct primes in $(\sqrt P,P]$ for which $N-dm_j$ is in a specified set $U$ of odd prime indices up to $P$. Write $I$ for the full set. Define
$$
 G_\sigma(U)=\frac1M\sum_d v_d\sum_{1\le j<B_d}
       \left(1-\frac{m_{j+1}-m_j}{\sigma\rho L^2}\right)_+ .
$$
Only consecutive entries count. A list of length $k$ contributes at most $(k-1)_+v_d/M$. Each row belongs to at most one list since $d<\sqrt P$ is the entire small part of that row. Thus this statistic cannot grow quadratically with list length. It is increasing under inclusion of $U$, since inserting an entry between two others replaces their gap by two smaller gaps.

For sufficiently large $P$, an even height with **restricted support** must satisfy the following, with $C$ the single internally deficient family of the paired-rows note.

| $\sigma$ | Necessary lower bound on $G_\sigma(C)$ | Disjoint pairs in $C$ with quotient gap below $\sigma\rho L^2$ |
|---:|---:|---:|
| 8 | $>.1277$ | $>.091M$ |
| 36 | $>.1502$ | $>.108M$ |

Each edge has exact row gcd $d$ and four distinct quotient primes. The two matchings need not be the same. For $\sigma=8$ there are at most $2L^2$ positive even shifts, so one shift works on more than $.0455P/L^3$ disjoint pairs.

At **every** height, without any support assumption, $G_\sigma(I)<.4422$ for every $\sigma>0$. Outside a set of size $O(X^{1-c})$ on a dyadic interval $[X,2X]$ for fixed $P$ and some $c>0$, $G_\sigma(I)<.088$ and even a matching with **no gap restriction** within these lists has size $<.0909 M$. These last estimates are simultaneous in $\sigma$ and throughout the intersection with the specified band.

Consequently a sufficient open estimate is $G_{36}(I)\le.150+o(1)$, or $G_8(I)\le.127+o(1)$. The comparison with typical heights separates the hypotheses for these tests. The universal upper bound leaves a gap. These numbers are in the units of the consecutive test, which differs from the all-pairs score $A/C_N$.

## 2. A lower bound without counting all pairs

Use the Weil profile of the triple-charge note with $w=1$ in its fixed-progression estimate. Its first moment, now restricted to $C$, gives
$$
 \frac1M\sum_d v_d B_d\ge B(K)-o(1)
$$
with $B(K)$ from §3 there using the loss $.000135$. Indeed the row score is at most $K-a<1$ on the deleted rows, so the deletion allowance $.000085$ in [short hybrid](chatgpt-2026-12-19-short-hybrid.md) §1 still suffices. For $d<P^{\epsilon_0}$ the small-part sieve costs less than $.000045$ asymptotically. Only rows with at least two large primes have positive score. The estimate uses ordinary absolute completion for single large factors.

The consecutive gaps on any one list have sum at most $P/d$. Its inner sum in $G_\sigma$ is therefore at least $B_d-1-P/(d\sigma\rho L^2)$. The individual unit losses cost $O(P^y/M)$. By the coprime harmonic estimate of the small-part note, enlarging the penalty integral down to zero gives
$$
 G_\sigma(C)\ge B(K)-J/\sigma-o(1),\qquad J=Ry-y^2/2.            \tag{1}
$$
This is concave in $K$ by the endpoint reduction in the triple-charge note.

Let $m$ be the number of positive-weight consecutive edges. Charge their weights to their distinct starting indices. For $0<t<y$, $v_d\le R-t+(t-x_d)_+$. Integrating the small-part distribution bound (1) in the small-part note over $[0,t]$ gives
$$
 G_\sigma(C)\le (R-t)m/M+2t+(1-2t)\log(1-2t)+o(1).
$$
These edges form vertex-disjoint paths, including subpaths of longer lists. Taking alternating edges starting with the first on each path gives a matching of size at least $m/2$. Each positive gap is less than $\sqrt P$ for large $P$ at fixed $\sigma$, so the two products are coprime. This proves the assertions about the gcd and the quotient primes.

Take $t=.044$ for $\sigma=8$ and $.052$ for $\sigma=36$. For a claimed matching fraction $c_0$, subtract $2c_0(R-t)+2t+(1-2t)\log(1-2t)$ from the right side of (1). The result remains concave. The linked rational checker proves strict positivity at both endpoints, including the smaller margin at $K=1.68$ for $\sigma=8$.

## 3. A quadratic upper bound for every height

For each prime index $i$ let $X_i$ be the sum of the logarithms to base $P$ over distinct primes $\le P^{1/2-\eta}$ dividing $N-i$, and $Z_i$ the corresponding sum through $P^{1/4-\eta}$. Here $\eta>0$ is fixed and small. Then $0\le Z_i\le X_i\le1.68$ and on a listed row $X_i\le x_d$. Charging the consecutive edges to their starting indices gives
$$
 G_\sigma(I)\le\frac1M\sum_{i\in I}(.726-X_i)_+ .
$$
Bombieri–Vinogradov on primes and on products of two distinct primes, followed by Mertens, gives the limiting means in units $M$ of $X_i,Z_i,Z_i^2$ as $1/2,1/4,3/32$ respectively, taking $P\to\infty$ and then $\eta\downarrow0$. The diagonal for $Z_i^2$ contributes $\int_0^{1/4} t\,dt=1/32$ and the distinct pairs contribute $1/16$. Prime divisors of $N$ affect only the exceptional indices $i\mid N$ and their total harmonic log mass tends to zero uniformly, by splitting at $\log^2 P$.

For $0\le z\le x\le1.68$ we have the elementary majorant
$$
 (.726-x)_+\le .74635-.98968z+.861z^2-.27496x .
$$
To compare with zero use $x=1.68$ on the right. To compare with $.726-x$, subtract it and use $x=z$. Both quadratics have negative discriminant and positive leading coefficient. Averaging gives the upper constant $.44216875$, proving the strict bound. The proof also applies to the weighted first moment of the same lists.

## 4. Ordinary heights

For fixed $P$, fix a dyadic interval meeting the band, and take $k$ to be $\log_P X$ clipped to $[5/3,1.68]$. Then $K=k+O(1/L)$. Each counted row has $s=qr=(N-i)/d$ with
$$
 k-y-O(1/L)\le\log_P s\le k-\epsilon_0+O(1/L),\qquad v_d\le\log_P s-a+o(1).
$$
In the pair mean square (3) use the enlarged strip with fixed endpoints for that dyad, with the $O(1/L)$ enlargement chosen to include every counted row. It satisfies $P<s\le X/P^{\epsilon_0/2}$ for sufficiently large $P$. Use coefficients $1$ and $\log_P s-a$ respectively, zero outside the strip. Chebyshev and the reciprocal prime measure then bound the row count divided by $M$ and the weighted first moment, outside the stated exception, by the following integrals plus an arbitrarily small fixed positive error:
$$
 \int_{k-y}^{k-\epsilon_0}g(v)\,dv,\qquad
 \int_{k-y}^{k-\epsilon_0}(v-a)g(v)\,dv ,
$$
where $g(v)=\log(2v-1)/v$ up to $3/2$ and $-\log(v-1)/v$ thereafter. The first integral decreases with $k$, by the endpoint values and monotonicity on the two sides of $3/2$. Enlarge the second interval to $[5/3-y,1.68-\epsilon_0]$. The checker bounds half the first integral by $.090861$ and the enlarged second by $.087044$. This proves the ordinary-height assertions. The exceptional set still permits isolated counterexamples.

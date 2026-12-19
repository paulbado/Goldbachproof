# Short gaps between two products of large primes at a common cofactor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 4668344725ef03131055ee1bc441953a4673188b on the review branch
- **Task ID** Issue #1, Wall II, collective deficits and first failure
- **Status** Proposed necessary condition for independent review. No uniform upper bound is claimed.
- **Inputs** The pointwise first moment in the [exact gcd test](chatgpt-2026-12-19-gcd-energy.md), including its stated dependencies. The localization below uses elementary counting. It does not use a mean square over heights.
- **Checks** [Rational bounds and two finite counts](../../scripts/short_gaps_20261219.py)

## A short-shift target

Let $N$ be even, $P$ large, $5/3\le K=\log_P N\le2$, $L=\log P$, $M=P/L$, and $\rho=\varphi(N)/N\le1/2$. Take $I$ to be the odd prime indices up to $P$. Suppose all the prime factors of every $N-i$, $i\in I$, are at most $P$. Let $C$ be the internally deficient family of the [paired-row note](chatgpt-2026-12-19-paired-rows.md). Write
$$
 \mathcal B=\{qr:\sqrt P<q<r\le P,\ q,r\ {\rm prime}\},
 \qquad \mathcal D=\{d\in\mathbb N:P^{.00001}\le d\le P^{.999998},\ (d,N)=1\}.
$$

**Short matching.** There are more than $.0131 M$ disjoint unordered pairs of indices from $C$ satisfying
$$
 N-i=dm,\qquad N-j=d(m+h),\qquad
 d\in\mathcal D,\qquad m,m+h\in\mathcal B,\qquad
 0<h\le1.5\rho L^2\le .75 L^2 . \tag{1}
$$
All four displayed prime factors of the two products are distinct within each pair. The integer $h$ is even and $d=\gcd(N-i,N-j)$. One **common** positive even shift $h$ works for more than $.0349P/L^3$ disjoint pairs. The disjointness concerns prime indices. Prime factors may recur across pairs.

**Weighted test.** For $U\subseteq I$, a positive constant $c$, and $H_c=2c\rho L^2$, put
$$
 A_c(U)=\frac1M\sum_{d\in\mathcal D}
 \sum_{\substack{0<h<H_c\\2\mid h}}\left(1-\frac{h}{H_c}\right)
 \sum_{\substack{m,m+h\in\mathcal B\\N-dm,\ N-d(m+h)\in U}}1 .
$$
The sums count each qualifying unordered pair once. We obtain simultaneously
$$
                    A_1(C)>.095,\qquad A_2(C)>.411,\qquad A_4(C)>1.041 . \tag{2}
$$
The same inequalities hold on $I$. In particular an upper bound $A_4(I)\le1.04+o(1)$ at all relevant heights would give a contradiction. There are at most $2L^2$ positive even shifts in this test. The price of this reduction is a joint condition on two primes and two products of primes. No estimate for the original kernel with multiplier $2.27$ is assumed or deduced.

## 1. The first moment and the measure on cofactors

For $d\in\mathcal D$ let $B_d$ count indices $i\in C$ with $(N-i)/d\in\mathcal B$. Put
$$
 R=K-.94,\qquad v_d=K-\log_P d,\qquad
 \omega(v)=\max(v-.94,R/3),\qquad
 \mu_d=\frac{1}{\rho dL},\qquad x_d=\frac{\rho d L^2}{P} B_d .
$$
Restrict subsequent sums to $d\le P^{K-1}$, which holds for every nonempty class because $m>P$. Put
$$
 B(K)=.20506+.97(K-5/3).
$$
By section 1 of the exact gcd test, after the lower cutoff but **before** the upper cutoff of that note,
$$
 \sum_d\mu_d x_d\omega(v_d)
 =\frac1M\sum_d B_d\omega(v_d)\ge B(K)-o(1). \tag{3}
$$
There is no loss at our upper cutoff. Each pair in $C$ has factors larger than $P^{.500001}$, so $d\le P^{K-1.000002}\le P^{.999998}$. This is the reason for allowing a wider cofactor range here than in the exact gcd test. The same row may have three different cofactors. We have changed the measure without changing its product with the normalized counts. There is no factor involving the singular series in (1) or (2).

The elementary coprime harmonic sum in the proof of (4) of [the cofactor CDF note](chatgpt-2026-12-19-cofactor-cdf.md) has error $O((1+\log L)^2)$ before division by $\rho L$, and $1/\rho\ll1+\log L$. Thus the following upper bounds follow by partial summation and enlargement to $1\le v\le K$:
$$
 \begin{aligned}
 \sum_d\mu_d&\le K-1+o(1),\\
 \sum_d\mu_d\omega(v_d)&\le J+o(1),&
 J&=\int_1^K\omega(v)\,dv=\frac59R^2-.02R,\\
 \sum_d\mu_d\omega(v_d)^2&\le D+o(1),&
 D&=\int_1^K\omega(v)^2\,dv=\frac{29}{81}R^3-\frac{.06}9R^2 .
 \end{aligned} \tag{4}
$$
The break in both integrals is at $.94+R/3$.

## 2. Consecutive gaps

At fixed $d$ order the $B_d$ distinct products $m$ increasingly. They belong to an interval of length at most $P/d$. For $H=1.5\rho L^2$ the number $E_d$ of consecutive gaps at most $H$ is at least $B_d-1-P/(dH)$. A nonzero gap this short is less than $\sqrt P$ and therefore cannot be divisible by any of the prime factors in the products. Consequently the products are coprime and the common divisor $d$ is exact. This also proves uniqueness and exactness for (2) with any fixed $c$ when $P$ is sufficiently large. Parity follows because the products are odd.

Give each such edge the weight $\omega(v_d)$ and direct it from the lower index to the higher. By (3) and (4) the weight $W$ of the edges satisfies
$$
 W/M=\frac1M\sum_d \omega(v_d) E_d\ge B(K)-J/1.5-o(1).
$$
Indeed the unit losses cost $O(P^{.999998}/M)=o(1)$. The weight leaving any vertex and the weight entering it are each at most $T+o(1)$, where
$$
                      T=\max(R,3R-1.5).
$$
To see this, each list at fixed $d$ has at most one edge in each direction at the vertex. A row with two large factors supplies at most one list and weight at most $R$. On a triple each cofactor contains the unused large prime and so exceeds $\sqrt P$. Thus the sum of the at most three weights is at most $3\max(R-.5,R/3)=T$.

Split each vertex into a source and target to make a bipartite graph. A minimum vertex cover has size at least $W/(T+o(1))$. The same holds for a maximum matching by the bipartite matching theorem. For completeness, from the unmatched sources of a maximum matching follow unmatched edges forwards and matched edges backwards. No unmatched target is reached, since that would augment the matching. The unreached sources and the reached targets cover every edge, with exactly one endpoint per matched edge and no other vertices. This proves the size assertion.

After identifying the two copies of each index, the matching gives indegree and outdegree at most one. The strict increase of indices rules out cycles. Alternating edges on each path now gives a matching in the original graph of size at least
$$
                 M\left(\frac{B(K)-J/1.5}{2T}-o(1)\right)>.0131M.
$$
There are at most $.375L^2$ positive even shifts available, proving the common-shift claim.

## 3. Sliding intervals with the diagonal removed

At fixed $d$, let $F_d(t)$ count the products from section 2 in $(t,t+H_c]$. Its integral over real $t$ is $H_c B_d$ and its support has measure at most $P/d+H_c$. Each distinct pair at distance $h$ contributes twice the overlap $(H_c-h)_+$ to the integral of its square. Cauchy–Schwarz therefore gives
$$
 2M A_c(C)=\sum_d\left(\frac1{H_c}\int F_d(t)^2\,dt-B_d\right)
 \ge\sum_d\left(\frac{H_c d B_d^2}{P+dH_c}-B_d\right).
$$
The diagonal is retained in the subtraction even at logarithmic scales. Replacing $P+dH_c$ by $P$ costs $o(M)$ in total since $dH_c/P\ll P^{-.000002}L^2$, $B_d\le 1+P/d$, and $\sum_d B_d\le3|I|$. Hence
$$
 A_c(C)\ge c\sum_d\mu_d\left(x_d-\frac1{4c}\right)^2
                -\frac1{16c}\sum_d\mu_d-o(1)
 \ge\frac{c}{D}\left(B(K)-\frac{J}{4c}\right)_+^2
                -\frac{K-1}{16c}-o(1). \tag{5}
$$
The last step uses Cauchy–Schwarz with $\omega$ and (3)–(4). The positive part is essential when the first-moment bound after subtracting the diagonal offset is negative.

For the numerical margins, the script partitions $[5/3,2]$ into 3000 rational cells of length $1/9000$. On each it uses the left endpoint for the increasing affine gain and the right endpoint for the increasing quantities $J,D,K-1,T$. Before the asymptotic errors, this certifies lower bounds greater than $.01315$ for the matching ratio, and $.09508,.41175,1.04108$ for the three right sides of (5). This proves (1)–(2) for sufficiently large $P$.

## 4. At earlier ranks of a first failure

Fix $0<\epsilon<1/3$ and $0<\gamma<1$. Suppose $P$ is a first failure at this same $N$ with $P^{5/3}\le N\le P^{2-\epsilon}$. For **every** prime rank
$$
                         P/L^\gamma\le s<P
$$
there is at least one index $i\le s$ with a prime divisor of $N-i$ at least $s$. This follows from success at $s$ and compositeness at $P$, as in the [rank chain](../../Goldbach/WilliamsonMurIIBridge.lean). Yet the number of such indices is
$$
                  \ll P(1+\log L)^3/L^2=o(s/\log s)
$$
uniformly. Indeed each such prime divisor is below $P$ and can occur on at most one odd index through $s$. Count the distinct occurring bases at the original cutoff by [the height note](chatgpt-2026-12-19-height.md), section 6.

After deleting all those witnesses, (1) and (2) still hold with $P$ replaced throughout by $s$, and with the internally deficient family constructed at $s$ on the remaining rows. Here is the stability argument. We have $5/3\le\log_s N\le2$ for sufficiently large $P$. Discarding the witnesses removes $o(s)$ total logarithmic mass since $\log N=O(\log s)$. On the remaining rows, at most one row per occurring prime base can own a private power even when privacy is tested only on this subset. The number of those bases is $o(s/\log s)$ by the same bound. This proves the initial distinct-large-prime mass lower bound of the paired-row note at $s$, using the unchanged upper bounds for small factors and extra powers on the full index set. The tail bounds, the upper bound for the small-part distribution and all deletion costs in the proof of (3) apply to subsets by nonnegativity. Thus (3) holds with the same constants and a uniform $o(1)$ at $s$. Sections 1–3 now apply. The chosen families and the shift can depend on $s$.

In particular the single height must pass the short-gap test at **all** these earlier ranks, even though each has a witness to success. The condition uses minimality only for the existence of those witnesses. It does not exclude their coexistence with many short gaps.

## Finite checks and open step

Run the following from the repository root.

~~~sh
python3 scripts/cofactor_bounds_20261219.py
python3 scripts/short_gaps_20261219.py
~~~

The second script checks the constants and independently compares histograms of exact quotient gaps by two enumerations for the first four heights. It also prints the scores on the full prime index set at six illustrative heights. For $P=100003$ and $N=215454242$ the observed $A_4(I)$ is approximately $.30957652$. The examples are not assumed bad and give no upper bound at an exceptional height. In particular the earlier mean-square argument for all separations does not supply an upper estimate at these logarithmic separations.

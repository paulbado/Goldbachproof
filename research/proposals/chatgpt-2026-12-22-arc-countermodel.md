# A sharp obstruction from preserving the large-prime counts but moving their rows

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #46 at 178ee9a23db27c4d945600df319dc98ae5f7fcb3
- **Task ID:** issue #1 / Wall II / signed integral on the remaining arcs
- **Status:** synthetic countermodel with proof for independent review. The genuine signed estimate remains open.
- **Assumptions:** PNT and partial summation, e.g. modulus one of [Dey and Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1). The finite concentration argument is given below.
- **Dependencies:** docs/residual-region.md §7.11 and research/proposals/chatgpt-2026-12-22-cofactor-arcs.md for the target and normalization. Only the all-height zero-frequency comparison uses an analytic result from PR #46. Numerical diagnostic in scripts/check_arc_countermodel.py.

## Statement

Take integer $P\to\infty$, $L=\log P$ and any fixed height $P^{5/3}\le N\le P^2$. Let $q$ range over primes $\sqrt P<q\le P$. Keep the actual integer incidence counts and the original centering
$$
 c_q=\#\{1\le n\le P:q\mid N-n\},\qquad \mu=\sum_q\frac{\log q}{q}.
$$
The model assigns labels $q$ to positions $n\in[1,P]$. A label at position $n$ is **not required to divide** $N-n$. Let $f(n)$ be the sum of the logs of the assigned labels, $g(n)=f(n)-\mu$ and $T_t(\alpha)=\sum_{n\le t}g(n)e(n\alpha)$ with $e(x)=\exp(2\pi ix)$. Keep the **actual primes** in $S(\alpha)=\sum_{\sqrt P<\ell\le P,\ \ell\ {\rm prime}}e(\ell\alpha)$.

For every sufficiently large $P$ and each such $N$ there exists an assignment satisfying all the following simultaneously.

1. Each $q$ occurs exactly $c_q$ times at distinct positions. There are at most two labels per position. No unordered pair of distinct labels occurs twice. The product at each position is at most $N-n$, so $0\le f(n)\le\log(N-n)$.
2. Uniformly in $1\le r\le 2P^{1/21}$ and each integer $0\le t\le P$,
$$
 \left(\sum_{a\bmod r}^{*}|T_t(a/r)|^2\right)^{1/2}
 \ll rP^{97/105}+1_{r=1}|E_N|,\qquad E_N=\sum_q(c_q-P/q)\log q.
 \tag{1}
$$
Here the star denotes reduced residues and includes $0$ for $r=1$. The exponent $97/105=9/10+1/42$ is strictly below $13/14$ in PR #46. The full zero frequency $E_N$ is fixed by the actual counts and hence is identical for the model and the genuine weight. It satisfies the bound of PR #46. We give a separate self-contained bound for most heights in §4.

3. The total log mass on the prime positions satisfies
$$
 \sum_{\substack{3\le\ell\le P\\ \ell\ {\rm prime}}}f(\ell)
  =(7/6+o(1))P. \tag{2}
$$

Consequently at $N$ with $\log N/L\to5/3$, these data permit saturation to within $o(P)$ of the zero-slack Ω threshold. In particular they do not imply any fixed positive slack. This says nothing against Ω itself. It isolates the need for information on **which** rows are incident to each $q$.

## Proof or derivation

### 1. A bounded function with a large value at primes

Let $m$ be the unique positive solution of
$$
 (e^{2m}-1)/(2m)=7/6 .
$$
Here the exponential has base $\exp(1)$. The left side equals $\int_0^1 \exp(2mt)\,dt$ and increases strictly. One has $.150<m<.151$ by the Taylor bounds in the script. Put $\alpha=1/20$ and $\beta=1+\alpha-m$, so $.899<\beta<.900$. Define
$$
 F(n)=1-\frac1L\sum_{\substack{P^\alpha<p\le P^\beta\\p\ {\rm prime},\ p\mid n}}\log p .
$$
Since the product of the distinct counted divisors is at most $n\le P$, $0\le F(n)\le1$. It equals one at every prime above $P^\beta$. With a bar denoting the average on $[1,P]$, counting multiples and applying PNT gives
$$
 \bar F=1-\frac1L\sum_{P^\alpha<p\le P^\beta}\frac{\log p}{p}+O(P^{\beta-1})=m+o(1).
$$
Each counted prime $p$ exceeds $2P^{1/21}$ eventually. For reduced $a/r$ in (1), each prefix sum of $(1_{p\mid n}-1/p)e(an/r)$ is at most $2r$ in absolute value, by complete periods for $r>1$ and rounding for $r=1$. Thus
$$
 \left|\sum_{n\le t}(F(n)-\bar F)e(an/r)\right|\ll rP^\beta. \tag{3}
$$
The simple deterministic model $f_0=\mu+(2L/3)(F-\bar F)/(1-\bar F)$ alone satisfies (1) without the zero-frequency extra term, (2), and the pointwise log cap. Indeed $\mu/L\to1/2$, so its normalized values are between $1/2-2m/(3(1-m))+o(1)>0$ and $7/6+o(1)$. All but $o(P/L)$ prime rows attain the upper value. Apply (3) and sum squares over at most $r$ numerators. This model lacks the exact label counts, which we now impose.

### 2. A deterministic list of double and single positions

Let $J=\lfloor P\bar F\rfloor$. Sort a multiset with $c_q$ copies of $q$ in increasing order. For fixed $1/2<u\le1$, since $c_q=P/q+O(1)$, PNT and partial summation imply
$$
 \sum_{q\le P^u} c_q=(\log(2u)+o(1))P,\qquad
 \sum_{q\le P^u} c_q\log q=(u-1/2+o(1))PL.
$$
The counts are uniform in $N$. The list has $(\log 2+o(1))P$ entries. Use the first $2J$ entries to make $J$ pairs. The remaining entries occupy separate single positions, and the rest are empty. There is room since $2m<\log 2<1$. The label exponents at ranks $J$ and $2J$ tend to
$$
 u_1=\exp(m)/2>.57,\qquad u_2=\exp(2m)/2<.69,
$$
by bracketing these ranks between any two fixed adjacent exponents on either side of each limit. Every paired product is at most $P^{1.4}$ eventually, below $N-P$. The average log weight $A$ of the paired positions satisfies
$$
 A/L=(u_2-1/2)/m+o(1)=7/6+o(1).
$$
Denote the average of the other $P-J$ weights, including zeros, by $B$.

For completeness we can avoid both loops and repeated pairs. Match the first $J$ entries with the next $J$. The two label sets intersect in at most one label. Left and right maximum multiplicities satisfy $\Delta_l\le\sqrt P+1$ and $\Delta_r\le P^{.43}+1$ eventually. If an edge $(u,v)$ is a loop or a repeated edge, switch it with another edge $(x,y)$ to $(u,y),(x,v)$. Exclude edges with $x$ or $y$ equal to either old endpoint, and those with $y$ already adjacent to $u$ or $x$ already adjacent to $v$. At most $O(\Delta_l+\Delta_r+\Delta_l\Delta_r)=o(J)$ edges are excluded, so a switch exists. It creates two new distinct nonloop edges and reduces the number of loops plus excess copies. Reversed distinct edges cannot occur because the two sides have at most one common label. Iteration terminates.

### 3. Placing the list

First mark each position independently with probability $F(n)$. There is a realization for which every prefix Fourier sum at the rational points in (1) differs from its expectation by $O(\sqrt P L)$, including the count at zero. Adjust $O(\sqrt P L)$ marks to obtain exactly $J$, leaving all primes above $P^\beta$ marked. This is possible since $J\sim mP$ while there are $o(P)$ protected primes. The adjustment changes each sum by at most the same order. With $H(n)$ the new indicator, (3) holds for $H-\bar H$ with error $O(rP^\beta+\sqrt P L)$.

Place the paired weights uniformly at random without replacement on the marked positions and the other weights independently without replacement on unmarked positions. Conditional expectation is $B+(A-B)H(n)$. There is a placement whose sum against each rational prefix test and against $1_{\{\ell>P^\beta,\ \ell\ {\rm prime}\}}$ differs from that expectation by $O(\sqrt P L^2)$.

To justify both existence assertions, take real and imaginary test coefficients separately, bounded by one. Expose one Bernoulli variable or one entry of a random permutation at a time. The martingale of conditional expected sums has increments bounded by 1 in the first experiment and $4L$ in the second. For permutations, the possible choices at one position can be coupled by a transposition, changing at most two weighted terms. For a conditionally centered increment bounded by $b$ in absolute value, convexity bounds its conditional exponential moment by $\cosh(tb)\le\exp(t^2 b^2/2)$. Multiplying these bounds and optimizing the exponential tail parameter gives two-sided failure probability at most $2\exp(-L^2/2)$ at deviation $b\sqrt P L$. There are at most $O(P^{1+2/21})$ tests, enough for the union bound.

For this placement the conditional expectation minus its spatial mean is $(A-B)(H-\bar H)$. The exact centering leaves the additional constant $\bar f-\mu=E_N/P$, with $|E_N|\ll P$ by PNT and elementary rounding. It costs $O(r)$ per numerator at $r>1$ and at most $|E_N|$ at zero. The other terms each cost $O(rP^\beta L+\sqrt P L^2)$ per numerator. Summing squares and using $\sqrt r\ll P^{1/42}$ and $\beta<.9$ proves (1). Since all primes above $P^\beta$ are marked, the last placement test gives their total weight as $A(\pi(P)-\pi(P^\beta))+O(\sqrt P L^2)$. The smaller prime positions cost $o(P)$, proving (2).

### 4. The zero frequency and the remaining signed integral

At $r=1,t=P$, equation (1) of PR #46 gives $E_N\ll P^{13/14+o(1)}$ for all heights. There is also a short independent argument that the extra term of (1) is absorbed by $P^{97/105}$ for almost all heights in the bottom block, including many heights passing the previous-rank filter.

Indeed
$$
 E_N=\sum_q\sum_{a=1}^{q-1} b_{q,a}e(aN/q),\qquad
 b_{q,a}=\frac{\log q}{q}\sum_{n=1}^P e(-an/q).
$$
Delete the complete periods in each inner sum. Parseval bounds $\sum_{a=1}^{q-1}|b_{q,a}|^2$ by $(\log q)^2$. The fractions have spacing at least $P^{-2}$ on the circle. For $M=\lceil 3P^{5/3}\rceil$ and a polynomial $D(x)=\sum_{1\le n\le M}u_ne(nx)$, integrating on disjoint arcs of length $P^{-2}$ centred at these fractions gives
$$
 \sum_{q,a}|D(a/q)|^2\le P^2\|D\|_2^2+2\|D'\|_2\|D\|_2
 \le (P^2+4\pi M)\sum_n |u_n|^2.
$$
The first inequality bounds the centre value by the arc mean plus the integral of the absolute derivative of $|D|^2$. Applying the same operator bound to the adjoint gives $\sum_{N\le M}|E_N|^2\ll P^3L^2$. Hence at most $O(P^{3-194/105}L^2)$ heights fail $|E_N|\le P^{97/105}$. When $P$ is prime, with preceding prime $p$, each odd prime $j\le p$ selects $P^{5/3}/(2p)+O(1)$ even heights satisfying $N\equiv j\bmod p$ in $[P^{5/3},2P^{5/3}]$. The union has size $\asymp P^{5/3}/L$, by PNT, so these exceptions cannot cover it. No such counting assertion is needed for the deterministic model $f_0$.

For $R=P^\delta$ with fixed $0<\delta<1/21$, (1) implies the same bounds (2) and (3) of PR #46. To see the arc estimate directly, at reduced $a/r$ and common shift $|\xi|\le R/(rP)$ partial summation in $n$ costs at most $1+2\pi P|\xi|$ in vector norm. This bounds that norm by $RP^{13/14+o(1)}$. Sum the squared norm over $r\le2R$ after integrating the shifts over length at most $2R/(rP)$. The resulting bound $P^{6/7+o(1)}R^3$ on the integral of $|T_P|^2$ over the arcs, together with $\|S\|_2\le\sqrt P$, makes the integral of $|S T_P|$ there $o(P)$. The residue-discrepancy estimate follows by additive expansion and grouping reduced denominators as in §3 of PR #46. Yet (2) and $\mu=(1/2+o(1))L$ imply
$$
 \int_{\mathfrak m_R} S(\xi)\overline{T_P(\xi)}\,d\xi
 =(2/3+o(1))P
$$
on the complement of precisely those arcs, by orthogonality.

## First unsupported estimate / gaps

This synthetic assignment loses the individual congruences $q\mid N-n$. It need not respect the prime-row counts at each scale, the factorization of a complementary cofactor, or the relation between two positions with the same label. It does not model BadFamily or refute Ω. In particular a proof using the phases of the actual cofactor identities can evade this obstruction.

## Quantitative gain (or quantified obstruction)

The global norms in PR #46 were too large for an unsigned bound. Even retaining every rational prefix estimate there, the exact multiset of large-prime incidences on integer positions, positivity, the log cap, and the absence of repeated pairs, the signed integral can still reach $(2/3+o(1))P$. This is an obstruction to using that specific information alone.

The accompanying script checks the constants by rational Taylor bounds and the switching construction at $P=100003,200003,500009$, using the finite $F$ mean with numerical cutoffs. It obtains 22,920, 44,261 and 106,012 distinct pairs respectively. At these sizes replacing $J$ by its asymptotic approximation can invalidate matching. For instance at $P=100003$, $N=215454242$, using 15,038 double slots instead of 22,920 would leave 80 distinct labels on the left and a multiplicity of 119 on the right. The finite checks concern the list construction and give no asymptotic cutoff.

## Next action

Track the joint distribution of the labels and the prime positions, for instance through the phases of $aq\equiv-k\bmod r$ before applying Cauchy–Schwarz. The proof above needs freedom to move the labels relative to the prime positions.

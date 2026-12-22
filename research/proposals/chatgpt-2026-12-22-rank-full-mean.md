# Full mass and exclusions in every previous-rank progression

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #41 a29aab95119de1c9a45d519d7f703e4e64ced6e0
- **Task ID:** issue #1 / Wall II / previous-rank filter
- **Status:** proved asymptotic estimates submitted for review. Uniform exclusion remains open.
- **Assumptions:** prime number theorem, e.g. modulus one in [Dey and Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1). For the improved exclusion fraction only, [Treviño, *The Burgess inequality and the least k-th power non-residue*, Theorem (Burgess), pp. 1–2](https://campus.lakeforest.edu/trevino/Burgess.pdf).
- **Dependencies:** Goldbach/WilliamsonMurII.lean for the predicates, chatgpt-2026-12-22-previous-rank-filter.md for (RF). The companion chatgpt-2026-12-22-joint-chebotarev.md provides the separate pair theorem.

## Statement

Let $P$ run through primes, $p$ be the preceding prime, $X=\lceil P^{5/3}\rceil$, $L=\log P$, and
$$
 I=\{\ell:3\le\ell\le P,\ \ell\text{ prime}\},\quad d=|I|,\quad
 J_j=\{N\in[X,2X]:2\mid N,\ N\equiv j\bmod p\}.
$$
Write $T=|J_j|=X/(2p)+O(1)$, $\theta=0.7498$, $\eta=10^{-5}$ and $\delta=1/200000$. All $q$ sums are over primes. Let $n_N(q)$ count rows $\ell\in I$ with $q\mid N-\ell$, $m_N(q)$ count the deficient ones and $m'_N(q)=m_N(q)1_{m_N(q)\ge P^\delta}$. Uniformly for **every** residue $j$ modulo $p$, including zero,
$$
 \frac1T\sum_{N\in J_j}\sum_{P^\theta<q\le P^{1-\eta}}(\log q)m'_N(q)
 =(0.25019+o(1))P. \tag{1}
$$
Replacing $1-\eta$ by $1-2\eta$ gives $0.25018$. Moreover,
$$
 \liminf_{P\to\infty}\min_{j\bmod p}
 \frac{\#\{N\in J_j:\exists\ell\in I,\ \exists q>P,\ q\mid N-\ell\}}{T}
 \ge\frac12 . \tag{2}
$$
Every height counted in (2) violates BadFamily. More locally, every subinterval of length $P^{35/24+\nu}$ in $[X,2X]$, for fixed $0<\nu<5/24$, has a positive proportion of exclusions **in every residue** (see §5). No finite cutoff is asserted.

## Proof or derivation

### 1. Rectangles modulo the preceding prime

For fixed $\theta\le a<c\le1-\eta$, or $a=1$ and $1<c<17/12$, put
$$
 W_{a,c}(N)=\sum_{P^a<q\le P^c}(\log q)n_N(q).
$$
We claim
$$
 T^{-1}\sum_{N\in J_j}W_{a,c}(N)=(c-a+o(1))P. \tag{3}
$$
By PNT $p\sim P$ and $d\sim P/L$. Thus $q\ne p$ in either range for large $P$. Write $N=\ell+qb$. Then $b$ is odd and $1\le b\le2X/P^a<p$. The residues $j-\ell$ are distinct since $P<2p$ and differences are even. Discard the at most one row giving zero, which cannot contribute.

Partition $(P^a,P^c]$ into $O(L^3)$ intervals $(r,s]$ with $s/r\le1+L^{-2}$. Sandwich the allowable odd $b$ by the odd integers in the inner and outer intervals
$$
 [X/r,(2X-P)/s],\qquad [(X-P)/s,2X/r].
$$
Both counts are $(1+O(L^{-2}))X/(2r)$ since $P/X+r/X=o(L^{-2})$. Call either odd set $B$. By multiplicative character orthogonality for $qb\equiv j-\ell\bmod p$, the principal contribution is
$$
 \frac{d+O(1)}{p-1}|B|\sum_{r<q\le s}\log q.
$$
The absolute nonprincipal contribution is at most
$$
 \left(d(1+s/p)\sum_{r<q\le s}\log^2q\right)^{1/2}
 \max_{\chi\ne\chi_0}\left|\sum_{b\in B}\chi(b)\right|. \tag{4}
$$
Indeed apply Cauchy–Schwarz to the row and prime transforms over characters. Their second moments normalized by $p-1$ count equal residues. Each prime residue has at most $1+s/p$ representatives, so Cauchy–Schwarz within each group gives (4).

For nonprincipal $\chi$ its additive Fourier transform vanishes at zero and has constant magnitude $\sqrt p$ elsewhere by substitution and Parseval. The interval transform at $1\le h<p$ is bounded by $p/(2\min(h,p-h))$. Fourier inversion and subtraction of the even terms give $\ll\sqrt p L$ for the maximum in (4). Thus the error per box is $O(P^{3/2}L^2)$ for $c\le1-\eta$, or $O(P^{c+1/2}L^2)$ for $1<c<7/6$. The total is $o(X/L)$.

For the full second range set $\lambda=5/3-c>1/4$, choose a fixed integer $k\ge2$ with $(k+1)/(4k)<\lambda$ and $0<\xi<\lambda/k-(k+1)/(4k^2)$. All nonprincipal characters modulo $p$ are primitive and $p$ is cubefree. For $D=X/r\ge P^\lambda$ apply the cited Burgess bound to the interval and the halved interval to obtain
$$
 \left|\sum_{b\in B}\chi(b)\right|
 \ll_{k,\xi} D^{1-1/k}p^{(k+1)/(4k^2)+\xi}
 \ll D P^{-\rho},\quad \rho=\lambda/k-(k+1)/(4k^2)-\xi>0 .
$$
Since $r\ge P$, the first factor in (4) is $O(rL)$. The total error is $O(XL^4P^{-\rho})=o(X/L)$. We never take $c=17/12$.

For either sandwich replace $1/r$ by $(1+O(L^{-2}))/q$. The principal sum is $(1+o(1))dX/(2p)$ times $\sum_{P^a<q\le P^c}(\log q)/q=(c-a+o(1))L$ by partial summation. This proves (3).

### 2. Deficiency transfer

For $a=\theta$ and $c=1-\eta$ or $1-2\eta$, every touched row has $N-\ell=qb$ with $b\le2X/P^\theta$. Every private power on it has base at most $H=\max(P^c,2X/P^\theta)$. Each base certifies at most one row since its powers are nested. At most two primes above $P^\theta$ touch any row since $P^{3\theta}>2X$. Thus
$$
 0\le\sum_{P^\theta<q\le P^c}(\log q)(n_N(q)-m'_N(q))
 \le L(2\pi(H)+P^\delta\pi(P^c))=o(P)
$$
since $5/3-\theta<1$ and $c+\delta<1$. This and (3) prove (1).

### 3. Logarithmic budget

Fix $0<\epsilon<1/12$ and put $v=5/6-\epsilon$. For all but $o(T)$ heights in each $J_j$,
$$
 \sum_{P^\epsilon<q\le P^v}(\log q)n_N(q)
 =(5/6-2\epsilon+o(1))P. \tag{5}
$$

On a block $Q<q\le2Q$ clipped to this range, let $n_b(q)$ count rows in residue $b$, and $F(x)=\sum_{\ell\in I}\exp(2\pi i\ell x)$. The fractions $h/q$, $1\le h<q$, are separated by at least $1/(4Q^2)$ modulo one. Take disjoint arcs of this length centered at the fractions. The center value of $|F|^2$ is at most its arc average plus $2\int_{\rm arc}|F'||F|$. Parseval and Cauchy–Schwarz bound the sum of center values by $(4Q^2+4\pi P)d$. Thus
$$
 \sum_q\sum_{b\bmod q}|n_b(q)-d/q|^2
 =\sum_q q^{-1}\sum_{h=1}^{q-1}|F(h/q)|^2
 \ll (P+Q^2)d/Q.
$$
The progression of step $2p$ visits each class modulo $q$ at most $1+T/Q$ times. Cauchy–Schwarz gives
$$
 \sum_{N\in J_j}\left|\sum_q(\log q)(n_N(q)-d/q)\right|^2
 \ll (1+T/Q)(P+Q^2)dL^2.
$$
Dividing by $TP^2$ gives $O(L(1/T+1/Q+Q/P+Q^2/(TP)))$, saving a fixed power on every block. Imposing discrepancy at most $P/L^2$ on each of $O(L)$ blocks discards $o(T)$ exceptions in total. Partial summation proves (5).

For $U=W_{1,17/12-\epsilon}$, the sum of $U$ and the left side of (5) is at most
$$
 \sum_{\ell\in I}\log(N-\ell)\le d\log(2X)=(5/3+o(1))P
$$
by the disjoint prime ranges. Thus $U\le(5/6+2\epsilon+o(1))P$ outside the exceptions and $U=O(P)$ everywhere. Its mean is $(5/12-\epsilon+o(1))P$ by (3), so
$$
 \frac{\#\{N\in J_j:U(N)>0\}}{T}
 \ge \frac{5/12-\epsilon}{5/6+2\epsilon}-o(1).
$$
Take the lower limit uniformly in $j$, then send $\epsilon$ to zero. This proves (2). Elementary completion alone, with $c=7/6-\epsilon$, gives $1/5$ in place of $1/2$.

### 4. Absolute discrepancy (RF) of PR #41

Here $\mathcal R_p$ consists of the residues of odd primes $\le p$, including $0$ from $p$. Use $\mathcal A,\mathcal B_q,T(q),T_0(q)$ from PR #41 and $\widehat{1_S}(h)=\sum_{x\in S}\exp(-2\pi ihx/p)$. The mask on odd $b$ in $\mathcal B_q$ is independent of $q$ except for the interval $[X/q,3X/(2q)]$. Every prime power of $b$ must be at most $P^{0.49}$ and good as in PR #40, so $q\nmid b$ is automatic.

On a block $Q<q\le2Q$ inside $(P^\theta,P^{1-2\eta}]$, put $D=X/Q$. Masked integers lie in $[1,3D/2]$ with $3D/2<p$. For fixed $h\ne0\bmod p$,
$$
 \sum_q|\widehat{1_{\mathcal B_q}}(-hq)|^2\ll pD L^2.
$$
Pad the mask with zeros to a dyadic interval. Decompose each moving interval into maximal contained dyadic cells, at most two per scale. Cauchy–Schwarz costs $O(L)$ on each squared sum. For each cell, extend the selected $q$ sum to all frequencies since $hq$ are distinct. Parseval costs $p$ times the number of masked integers in the cell. At each of $O(L)$ scales that number sums to $O(D)$, proving the bound. Cauchy–Schwarz gives $\ll L^2\sqrt{pX}$ for the block sum of absolute transforms weighted by $\log q$.

In the Fourier expansion of $T(q)-T_0(q)$ the other two transforms satisfy
$$
 p^{-1}\sum_{h\ne0}|\widehat{1_{\mathcal R_p}}(h)\widehat{1_{\mathcal A}}(-h)|
 \le\sqrt{|\mathcal R_p||\mathcal A|}\ll P/L
$$
by Parseval and distinctness of the row residues. Summing over $O(L)$ blocks gives
$$
 \sum_{P^\theta<q\le P^{1-2\eta}}(\log q)|T(q)-T_0(q)|
 \ll P^{7/3} L^2=o(PX/L).
$$
This proves (RF) directly, including its absolute values.

### 5. A bound on runs of bad heights in a prescribed progression

Fix $35/24<h<5/3$, $H=P^h$, $[A,A+H]\subset[X,2X]$ and
$$
 8/3-h<a<c<h-1/4 .
$$
Then (3) holds with the average restricted to this subinterval, uniformly in $A,j$. In particular at least $(c-a)/(5/3)-o(1)$ of those terms violate BadFamily by the trivial bound $W_{a,c}\le d\log(2X)$. Thus there cannot be runs of $\gg P^{11/24+\nu}$ consecutive bad terms of a single progression inside the block, for any fixed $\nu>0$ (use a slightly smaller exponent).

Here are details because restricting the interval in (3) without changing the boxes would lose the gain. Put $\tau=H/(XL^2)$. Use $O(\tau^{-1}L)$ boxes of ratio $1+\tau$, clipping the last. At left endpoint $r$ and right endpoint $s$ take inner and outer odd intervals
$$
 [A/r,(A+H-P)/s],\qquad [(A-P)/s,(A+H)/r].
$$
Both sizes are $(1+O(L^{-2}))H/(2r)$ since $\tau X=H/L^2$, $P=o(H/L^2)$ and $H/r>P^{1/4}$ by a fixed power. They lie inside $(0,p)$. The prime interval length is at most $\tau r$ and $\tau r\gg p$ by a fixed power even at the first box, by $a>8/3-h$. Thus the residue multiplicity in (4) is at most $1+\tau r/p$, and the first factor there is $O(\tau r L)$ by counting integers. Burgess applies at any interval origin, now with $\lambda=h-c>1/4$, giving $O((H/r)P^{-\rho})$ for the character sum. Total error is $O(HL^2 P^{-\rho})=o(H/L)$. Sum the principal terms **before** applying PNT, obtaining $(c-a+o(1))PH/(2p)$. There are $H/(2p)+O(1)$ progression terms. No prime number theorem in short intervals has been used.

For instance $h=3/2$, $a=1.18$, $c=1.24$ give a proportion at least $.036-o(1)$ in each such interval. This local claim concerns the presence of a factor above $P$, without the pair requirements.

## First unsupported estimate / gaps

The averaging leaves open an exceptional $N$ with BadFamily and multiple deficits. A pointwise lower bound $U(N)>0$ would suffice here. Neither (3) nor (5) supplies it.

## Quantitative gain (or quantified obstruction)

The full truncated mass is at most $(5/3+o(1))P$ by the logarithmic budget. By (1), for any fixed $0<t<0.25019$, at least a proportion
$$
 (0.25019-t)/(5/3-t)-o(1)
$$
of each progression has mass at least $tP$. This and (2) can each be intersected separately with the companion note's density-one pair and restricted mass conclusions. No intersection of the two positive-density statements with each other is assumed.

## Next action

Determine whether the logarithmic budget can be sharpened on exceptional heights using the hypothesis that every complementary factor is below $P$.

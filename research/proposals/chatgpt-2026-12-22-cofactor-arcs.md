# A polynomial range of arcs in Ω from the exact cofactor progression

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #45 at e93eb0d0df1755d8ff9bf2e399cd89135df3a6d7
- **Task ID:** issue #1 / Wall II / Lemma Ω / complementary arcs
- **Status:** deterministic estimate with proof submitted for review. The remaining signed integral is open. No finite threshold or Lean verification claimed.
- **Assumptions:** the new bounds (1)–(4) use the elementary arguments below. For translating back to Ω use PNT, e.g. the modulus-one term in [Dey–Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1). Only the final comparison of separate norms invokes the prime large sieve as in PR #45, [Helfgott §5, Prop. 5.1](https://arxiv.org/pdf/1312.7748#page=31) with the [book convention, Prop. 12.1.2](https://github.com/calr3/ternary-goldbach/blob/393d56d4bc4502a2e613e06cf8e13cc28d2a819c/TernaryGoldbach/MinorArcs/LargeSieveProof.lean).
- **Dependencies:** docs/residual-region.md §7.11 and research/proposals/chatgpt-2026-12-22-helfgott-arcs.md for normalization and arc convention. Compare docs/prop-16-2-chi-top-range.md §§1–5. We reprove the prime sum with an arbitrary additive linear twist and allow the reciprocal parameter to exceed the square of the prime scale. No appeal to Proposition 16.2χ outside its range.

## Statement

Take integers $P\to\infty$ and $P^{5/3}\le N\le P^2$. Put $L=\log P$, $e(x)=\exp(2\pi ix)$ and
$$
 g(n)=\sum_{\sqrt P<q\le P}(\log q)(1_{q\mid N-n}-1/q),
 \qquad T_t(\alpha)=\sum_{1\le n\le t}g(n)e(n\alpha),
$$
where $q$ always denotes a prime in the divisor sum. Set $T=T_P$, $S(\alpha)=\sum_{\sqrt P<\ell\le P,\ \ell\ {\rm prime}}e(\ell\alpha)$. Write $\sum_a^*$ for a sum over reduced residues modulo $r$, including $a=0$ when $r=1$.

For $1\le r\le 2P^{1/21}$ and **every common** integer $0\le t\le P$,
$$
 \left(\sum_a^* |T_t(a/r)|^2\right)^{1/2}
 \ll r P^{13/14+o(1)}. \tag{1}
$$
The maximum over $t$ is outside the norm. No average over $N$ is taken. Here and below $P^{o(1)}$ can be replaced by $O_\nu(P^\nu)$ for every fixed $\nu>0$.

For $1\le R\le P^{1/21}$ let $\mathfrak M_R$ be the union of the arcs of radius $R/(\widetilde r P)$ about $a/r$ for $\widetilde r\le2R$, with $\widetilde r=r$ for even $r$ and $2r$ otherwise. Then
$$
 \int_{\mathfrak M_R}|T|^2\ll P^{6/7+o(1)}R^3,\qquad
 \int_{\mathfrak M_R}|ST|\ll P^{13/14+o(1)}R^{3/2}. \tag{2}
$$
In particular $R=P^{1/24}$ costs $O(P^{111/112+o(1)})$. Every fixed $R=P^\delta$, $0<\delta<1/21$, gives a power saving. No saving at the endpoint $1/21$ follows here.

A second consequence, uniformly over residue classes including nonunits, is
$$
 \sum_{d\le D}\max_{c\bmod d}\max_{t\le P}
 \left|\sum_{\substack{1\le n\le t\\n\equiv c\bmod d}}g(n)\right|
 \ll P^{13/14+o(1)}D^{3/2}\qquad(1\le D\le P^{1/21}). \tag{3}
$$
This concerns the centered **integer** weight. The analogous statement after imposing primality on $n$ is not inferred.

## Proof or derivation

### 1. A reciprocal sum uniform in a linear twist

Put $s=1/14$, $W=P^{9/10}$. For $W\le Q\le P$, any subinterval $J\subseteq(Q,2Q]$, real $\gamma,A$ and
$$
 F=|A|/Q,\qquad P^{5/3-1/21}/Q\ll F\ll P^{2+s}/Q
$$
with fixed positive implied constants, we claim
$$
 \sum_{q\in J}(\log q)e(A/q+\gamma q)\ll P^{13/14+o(1)}. \tag{4}
$$
In (4) the sum ranges over the primes of $J$. Prime powers of exponent at least two cost $O(\sqrt Q\log^2 Q)$, so use the von Mangoldt weight.

Here is the derivative test used below. On a subinterval of length at most $M$ with $\lambda\le |f''|\le C\lambda$ and continuous second derivative, the sum of $e(f(m))$ is $O_C(M\sqrt\lambda+\lambda^{-1/2})$ for $M\ge1$. For $\lambda\ge1/16$ use the trivial bound. Otherwise the successive differences $f(m+1)-f(m)$ are monotone with step of magnitude between $\lambda$ and $C\lambda$. Omit differences within $\sqrt\lambda$ of an integer. There are $O_C(M\lambda+1)$ integer crossings or near misses, each costing $O(1/\sqrt\lambda)$ terms. On each remaining interval between consecutive integers telescope the differences of $e(f(m))$, dividing by $e(f(m+1)-f(m))-1$. The reciprocal has supremum and total variation $O(1/\sqrt\lambda)$ there, by the cotangent formula. The last endpoint costs at most one. This proves the test, including arbitrary linear terms.

Use the convolution identity with $U=V=P^{1/6}$,
$$
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
 -\mu_{\le U}*1*\Lambda_{\le V}+(\mu_{>U}*1)*\Lambda_{>V},
$$
where $\mu$ is Möbius and $1$ the constant function. It follows by expanding $\log=1*\Lambda$ and $\mu*1=1_{\{1\}}$. All divisor-bounded coefficients below cost $P^{o(1)}$, since for fixed $\nu>0$ one has $k+1\le p^{\nu k}$ for $p^\nu\ge2$ and the finitely many smaller primes contribute a bounded factor each.

The first term vanishes. In the next two terms fix the shorter product $m\le P^{1/3}$ and sum over $n\asymp Q/m$. The second derivative is comparable in magnitude to $F/(Q/m)^2$. Partial summation absorbs a log weight. The total is
$$
 \ll P^{o(1)}(P^{1/3}\sqrt F+Q/\sqrt F).
$$
The first exponent is at most $1/3+(2+1/14-9/10)/2<13/14$ and the second at most $1-(2/3-1/21)/2<13/14$.

For the last term split dyadically into $m\asymp M$, $n\asymp B$ with $M\ge B\gg P^{1/6}$ and $MB\asymp Q$. Either variable may carry either coefficient. Divide the shorter variable into consecutive blocks of length at most $H$, with $H\asymp P^{1/6}$ for $F\le P$ and $H\asymp P^{1/7}$ for $F>P$. Cap $H$ at $B$ and round, which changes only constants. Apply Cauchy–Schwarz in $m$ on each block. The diagonal inside the expanded second moment costs $O(MH)$ up to $P^{o(1)}$. For a distinct pair at distance $j$ the common product restrictions cut out an interval in $m$. The reciprocal difference has second derivative of magnitude $\asymp Fj/(BM^2)$ there. The twist contributes only a linear term. Thus the inner sum costs
$$
 \ll \sqrt{Fj/B}+M\sqrt{B/(Fj)}.
$$
There are at most $2H$ ordered pairs at each distance. Sum $1\le j\le H$, multiply the second moment by the Cauchy factor $M$, take square roots and add $O(B/H)$ block bounds. After division by $Q$ the squared bound is
$$
 \ll P^{o(1)}\left(H^{-1}+\frac{\sqrt{FH/B}}{M}+\sqrt{B/(FH)}\right).
$$
Equivalently the original sum costs at most $P^{o(1)}$ times
$$
 Q/\sqrt H+Q^{5/8}(FH)^{1/4}+Q^{9/8}(FH)^{-1/4}.
$$

| Case | First exponent | Second | Third |
|---|---:|---:|---:|
| $F\le P$ | $11/12$ | $11/12$ | $11/12+1/84=13/14$ |
| $F>P$ | $13/14$ | $3/8+(2+1/14+1/7)/4=13/14$ | $47/56$ |

For the upper second entry in the high range, keep the $Q^{-1}$ in $F\ll P^{2+s}/Q$ before maximizing over $Q$. The table proves (4).

### 2. Summing the cofactor classes before taking norms

For $q\le W$ each rational prefix of the centered single progression has modulus at most $2r$ by periodicity, since $q>\sqrt P>r$ and incomplete periods have length at most $r$. At $r=1$ use rounding. The resulting vector norm is $O(r^{3/2}W L)$, admissible since $9/10+1/42<13/14$.

For $q>W$ write $n=N-qb$ and $b\equiv d\bmod r$, $0\le d<r$. The number with $1\le n\le t$ is exactly
$$
 \left\lfloor\frac{N-1}{rq}-\frac dr\right\rfloor
 -\left\lfloor\frac{N-t-1}{rq}-\frac dr\right\rfloor . \tag{5}
$$
Multiply by $e(aN/r-aqd/r)$ and sum over $d$. The linear term $t/(rq)$ cancels for $r>1$ and exactly matches the centering for $r=1$. The remaining centering for $r>1$ costs $O(rL^2)$ per numerator by periodicity and the elementary harmonic sum.

Consider either endpoint $Y=N-1$ or $N-t-1$. For $\psi(x)=x-\lfloor x\rfloor-1/2$, put $J_0=\lceil rP^s\rceil$. Use
$$
 \psi(x)=-\sum_{1\le |k|\le J_0}\frac{e(kx)}{2\pi i k}
 +O\left(\min(1,(J_0\|x\|)^{-1})\right).
$$
Here $\|x\|$ is distance to the integers, and the error bound at an integer is one. For nonintegral $x$ the full series follows by taking the imaginary part of $-\log(1-z)$ as $z$ approaches $e(x)$ radially. Geometric summation and summation by parts give the tail bound when $J_0\|x\|\ge1$. Otherwise use $|\sin(2\pi kx)|\le2\pi |k|\|x\|$ in the truncated series.

**Uniform endpoint error.** At $x=Y/(rq)-d/r$ the nearest grid point gives a contribution at most $\min(1,P^{-s}/\|Y/q\|)$ up to constants, with all other points costing $O(P^{-s}\log(2r))$ together by their spacing. For $0<z\le 1$,
$$
 \sum_{\substack{W<q\le P\\\|Y/q\|\le z}}\log q
 \ \le\ \sum_{|j|\le Pz}\sum_{\substack{W<q\le P\\q\mid Y-j}}\log q
 \ \ll (1+Pz)L. \tag{6}
$$
Indeed $j$ is the signed remainder after rounding to a multiple of $q$, and $0<Y-j\le 2P^2$ eventually. This includes the case $j=0$. Use (6) first with $z=P^{-s}$, then double $z$ up to one with successively halved weights. The total error per numerator is $O(P^{1-s}L^2)$, sufficient even before averaging.

**The numerator gain.** At harmonic $k$ the cofactor classes give
$$
 \sum_{d=0}^{r-1} e(-(aq+k)d/r)=r1_{aq\equiv-k\bmod r}.
$$
For $r>1$ the sum vanishes unless $(k,r)=1$. When it survives, the reduced numerators permute the allowed unit classes of $q$. Write
$$
 C_v=\sum_{\substack{W<q\le P\\q\equiv v\bmod r}}(\log q)e(kY/(rq)).
$$
Finite Parseval yields
$$
 \sum_{v\bmod r}|C_v|^2=\frac1r\sum_{j\bmod r}
 \left|\sum_{W<q\le P}(\log q)e(kY/(rq)+jq/r)\right|^2
 \le P^{13/7+o(1)} .
$$
Indeed (4) applies on each dyadic interval, since $Y\asymp N$, $1\le |k|\le J_0$ and $r\le2P^{1/21}$. The same formula covers $r=1$. The vector for this harmonic thus costs at most $rP^{13/14+o(1)}$ before its $1/|k|$ weight. Sum the harmonic weights, add both endpoint errors and the lower prime range, and obtain (1). A separate supremum estimate for each numerator followed by a trivial sum of squares would have lost a factor $\sqrt r$ here.

### 3. Integration and the progression estimate

For common $\beta$ with $|\beta|\le R/(\widetilde r P)$, partial summation in $n$ followed by the triangle inequality in the **vector** norm costs at most $1+2\pi P|\beta|$ times the supremum of (1) over $t$. Thus
$$
 \sum_a^*|T(a/r+\beta)|^2\ll R^2 P^{13/7+o(1)}
$$
for each allowed $r$. Integrate over length at most $2R/(rP)$ and sum over $r$. This gives the first part of (2), with possible overlap harmless. The second follows from $\int |S|^2\le P$.

For (3) expand the progression indicator additively. Group frequencies by their reduced denominator $r\mid d$. By Cauchy and (1) each resulting discrepancy is bounded by
$$
 \frac1d\sum_{r\mid d}\sqrt{\varphi(r)}\,rP^{13/14+o(1)}
 \ll d^{1/2} P^{13/14+o(1)} .
$$
This holds before the maxima over $c,t$. Sum over $d$.

## First unsupported estimate / gaps

Return to the original Ω sum on the band $5/3\le K=\log N/L\le2-\epsilon$ for fixed $\epsilon>0$. Orthogonality and PNT as in PR #45 give
$$
 \Sigma_{\rm large}(N)= (1/2+o(1))P+
 \int_{\mathfrak m_R} S(\alpha)\overline{T(\alpha)}\,d\alpha,\qquad
 \mathfrak m_R=(\mathbb R/\mathbb Z)\setminus\mathfrak M_R
$$
for any fixed $\delta<1/21$, $\delta>0$, $R=P^\delta$. To conclude Ω one still needs a uniform upper bound $(K-1-\sigma)P$ for this real signed integral with some fixed $\sigma>0$. The moving congruence $aq\equiv-k\bmod r$ is useful at small denominators. Its cost in (2) exhausts the power margin at $\delta=1/21$. This is a limitation of the estimate, not a counterexample to Ω.

## Quantitative gain (or quantified obstruction)

PR #45 used $\log R=O(\sqrt L)$, with $o(P)$ cost when $\log R=o(\sqrt L)$. At $R=P^{1/24}$ the present bound is $P^{111/112+o(1)}$. At this same scale, the proof of (3) of PR #45 gives $\int_{\mathfrak M_R}|S|^2\le (1/11+o(1))P/L$ by keeping the ratio $(\log(2R)+O(1))/\log(\sqrt{P/2}/R)$. The full prime energy is $\sim P/L$. Section 4 of that note gives full divisor energy at least $(1/8-o(1))PL^2$. Equation (2) here removes only $O(P^{55/56+o(1)})$ of the latter. Consequently
$$
 \|S\|_{L^2(\mathfrak m_R)}\|T\|_{L^2(\mathfrak m_R)}
 \ge(\sqrt{5/44}-o(1))P\sqrt L.
$$
The product of norms still cannot prove the desired estimate. This is **not** a lower bound on the signed integral.

The diagnostic scripts/check_cofactor_arcs.py verifies the extremal affine exponents over the rationals and tests (5), the finite harmonic projection, residue Parseval and the truncation comparison. It passed 640 prefix cases including 422 integer endpoint occurrences. Replacing $N-t-1$ by $N-t$ in the lower floor was detected in 81 prime blocks. The sample uses small artificial denominators to exercise the identities. It cannot establish a limiting estimate.

## Next action

Estimate the sum of the projected harmonics before taking their absolute values, or seek cancellation across denominators against the prime transform. Extending (3) to large moduli or to prime rows requires a new estimate.

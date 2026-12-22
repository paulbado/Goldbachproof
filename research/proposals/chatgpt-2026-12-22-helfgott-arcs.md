# Helfgott's prime large sieve at a fixed height in Lemma Ω

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Wall II / direct signed sum
- **Status:** deterministic bound on a specified union of arcs and a lower bound on the cost of global Cauchy–Schwarz, submitted for review. The complementary signed estimate is open.
- **Assumptions:** [Helfgott, The ternary Goldbach conjecture is true, §5, Prop. 5.1 and (5.10)–(5.11)](https://arxiv.org/pdf/1312.7748#page=31). For the precise parity convention used below see the book version Prop. 12.1.2, [Reams, prop_12_1_2](https://github.com/calr3/ternary-goldbach/blob/393d56d4bc4502a2e613e06cf8e13cc28d2a819c/TernaryGoldbach/MinorArcs/LargeSieveProof.lean), and [the definition of the arcs](https://github.com/calr3/ternary-goldbach/blob/393d56d4bc4502a2e613e06cf8e13cc28d2a819c/TernaryGoldbach/MinorArcs/LargeSieveArcs.lean). PNT with any fixed log saving, e.g. modulus one of [Dey–Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1).
- **Dependencies:** docs/residual-region.md §7.11 for Ω. No GRH, finite binary Goldbach verification, FA or previous-rank filter. No use of the reflected residue in PR #44.

## Statement

Let $L=\log P$, fix $0<\epsilon<1/3$ and take any even $P^{5/3}\le N\le P^{2-\epsilon}$. All $q$ sums here are over primes $\sqrt P<q\le P$ unless restricted further. On **all** integer positions $1\le n\le P$ set
$$
 f_N(n)=\sum_q(\log q)1_{q\mid N-n},\qquad
 \mu=\sum_q(\log q)/q,\qquad g_N(n)=f_N(n)-\mu.
$$
Use integral $P$, $e(t)=\exp(2\pi it)$, normalized Haar measure on the circle, and
$$
 S(\alpha)=\sum_{\sqrt P<\ell\le P,\ \ell\ {\rm prime}}e(\ell\alpha),\qquad
 T_N(\alpha)=\sum_{n=1}^P g_N(n)e(n\alpha).
$$
Write $\widetilde r=r$ for even $r$, $2r$ for odd $r$. Let $\mathfrak M_R$ be the union over reduced $a/r$ with $\widetilde r\le2R$ of the arcs of radius $R/(\widetilde r P)$, and $\mathfrak m_R$ the complement. Write $I(E)=\int_E S\overline{T_N}$, real by symmetry. For $u=\log R\to\infty$ with $u=O(\sqrt L)$, uniformly in $N$,
$$
 \Sigma_{\rm large}(N)= (1/2+o(1))P + I(\mathfrak M_R)+ I(\mathfrak m_R),
 \qquad |I(\mathfrak M_R)|\le (2+o(1))P\,u/\sqrt L. \tag{1}
$$
At $u=L^{1/3}$ this removes the specified arcs with cost $O(P/L^{1/6})$. In contrast,
$$
 \|S\|_{L^2(\mathfrak m_R)}\|T_N\|_{L^2(\mathfrak m_R)}
 \ge (1/\sqrt8-o(1))P\sqrt L. \tag{2}
$$
The latter is a lower bound on the **upper bound** delivered by a single Cauchy–Schwarz step. It says nothing of this size about the actual signed integral.

## Proof or derivation

### 1. Center before taking absolute values

$0\le f_N(n)\le\log(N-n)\le2L$ since the distinct counted primes divide a positive integer. The omitted small prime rows contribute $O(\sqrt P L)$. By PNT and partial summation, $\mu=L/2+O(1)$ and $\mu S(0)=(1/2+o(1))P$. Orthogonality proves the identity in (1), including nonreduced classes, since divisibility was used directly.

### 2. Prime energy on the arcs

Apply Prop. 12.1.2 with $x=P,\delta_0=1,Q_0=R,Q=\sqrt{P/2}$. The coefficients vanish at and below $\sqrt P$, and $R^2\le P/2$ eventually. The ratio in that result is bounded by
$$
 \frac{G_r(2R/(sr))}{G_r(2Q/(sr))}
 \le\frac{G(2R/s)}{G(2Q/(sr))}
 \le\frac{\log(2R)+O(1)}{\log(Q/R)}
 \quad(2\mid r,\ r\le 2R,\ 1\le s\le 2R/r),
$$
where $G_r(t)=\sum_{n\le t,(n,r)=1}\mu_{\rm Mob}(n)^2/\varphi(n)$, $G=G_1$. The first inequality follows by multiplying by $r/\varphi(r)$ and expanding over squarefree divisors of $r$ as in (5.11). Grouping $1/n$ by its radical gives $G(t)\ge\log t$. For the upper bound, convolve $1/n$ with the multiplicative function $h$ with $h(p)=-h(p^2)=1/(p(p-1))$ and higher local powers zero. The result is $\mu_{\rm Mob}^2/\varphi$. Since $\sum h=1$ and $\sum |h(d)|(1+\log d)<\infty$ by Euler products, summing the convolution gives $G(t)=\log t+O(1)$ for $t\ge1$. This avoids any delicate numerical quotient bounds. Therefore
$$
 \int_{\mathfrak M_R}|S|^2\le(2+o(1))Pu/L^2. \tag{3}
$$

### 3. Divisor energy localized uniformly in the shift

Split $T_N$ at $W=P/R^2$, centering each part by its own sum of $(\log q)/q$. For $q\le W$ and $\alpha=a/r+\beta$ in the indicated arc, $(q,r)=1$ since $r\le2R<\sqrt P$. On any initial interval $1\le n\le t\le P$,
$$
 \left|\sum_{n\le t}(1_{q\mid N-n}-1/q)e(an/r)\right|\le 2r.
$$
For $r=1$ this is the rounding error. Otherwise both the progression of step $q$ and the complete integer interval consist of full cancelling periods of length $r$ and one remainder. Partial summation with $e(n\beta)$ costs a factor at most $1+2\pi P|\beta|$, giving $O(R)$ per prime before weighting. Thus this part has supremum $O(WR)$ on the arcs. The total arc measure is $O(R^2/P)$ by summing the lengths. Its restricted $L^2$ norm is $O(\sqrt P)$.

Write $f_>$ and $\mu_>$ for the uncentered upper part and its centering constant. Since $4u=o(L)$, $W^2>N$ eventually for this fixed $\epsilon$. At most **one** distinct prime above $W$ can divide $N-n$. Hence $f_>^2\le L f_>$. Also $\mu_>=2u+O(1)$ by partial summation and $\sum_n f_>(n)=P\mu_>+O(P)$ by counting residue classes. Thus
$$
 \sum_n(f_>(n)-\mu_>)^2\le(2+o(1))PLu.
$$
Parseval, the triangle inequality and the small part give
$\int_{\mathfrak M_R}|T_N|^2\le (2+o(1))PLu$. Combine with (3) to prove (1). No average over $N$ was taken.

### 4. The remaining energy cannot be discarded

Counting the diagonal alone gives
$$
 \sum_n f_N(n)^2\ge P\sum_q\frac{(\log q)^2}{q}-O(PL)
 =(3/8+o(1))PL^2
$$
by PNT and partial summation. Since $\sum_n f_N(n)=P\mu+O(P)$, centering leaves at least $(1/8-o(1))PL^2$. The arcs removed only $O(PLu)=o(PL^2)$. For $S$ the full energy is $(1+o(1))P/L$ and (3) removes $o(P/L)$. This proves (2).

## First unsupported estimate / gaps

For $u=L^{1/3}$ the remaining sufficient estimate is
$$
 I(\mathfrak m_R)\le(K-1-\sigma)P,\qquad K=\log N/L
$$
for some fixed $\sigma>0$, uniformly on the band. At the bottom this asks for $2/3-\sigma$ in units of $P$. Given this estimate, (1) yields Ω with slack $\sigma/2$ eventually. Nothing here proves this last signed bound. A single unweighted global Cauchy–Schwarz step cannot deliver it. In the ternary method a third transform provides additional decay when the other two are estimated in mean square.

## Quantitative gain (or quantified obstruction)

The estimate removes a growing family of arcs for every height, including all bad-family candidates, at a smaller cost than the available linear margin. Even $u=c\sqrt L$ is allowed at cost $(2c+o(1))P$ for fixed $c>0$. This is a localization result, with no claimed improvement to the global exceptional exponent. The script scripts/check_helfgott_wall.py checks 60 finite triples by integrating exponentials via Ramanujan sums, verifying the decomposition, diagonal inequality and both Cauchy bounds. It does not test a limiting assertion or provide a Lean compilation.

## Next action

Study cancellation on the complement with the phase of the progression retained. Any further split into factors must account for the exact constraint $N-\ell=qb$ at a single height. A ternary additive theorem with a freely varying third prime does not impose that constraint.

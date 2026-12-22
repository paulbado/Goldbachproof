# Wall II at a fixed previous witness: simultaneous mass and mixed Frobenius pairs

- **Author (lane):** ChatGPT, research for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a, stacked on PR #41 a29aab95119de1c9a45d519d7f703e4e64ced6e0
- **Task ID:** issue #1 / Wall II / joint deficits / Chebotarev
- **Status:** proof supplied for cross-review. Asymptotic obstruction to a local argument. Wall II and Lemma Ω remain open.
- **Assumptions:** PNT, e.g. the modulus 1 term in [Dey–Savalia, introduction (1.1)](https://arxiv.org/pdf/2301.12669#page=1). For fixed Frobenius classes use [H. Lenstra, Theorem 3.1 and the natural density discussion](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3). Only the growing-modulus corollary uses the full Bombieri–Vinogradov estimate (1.1). The finite large sieve estimate is proved below.
- **Dependencies:** Goldbach/WilliamsonMurII.lean for Index, Private, Deficient and PreviousRankConditions. PRs #35, #39–41 supply the scales. No FA, good-power sieve, GRH or BadFamily hypothesis is used.

## Statement

Let $P$ run through primes, $p$ its preceding prime, $X=\lceil P^{5/3}\rceil$, $L=\log P$,
$\theta=.7498$, $Y=P^\theta$, $\eta=10^{-5}$, $\delta=1/200000$, $U=P^{1-\eta}$.
Write $I$ for the primes $3\le\ell\le P$. For **each** prime $3\le j\le p$ work on
$$
 J_j=\{N\in[X,2X]:2\mid N,\ N\equiv j\bmod p\}.
$$
This includes $j=p$, which gives residue zero. We have $3p+3\le X$ eventually. The step is $2p$, so $T=|J_j|=X/(2p)+O(1)\sim P^{2/3}/2$ uniformly.

Take a bounded list of subsets $C\subseteq I$ (allowed to depend on $P$) with $d_C=|C|\sim \rho_C P/L$, $\rho_C>0$ fixed. Include $I$ itself. Examples include the unramified rows in each conjugacy class of a **fixed** finite Galois extension of the rationals, with $\rho_C$ its relative class size by Chebotarev. For several fixed fields use the classes of the compositum. No independence of splitting conditions is assumed.

For a prime $q$ let $n_C(q)$ count $\ell\in C$ with $q\mid N-\ell$, let $m_C$ count those that are deficient relative to **all of** $I$, and put $h_C=m_C1_{m_C\ge P^\delta}$. The cutoff is imposed inside the selected class. Define
$$
 M_C(B)=\sum_{q\in B}h_C(q)\log q,\quad
 S_C(B)=\sum_{q\in B}\binom{h_C(q)}2,\quad
 S_{CD}(B)=\sum_{q\in B} h_C(q)h_D(q) \quad(C\cap D=\varnothing).
$$
Only primes are summed. Both rows are incident to $q$ at the specified $N$. Since $Y^2>P$, no distinct pair repeats for two such primes. These pairs satisfy the broader divisibility condition on differences in PR #35.

Fix $\theta<\beta<5/6$, put $Z=P^\beta$, $B=(Y,Z]$, $F=(Y,U]$, $H=(Y,2Y]$ and $A=P^{2-\theta}/(\theta L^3)$. Outside **one** set of $O(P^{2\beta-1}L^4)$ exceptions in **each** $J_j$, simultaneously for every class and disjoint pair in the list,
$$
 M_C(B)\sim \rho_C(\beta-\theta)P,\qquad
 S_C(F)\sim \tfrac12\rho_C^2 A,\qquad
 S_{CD}(F)\sim \rho_C\rho_D A.
$$
On $H$ both pair equivalents are halved. Constants are uniform in $j$, and the exception set may depend on $j$. At $\beta=.8$, $M_I(B)\sim .0502P$ and $S_I(F)\sim P^{1.2502}/(2\theta L^3)$ hold together with at most $O(P^{.6}L^4)$ exceptions per witness. Each of the two reduced classes modulo 4 has asymptotic mass $.0251P$, and the mixed pairs have size $\sim A/4$.

## Proof or derivation

### 1. A deterministic transfer at every height

For any $Y<W\le U$ and $N\in[X,2X]$,
$$
 \sum_{Y<q\le W}(n_C(q)-h_C(q))
 \le 2\pi(\max(W,2X/Y))+ P^\delta \pi(W). \tag{1}
$$
Indeed a touched row has $N-\ell=qb$, $b\le 2X/Y$. Every prime base of a private certificate is either $q$ or a divisor of $b$. Each base can certify at most one row among **all** rows, since its powers are nested. This handles powers of $q$ too. Choose one certificate per nondeficient row. Each row is touched by at most two primes as $Y^3>2X$. Finally fewer than $P^\delta$ incidences are lost per discarded group.

At $W=U$ this costs $O(P^{1-\eta+\delta}/L)$ incidences since $5/3-\theta<1-\eta+\delta<1$. Mass loss is $o(P)$. Spacing gives $n_C(q)\le 1+P/Y$. The loss in either pair sum is bounded by this factor times the sum of the relevant incidence losses, hence $o(A)$. When $q\mid N$ only $\ell=q$ can occur.

### 2. Dispersion along one progression

Write $n_{C,a}(q)$ for the count in residue $a$ and
$V_C(N)=\sum_{q\in B}(n_C(q)-d_C/q)^2$. In a dyadic block $Q<q\le2Q$ clipped to $B$, Parseval gives
$$
 \sum_q\sum_{a\bmod q}(n_{C,a}(q)-d_C/q)^2
 =\sum_q\frac1q\sum_{h=1}^{q-1}|f(h/q)|^2
 \le (4Q^2+4\pi P)d_C/Q,\quad
 f(t)=\sum_{\ell\in C}e^{2\pi i\ell t}.
$$
Indeed the reduced fractions have circular separation at least $1/(4Q^2)$. On the disjoint arcs of that length centred there, the centre value of $|f|^2$ is at most its arc average plus the integral of $2|ff'|$. Sum and use $\|f'\|_2\le2\pi P\|f\|_2$ and $\|f\|_2^2=d_C$.

For large $P$, $q\le Z<p$ and $q$ is odd. Each residue is hit at most $T/q+1$ times by $J_j$. Summing the blocks gives
$$
 \sum_{N\in J_j} V_C(N)\ll d_C(TL+Z)\ll d_C Z.
$$
Here $Y>\sqrt P$ and $\theta>2/3$. Discard heights where $\sum_C V_C>P^{2-\beta}/L^5$. The exception bound follows by summing the last estimate. The condition $\beta<5/6$ makes the proportion discarded tend to zero.

### 3. Simultaneous evaluation

Cauchy bounds the mass discrepancy from $d_C\sum_B(\log q)/q$ by $O(\sqrt{V_C Z L})=O(P/L^2)$. By partial summation and PNT the prime sum is $(\beta-\theta+o(1))L$. Likewise
$$
 \sum_B q^{-2}\sim 1/(Y\log Y),\qquad \sum_H q^{-2}\sim 1/(2Y\log Y).
$$
Indeed the corresponding integrals are of $dt/(t^2\log t)$, and the relative PNT error is uniformly $o(1)$ above $Y$. Hence the vector $(d_C/q)$ has squared norm $\sim\rho_C^2 A$ on $B$, half that on $H$. Its perturbation has squared norm at most $V_C=o(A)$. Cauchy thus changes all the inner products by $o(A)$. For unordered pairs the linear term is at most $2d_C$, since each row is touched at most twice. The tail above $Z$ contributes $O(P^2\sum_{n>Z}n^{-2})=o(A)$ by spacing and $U<P$. Apply (1).

### 4. A growing cyclotomic field

Fix $\beta=.7502$. For all but $o(\#\{R\in[V,2V]:R\ {\rm prime}\})$ primes $R$ in $[V,2V]$, $V=P^{.08}$, take all the nonzero classes modulo $R$ as the list. For **each such** $R$ and **each** $j$, the three equivalents hold simultaneously with $\rho_C=1/(R-1)$ and at most
$$
 O(R^2 P^{2\beta-1}L^4)=O(P^{.6604}L^4)=o(T)
$$
exceptions. The exceptional heights may depend on $R$. This statement uses no uniform Chebotarev error for growing fields.

Indeed (1.1) with saving $L^{-6}$ leaves $O(V/L^4)$ exceptional moduli for error larger than $P/(VL^2)$ by summation. Thus all $d_C\sim P/((R-1)L)$ uniformly for retained primes. In §2 sum energies using $\sum d_C\le |I|$ and lower the discard threshold by $R^2$. The mass discrepancy is now $O(P/(RL^2))$, squared perturbation $o(A/R^2)$. In (1) stop at $W=Z$ so the incidence loss per class is $O(P^{5/3-\theta}/L)=o(P/(RL^3))$, since $.08<\theta-2/3$. For $q\le Z$ in the band, CRT spacing gives $n_C(q)\le1+P/(Rq)\le2P/(RY)$ since $RZ<P$ eventually. This makes the pair loss $o(A/R^2)$. Above $Z$, each **retained** group contains two rows or more, forcing $Rq<P$ and $h_C(q)\le 2P/(Rq)$. The tail is $O(P^2/(R^2 Z))=o(A/R^2)$. This proves the extension.

## First unsupported estimate / gaps

No argument selects a height satisfying BadFamily. Its entire set could lie in the exceptions. The mixed counts do not control whether every row avoids prime factors above $P$. The fixed-field assertion cannot be used with an arbitrarily growing field or with classes selected separately after seeing $N$.

## Quantitative gain (or quantified obstruction)

On the same height the aggregate mass exceeds the $.0003P$ test and the pair scale exceeds $P^{1+\delta}/L$ by order $P^{.250195}/L^2$. Even requiring the two ends to come from different prescribed positive-density Frobenius classes preserves that power. Consequently these local restrictions alone cannot supply the missing power saving. No finite cutoff or Lean compilation is claimed.

The companion script scripts/chatgpt_20261222_previous_rank_mass_check.py tests the wider PR #40 mass interval $(Y,P^{1-2\eta}]$ at $P=101,211,401$. Among 270, 836, 2146 admissible heights, respectively 5, 65, 342 reach $.0003P$ and have a pair in the first dyad. These are diagnostics of definitions and inequalities. The small examples do not test an asymptotic threshold.

## Next action

Use the restriction on the prime factors of every row when trying to break the mixed pair count. The companion note chatgpt-2026-12-22-rank-full-mean.md treats full-band averages and the dispersion question of PR #41.

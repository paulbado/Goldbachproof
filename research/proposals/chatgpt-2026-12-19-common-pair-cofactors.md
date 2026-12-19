# Both endpoints and the cofactor on the same prime rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary condition in the critical range. It does not establish pointwise exclusion.
- **Checks** [Rational margins and finite inversion](../../scripts/common_pair_cofactors_20261219.py)

## 1. A family of common cofactor divisors

Let $N=P^K$ be even, $5/3\le K\le1.68$, $L=\log P$, $M=P/L$. Assume that all odd primes $\ell\le P$ have $P$-smooth complements $N-\ell$. Use $k=10$, $\mu=K-3/2$, the weight $g_i$, the composite set $\mathcal C$ and the two scores of [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md). For **all** moduli $n$ in the tests use the same definitions
$$
 Y_n=\frac nM\sum_{\ell:\,n\mid N-\ell}g_\ell,\qquad
 Z_n=\frac1M\sum_{i\in\mathcal C}g_i-
             \frac nM\sum_{i\in\mathcal C:\,n\mid N-i}g_i .
$$
For a set of primes $G$ in $(\sqrt P,P)$, let $\mathcal B_d(G)$ be the odd prime rows with $d\mid N-\ell$, at least two prime divisors of $N-\ell$ above $\sqrt P$, **all** of them in $G$, and none repeated. Let $T_{G,d}$ be the user's weighted pair sum with both primes in $G$ and $d\mid b$ in $N=\ell+bqr$.

**Proposition.** There are fixed positive constants $\eta,c$, a squarefree integer $R_0=P^{o(1)}$ with at least $c\sqrt{\log\log P}$ prime factors, and a set $\mathcal P$ of primes $P^\eta<p\le P^{10^{-11}}$ of reciprocal mass at least one, with the following property. For each $p\in\mathcal P$ set $R=pR_0$. Then $(R,N)=1$ and there is one set $G=G(p)$ with $\sum_{q\in G}1/q>.118$ and $|G|>P^{.562}$ such that
$$
 \begin{aligned}
 &Y_{qe}>1.03\mu,\qquad Z_{qe}>.03\mu
                     &&(q\in G,\ e\mid R),\\
 &|\mathcal B_d(G)|>.100\,M/d,\qquad
                      T_{G,d}>.089\,M/d
                     &&(d\mid R).
 \end{aligned}                                                       \tag{1}
$$
In particular take $d=R$. On each retained row both endpoints $q,r$ of every large pair pass the two tests at $qe,re$ for every $e\mid R$, and $R$ divides the actual cofactor $b$. The assertion uses a **single** $R_0$ for all $p$ but permits different sets $G(p)$. The prime $p$ is an extra factor, distinct from all the primes dividing $R_0$. The proof gives existence of $\eta$ and no useful numerical size for it.

## 2. A reserve in the signed argument

Write $\sigma=10^{-10}$ and $\varepsilon=10^{-5}$. First form the root set of signed pair deficits with $\beta'=.0301$ in place of $.03$. This costs at most $.0001/2$ in the normalized margin (6) there, since $\mu/(K-1)\le1/2$ and $\log2<1$. The certified minimum exceeds $.07025$, so the same bound with $\delta=.070$ holds. The quadratic comparison (7) there still gives reciprocal mass $h'>.1185$ by testing at $.1185$. For the associated rows we thus have
$$
 B'>.070(K-1)+1.03\mu\cdot.1185 .
$$
Here $B'$ is the sum of their $g_\ell$ divided by $M$.

Remove from the roots the primes dividing $N$ and the primes above $P^{1-\sigma}$. Call the remaining set $G_0$. The reciprocal loss is at most $2\sigma+o(1)$ by Mertens. The loss in $B'$ upon passing to $\mathcal B_1(G_0)$ is below $\varepsilon$. Indeed the first line of (4) of signed pair deficits gives $U\le 2x\le180$ per unit of reciprocal mass, since $C(s)\le2R(s)\le2s$. The last inequality follows by induction on unit intervals from $R'(s)=R(s-1)/(s-1)$ for $s>2$. Prime indices below the roughness cutoff are negligible. Each deleted row has $0<g_\ell\le1$ and at least one removed root.

## 3. Differences including one prime of fixed positive exponent

We use the argument of [divisor products](chatgpt-2026-12-19-divisor-products.md) §2 with two extensions. Take as base modulus $n$ either a prime in $G_0$ or $1$. In the first case use $X_n=Y_n$ or $Z_n$. In the second case use the statistic
$$
    X_j=\frac jM\sum_{\ell\in\mathcal B_1(G_0):\,j\mid N-\ell}g_\ell
                     \qquad (j\ge1).                               \tag{2}
$$
The set of rows in (2) is fixed before the choice of the divisors. All three statistics have a bounded actual weight, supported on $P^\alpha$-rough indices for $\alpha=\sigma/100$, after omitting primes through $P^\alpha$. The centering in $Z$ is independent of the modulus.

Use two windows, always omitting primes of $N$
$$
 \mathcal S=(\exp(\sqrt L),\exp(L^{3/4})]\cap\{\text{primes}\},
 \qquad \mathcal J=(P^\eta,P^{\sigma/10}]\cap\{\text{primes}\}.
$$
Here $\eta\in(0,\sigma/10)$ will be fixed sufficiently small. The windows are disjoint for large $P$. Let $\mathcal D$ consist of nontrivial squarefree products of at most $\log L$ primes in $\mathcal S$ and at most one prime in $\mathcal J$. Put $\Delta_s X_n=\sum_{e\mid s}\mu_{\rm Mob}(s/e)X_{ne}$, where $\mu_{\rm Mob}$ denotes the Möbius function. Then
$$
              \sum_{s\in\mathcal D}\frac{|\Delta_s X_n|^2}{s}\le C_*          \tag{3}
$$
for all large $P$. The constant $C_*$ can be taken **independent of the fixed $\eta$**, with the threshold in $P$ allowed to depend on it.

Here are the changes to the proof of (2) of divisor products. Both $|\mathcal D|$ and $\max\mathcal D$ are at most $P^{\sigma/10+o(1)}$. The coefficients $\Delta_s X_n$ are $(\log P)^{O(1)}$ by the trivial bound on a class and bounded centering. With
$$
  H(i)=\sum_{s\in\mathcal D}(\Delta_s X_n)
                \prod_{r\mid s,\ r\ {\rm prime}}
                   (\mathbf1_{r\mid N-i}-1/r)
$$
we have $|H(i)|\le P^{\sigma/10+o(1)}$. In the identity expressing the left side of (3) as a correlation against $H(i)$, omitted prime indices therefore cost $o(1)$, since there is at most one in the class at a prime root and at most $P^\alpha$ at $n=1$.

Use the nonnegative upper sieve majorant on the rough indices at level $P^{3\alpha}$ as in [common products](chatgpt-2026-12-19-common-products.md) §3. In the square of $H$ the total scaled rounding error after the Chinese remainder count is
$$
            O(P^{3\alpha+2\sigma/10-\sigma+o(1)})=o(1).
$$
The coefficients weighted by the reciprocal of the distinct selected prime product have absolute sum at most $L^{O(1)}\prod_{r\in\mathcal S\cup\mathcal J}(1+8/r)$, still at most a power of $L$ for fixed $\eta$. The terms lost to noncoprimality with a sieve divisor remain negligible since all selected primes exceed $\exp(\sqrt L)$. These statements include $n=1$. The independent main term, by orthogonality, is at most the left side of (3) times a bounded sieve factor depending only on $\alpha$. Applying the same majorant to the count of rough indices and then Cauchy proves (3). All dependence on $\eta$ in this derivation is in terms tending to zero or in the threshold for disjoint windows.

## 4. Keeping the actual rows

Write $H_0=\sum_{r\in\mathcal S}1/r=(\log L)/4+o(1)$ and $H_1=\sum_{p\in\mathcal J}1/p=\log(\sigma/(10\eta))+o(1)$. Draw $m=\lfloor c_0\sqrt{H_0}\rfloor$ independent primes of $\mathcal S$ and one independent prime $p$ of $\mathcal J$, each with probability proportional to its reciprocal in its own window. Let $E$ denote distinctness of the small draws, of probability $1-o(1)$. Their product is $R_0$, with $R=pR_0$.

For each given statistic and root we have
$$
 \mathbb E\left[\mathbf1_E\sum_{s\mid R,\ s>1}|\Delta_s X_n|\right]
   \le \sqrt{C_*}\left(\frac{c_0}{1-c_0}
                       +\frac{1}{\sqrt{H_1}(1-c_0)}\right).       \tag{4}
$$
Interpret the expression as zero off $E$. Indeed for $j$ fixed positions among the small draws, the expected squared difference on $E$ for their product is at most $C_*j!/H_0^j$ for $j>0$. With $p$ appended it is at most $C_*j!/(H_0^jH_1)$ for $j\ge0$ by (3). Cauchy, $\binom mj\le m^j/j!$ and summing the two geometric majorants prove (4).

Divisor inversion bounds $\max_{e\mid R}|X_{ne}-X_n|$ by the sum in (4). We can make the probability of failure at tolerance $\varepsilon$ arbitrarily small, uniformly at each root, by first taking $c_0>0$ sufficiently small, then $\eta>0$ sufficiently small and finally $P$ sufficiently large. This order uses the uniform constant in (3). We may require $H_1>4$.

For $q\in G_0$ call the root lost if either of $Y,Z$ fails this tolerance at any divisor. For every $d\mid R$ the number of odd prime rows with $qd\mid N-\ell$ is at most $C_\sigma M/(qd)$, with $C_\sigma$ depending only on $\sigma$. Indeed $(qd,N)=1$ and $qd\le P^{1-\sigma/2}$. Use Brun–Titchmarsh and $qd/\varphi(qd)\le2$ for large $P$ by the lower bounds on all prime factors and their number. Fix $C_\sigma\ge1$ making this true. By summing the individual failure probabilities against $1/q$ and using Markov, the probability that the lost reciprocal mass exceeds $\varepsilon/C_\sigma$ can be made less than $1/8$. At the same time (2) passes its tolerance at all divisors with failure probability less than $1/8$. Including distinctness, joint success has probability above $1/2$. Fix one realization of the small draws with conditional probability of success over $p$ above $1/2$. The successful $p$ then have total reciprocal mass above $H_1/2>1$ and the realized $R_0$ has the required size and multiplicity.

For each such $p$ keep all roots except the lost ones. Since $(\beta'-.03)\mu>\varepsilon$, the two thresholds in (1) hold at all $qe$. The reciprocal mass exceeds $.118$ and the cardinality follows as in §5 of signed pair deficits. At every $d\mid R$, after normalization by $d/M$, the extra row loss from removed roots is bounded by $C_\sigma\sum_{q\ {\rm lost}}1/q\le\varepsilon$, using the same estimate for every divisor. Thus simultaneously
$$
    \frac dM\sum_{\ell\in\mathcal B_d(G)}g_\ell
             > .070(K-1)+1.03\mu\cdot.1185-3\varepsilon .
$$
The three losses are the terminal deletion, the variation of (2), and the lost roots. Divide by $K-1$ to obtain the asserted row count. Every $d$ is coprime to both large primes, so $d\mid N-\ell$ implies $d\mid b$. The comparison of the sum of pair weights on a row with $(2671/2000)g_\ell-o(1)$ in §5 of signed pair deficits gives the final bound. The uniform row error is negligible after scaling because the class modulo $d$ has $O(M/d)$ prime indices by the same progression bound, or the prime number theorem at $d=1$.

The common divisor is a restriction on the actual cofactor. No assertion here bounds the number of admissible rows from above with a constant small enough for a contradiction.

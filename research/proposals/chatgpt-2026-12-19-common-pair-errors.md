# A common signed test at many primes with actual pair partners

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II, original weighted pair sum
- **Status** Proposed pointwise implication. A bound ruling out the simultaneous inequalities at every height remains open.
- **Inputs** [Original pair estimate](chatgpt-2026-12-19-original-progression.md) §§2–6, [many balanced groups](chatgpt-2026-12-19-many-balanced.md) §2 including the [Bucić–He–Lee bound](https://arxiv.org/pdf/2610.26686#page=2), [Brun–Titchmarsh](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and Mertens.
- **Checks** [Constants and elementary allocation tests](../../scripts/common_pair_errors_20261219.py)

## 1. What a violation of the original bound would imply

Take a line of the **refined** table in §6 of the original pair estimate. Let $p$ be the largest prime strictly below the real cutoff $P$, $L=\log p$, $I$ the odd primes through $p$, $M=P/\log P$, $D=p^{1-\delta}$ and $a_m$ the signed coefficients of §5 with the replacements of §6.3. Fix an admissible even height $N$, with no assumption that any distribution estimate holds at that height. Write
$$
 m_s(U)=\#\{i\in U:s\mid N-i\},\qquad
 e_s(U)=m_s(U)-|U|/\varphi(s)\quad ((s,N)=1).
$$
Let $C$ be the rows in $I$ containing at least one of the **original** pairs. Both primes in a pair are strictly between $\sqrt P$ and $P$.

**Suppose $T(N,P)\ge\kappa J_c(K)M$.** Then there are $R=\lfloor p^{\delta/4}\rfloor$ disjoint classes $U_1,\ldots,U_R$ of equal size covering $(1-o(1))M$ rows in total. There is one set $E$ of primes $p^{.50001}<q\le D$, coprime to $N$, such that
$$
 \sum_{q\in E}\frac1{q-1}>\frac{\delta}{15000}.
$$
For every $q\in E$ and every class $U$ we have **both**
$$
 \begin{aligned}
 \sum_{\substack{h\le D/q\\(h,N)=1}}
       a_{qh}e_{qh}(U)&>.00009\,\frac{|U|}{q-1},\\
 m_q(C\cap U)&>.166\,\frac{|U|}{q-1}.                      \tag{1}
 \end{aligned}
$$
The left sides are identical across all classes. Since $q>\sqrt P$ for large $p$, each row in the second count supplies a partner prime $r\ne q$ with $qr\mid N-i$. At fixed $q$, partners from different rows, including those of different classes, must be distinct since $qr>P$. In the band through $P^{1.68}$ we can also require **exact** equality of the original weighted pair sums on all classes.

Under the additional hypothesis that all $N-i$ on $I$ have prime factors at most $p$, there is a second version. Set $\sigma=\epsilon^2/25000$ and $R=\lfloor p^{\sigma/5}\rfloor$, with $\epsilon=.32$ on the critical lines. The classes cover more than $.99967|I|$, have equal products and equal original pair sums, and are internally deficient. The prime set may change. This version can use the very same classes as in [the local prime excess test](chatgpt-2026-12-19-positive-prime.md), with the additional coordinates below. The selected primes for those other tests need not be the primes in (1).

## 2. Selecting the classes before testing their excess

In the first version, record the subset counts of all divisible rows and all divisible rows of $C$ for every modulus through $D$. This includes the class size at 1. The logarithm of the number of different subset sums is $O(DL)$. The finite selection lemma of the many-groups note leaves $O(R^3DL)=O(p^{1-\delta/4}L)=o(M)$ rows outside the classes.

In the second version first remove the rows specified in §2 of that note and use all moduli through $Y=p^{1-\sigma}\ge D$, retaining two classes per final group and joining them as in the local prime excess test. Its extra coordinates have logarithmic cost $O(4^H YL)$ with $H=\lfloor(\sigma/10)\log_2 p\rfloor$. The further omitted count is still $o(M)$ because $3\sigma/5+2\sigma/10<\sigma$. The counts involving $C$ are included separately. Its cutoff is $\sqrt P$, whereas the local prime excess test uses $\sqrt p$. Every covered prime power is tracked in the second version.

Here is why one can preserve an exact real-valued pair sum by using only integer coordinates. Separate all pairs on each row according to whether the floor or the affine branch of $c_K$ supplies the value, breaking ties in favor of the floor. When both endpoints are tracked, retain the number on each branch and the degree of each prime on the affine branch. The latter weights sum to the number of affine pairs times $1-aK$ plus the sum of the degrees times $a\log_P q-w_K(\log_P q)$. In the second version all endpoints are tracked. In the first version in the critical band a pair with endpoint $q>D$ has weight exactly $a\log_P r$ for its other endpoint $r$, since $1-\delta\ge.948>1.68-1/a$ with a strict margin, and $\log_P r\le K-\log_P q$. Retain the degree at $r$ in this last category as well. There is at most one top endpoint on the row. The extra logarithmic cost is $O(DL)$ or $O(YL)$ respectively. We need no exact pair-sum matching in the first version outside the critical band.

## 3. Allocating the actual pair sum

Write $V=\bigcup_j U_j$ and $b_q=\sum_{h\le D/q}a_{qh}/\varphi(qh)$, taking coefficients off the coprime support as zero. All supported moduli have exactly one prime $q>\sqrt p$, with $q\le D$. The reference calculation in §6 of the original pair estimate, including the strict checked margins, gives
$$
 \sum_q b_q\le \kappa J_c(K)-.00070+o(1).
$$
For every such prime $q$ coprime to $N$,
$$
  (q-1)b_q\ge g(t_q)+d(t_q)(K-\theta-t_q)-o(1)\ge 1/6-o(1),
                                                               \tag{2}
$$
where $t_q=\log_p q$, $\theta=1-\delta$. Indeed the contribution of each cofactor square with $q\mid k$ is nonnegative in the reference sum by Selberg diagonalization. All its moduli have this same large prime. For the other terms use the inner Mertens sum of §3. For $t\le x=K/2-1/(3a)$, use $K-\theta\ge x$. Beyond $x$, $g$ increases with slope $a>1/3$ up to its plateau, $d\le1/3$, and on a plateau $g\ge1/2$. This proves (2).

For each $q$ assign an amount $A_q$ of actual pair weight from $V$ as follows. Discard $i\mid N$ at cost $o(M)$. Assign zero on rows with no original pair. On rows with at least one original pair and only low endpoints, split the total among them in proportion to the positive parts of the scores $H_q(i)$ of the original pair estimate, using only endpoints in the original range. By its row inequalities their sum covers the total up to $O(1/L)$ per row. In applying those inequalities to just the original endpoints, omitting a factor between $\sqrt p$ and $\sqrt P$ only relaxes the upper bound on the selected small mass. If there is a pair, at least one positive part is nonzero for large $p$ since its weight is at least $1/3$. Every assigned amount is at most $H_q(i)+O(1/L)$ at that incidence.

For an original pair with endpoint above $D$, assign its entire weight to the unique low partner. By §6.1 that weight is covered by the low score plus the corresponding cofactor square times its coefficient, up to $O(1/L)$. Each other square at that prime is nonnegative. Unused low incidences also have score at least $-O(1/L)$. For all these comparisons a row has weight at most 1, since there are at most three endpoints and the three-factor case has three floor contributions. It follows that
$$
 \begin{aligned}
  0\le A_q&\le m_q(C\cap V),\\
  A_q&\le\sum_{h\le D/q}a_{qh}m_{qh}(V)+O(m_q(I)/L),\\
  \sum_q A_q&\ge \kappa J_c(K)M-.00033M-o(M).
 \end{aligned}                                                     \tag{3}
$$
The final error allows the larger deletion in the second version, and indices 2 and possibly $P$. By Brun–Titchmarsh the middle error is $o_\delta(M/(q-1))$ uniformly.

## 4. Keeping many primes with both properties

Select primes with $A_q>|V|b_q+.0001M/(q-1)$. By (2)–(3), $|V|\le(1+o(1))M$ and Mertens, the sum of $A_q/M$ on these primes exceeds $.00070-.00033-.0001\log 2-o(1)$. Removing primes through $p^{.50001}$ costs at most
$$
      2\log(.50001/.49999)+o(1)
$$
by Brun–Titchmarsh and Mertens, using the first inequality in (3). Over $.0002$ remains. Since $m_q(I)/M\le 3/(\delta(q-1))$ for large $p$, this gives the asserted reciprocal mass. On every remaining prime, (2)–(3) give the two strict bounds (1) first on $V$. Divide both by $R$ using the exact equalities of counts, including the counts on $C$. This step introduces no factor of $R$ in an error.

One can also extract a **specific multiplier** $h=h(q)$, common to every class, for which $a_{qh}e_{qh}(U)>0$ and
$$
             \frac{|e_{qh}(U)|}{|U|/\varphi(qh)}\gg L^{-4}.
$$
Indeed $h<\sqrt p<q$, and $|a_{qh}|\ll4^{\omega(h)}$ by the four choices per prime in §5 of the all-moduli calculation and the bounded direct weights. The Euler product for $\sum_{h\le D/q}4^{\omega(h)}/\varphi(h)$ is bounded above by $\prod_{\ell\le p}(1+4\ell/(\ell-1)^2)\ll L^4$. Use the first inequality of (1) and discard terms of the wrong sign. The sign of the actual discrepancy may depend on $h$.

The reduction still allows one exceptional height. In particular the selection argument does not imply that the discrepancies in different classes are statistically independent.

# Two simultaneous excesses for a signed prime-index weight

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** A proposed necessary condition for independent review. The pointwise exclusion remains open.
- **Inputs** Prime-index part of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2, Mertens, and for the final refinement the deletion bounds of [paired rows](chatgpt-2026-12-19-paired-rows.md) §3.
- **Checks** [Constants and finite charging identities](../../scripts/weighted_prime_pairs_20261219.py)

## 1. A score defined before imposing restricted support

Write $N=P^K$ even, $5/3\le K\le2$, $L=\log P$, $M=P/L$, $a=K-3/2$. All index sums in this note are over odd primes $\ell\le P$. Write $t_p=\log_P p$ for primes. Set
$$
 X_\ell=\sum_{p\le\sqrt P}v_p(N-\ell)t_p,\qquad
 g_\ell=K-1-X_\ell,\qquad
 w_\ell=\sum_{p>P,\ p\mid N-\ell}t_p,\qquad
 W=M^{-1}\sum_\ell w_\ell.
$$
For $\sqrt P<q\le P$ prime, put
$$
 m_q=\frac qM\sum_{q\mid N-\ell}1,\qquad
 V_q=\frac qM\sum_{q\mid N-\ell} X_\ell,\qquad
 Y_q=(K-1)m_q-V_q=\frac qM\sum_{q\mid N-\ell}g_\ell .
$$
The reciprocal reference for $Y_q$ is $M^{-1}\sum_\ell g_\ell=a+o(1)$. The weight is signed and depends only on the small part of each complement and the height. Both the definition and the reference apply at every height.

Fix $1<\alpha<1/\log2$. Call $q$ good if $Y_q>\alpha a$. Write $A_\ell$ for the set of primes in $(\sqrt P,P]$ dividing $N-\ell$. Let $\mathcal G_\alpha$ be the indices with $|A_\ell|\ge2$, all members of $A_\ell$ good, and no repeated prime divisor above $\sqrt P$.

**Proposition.** Uniformly in the indicated band,
$$
 \boxed{ W+\frac1M\sum_{\ell\in\mathcal G_\alpha}g_\ell
                 \ge (1-\alpha\log 2)a-o(1). }                  \tag{1}
$$
For $\alpha=1.4$, in particular,
$$
         \frac W{K-1}+\frac{|\mathcal G_{1.4}|}{M}>.0073            \tag{2}
$$
for sufficiently large $P$. At restricted support, $W=0$, so more than $.0073M$ distinct prime rows have at least two good prime divisors. An unordered pair cannot be repeated on two different rows, since its product exceeds $P$.

For each such good divisor $q$ one has $m_q>.35$. More precisely, at least one of
$$
 m_q>1.2,\qquad
 \frac{V_q}{m_q}<\frac12-\frac{K-3/2}{6}\le \frac{17}{36}
$$
holds. Indeed $V_q\ge0$, $a/(K-1)\ge1/4$ and $Y_q/m_q=K-1-V_q/m_q$. Thus a good modulus can have an ordinary prime count if the mean of the small part in that class is sufficiently low. This test does not force both unweighted counts to exceed their reciprocal references.

## 2. The signed covering inequality

The prime-index part of §2 of semiprime indices gives $M^{-1}\sum X_\ell=1/2+o(1)$, including prime powers. The prime number theorem gives the stated reference. Rows with a repeated prime divisor above $\sqrt P$ are $o(M)$ by the same calculation. As all the row weights and multiplicities are bounded, we may omit these rows with an $o(M)$ total error.

For the other rows put $e_\ell=K-\log_P(N-\ell)=O(P^{-2/3}/L)$, which is nonnegative. The exact row identity is
$$
             g_\ell-w_\ell=\sum_{q\in A_\ell}t_q-1+e_\ell .
$$
Let $b_\ell$ count the members of $A_\ell$ that are not good. Then
$$
    g_\ell-w_\ell\le b_\ell g_\ell+
                    \mathbf1_{\ell\in\mathcal G_\alpha}g_\ell+e_\ell.       \tag{3}
$$
When $|A_\ell|\le1$ and $b_\ell=0$, the row identity bounds the left side by $e_\ell$. With $b_\ell=1$ the inequality follows from $w_\ell\ge0$, even if $g_\ell$ is negative. For at least two members, $g_\ell>0$ and either $b_\ell\ge1$ or the row is in $\mathcal G_\alpha$.

Summing the first term on the right of (3) over all rows and dividing by $M$ gives
$$
          \sum_{q\text{ not good}}\frac{Y_q}{q}
              \le \alpha a\sum_{\sqrt P<q\le P}\frac1q
              =\alpha a\log2+o(1).
$$
This proves (1). Use $g_\ell\le K-1$ and $a/(K-1)\ge1/4$ to get (2).

## 3. Retaining the excesses on repeated pairs

If $W=0$, one can keep a subfamily $C\subseteq\mathcal G_{1.4}$ of more than $.0072M$ rows satisfying the following assertions simultaneously. The scores $Y_q$ always refer to **all** prime indices, including the ones removed.

1. All members of $A_\ell$ on retained rows have $P^{.500001}<q\le P^{.999998}$, and each occurs on at least $.00002M/q$ retained rows.
2. Every prime power occurring on any retained row is at most $P^{.999998}$. Every divisor $d\le P^{.999998}$ that occurs divides at least $10^{-6}M/(dL)$ retained rows.
3. For every $q<r$ in $A_\ell$ on a retained row, let $d=(N-\ell)/(qr)$. At least $10^{-6}M/(dL)$ retained rows have the form $N-\ell'=dq'r'$ with **both** large primes good. In particular the same $d$ recurs with distinct unordered pairs.

Indeed $d\le P^{K-1.000002}\le P^{.999998}$. Apply the deletions of §3 of paired rows, now starting with $\mathcal G_{1.4}$. Endpoint and power deletions cost at most
$$
 \left(\frac{16\cdot.000002}{.999998}+8.1\cdot.000001+o(1)\right)M .
$$
Repeatedly delete the rows of a positive count failing one of the three multiplicity thresholds. Each offending prime or divisor can trigger the corresponding rule only once. Summing the thresholds gives an additional cost of at most $(.00002\log2+2\cdot10^{-6}+o(1))M$. These costs sum to less than $.0001M$. Since the second threshold tends to infinity even at the largest allowed divisor, every retained row is internally deficient. Every surviving pair in the third assertion retains both scores by the initial choice of rows.

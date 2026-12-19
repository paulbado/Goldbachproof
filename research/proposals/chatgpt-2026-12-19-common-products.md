# Common residue classes for a prime and products of primes

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Necessary condition for independent review. Pointwise exclusion is open.
- **Inputs** [Common prime moduli](chatgpt-2026-12-19-common-moduli.md), the ordinary upper linear sieve, Mertens and the Chinese remainder theorem.
- **Checks** [Rational margins and the variance identity](../../scripts/common_products_20261219.py)

## 1. Simultaneous tests on every subproduct

Write $L=\log P$, $M=P/L$, $N=P^K$ even, $5/3\le K\le2$. Use $W$, $\nu_q=t_q/q$ and the scores $S_q,T_q$ of the common prime moduli note. For $\sqrt P<n<P$ define $S_n,T_n$ by replacing $q$ by $n$ throughout the score definitions, including $t_n=\log_P n$ and the centering $1/n$. In particular
$$
 m_n=\frac nM\#\{\ell\le P:\ell\text{ odd prime},\ n\mid N-\ell\},\qquad
 S_n=\min(m_n-1.4,D_n,B_n,H_n),\qquad T_n=\min(S_n,L_n).
$$
The score $T_n>.01$ requires all five tests in the **same** residue class, including a deficit on indices with two or three prime factors and an excess on marks with three through eleven factors.

**Proposition.** Suppose $W=0$. For each fixed integer $k\ge1$ and all sufficiently large $P$ there are sets of primes $\mathcal Q,\mathcal A_1,\ldots,\mathcal A_k$ with
$$
 |\mathcal Q|>P^{.5008},\qquad
 |\mathcal A_j|\gg_k (\log P\log\log P)^{1/k}
$$
such that $T_q>.011$ and
$$
             \boxed{\quad T_{q\prod_{j\in J}r_j}>.01\quad}         \tag{1}
$$
for **every** $q\in\mathcal Q$, every $J\subseteq\{1,\ldots,k\}$ and every choice $r_j\in\mathcal A_j$. The same conclusion holds separately with $|\mathcal Q|>P^{.51}$, $S_q>.0402$ and $S_{q\prod_{j\in J}r_j}>.04$.

At $k=1$ this forces one set of $\gg\log P\log\log P$ primes $r$ working for every indicated $q$ at both $q$ and $qr$. At $k=2$ the tests hold at $q,qr_1,qr_2,qr_1r_2$ simultaneously for the whole product of the three sets. Each $q>\sqrt P$ and the added prime factors grow faster than every fixed power of $\log P$ but are $P^{o(1)}$. The result needs no new distribution estimate for prime indices. It concerns residue classes and does not require one index to meet all the congruences. For two primes above $\sqrt P$ the modulus exceeds $P$ and admits at most one index, so these simultaneous individual tests cannot be imposed unchanged there.

## 2. Selecting roots and prime intervals

Set $\sigma=10^{-10}$. Keep root primes $\sqrt P<q\le P$, $q\nmid N$, with $t_q$ at distance at least $\sigma$ **below** the right endpoint of its cell of width $1/40000$, open on the left and closed on the right. This discards $\nu_q$-mass at most $20000\sigma+o(1)$ by Mertens and the bounded number of prime divisors above $\sqrt P$. Use these thresholds.

| Score $V$ | Root threshold $a$ | Final threshold $b$ | $\beta$ |
|---|---:|---:|---:|
| $S$ | $.0402$ | $.04$ | $.010$ |
| $T$ | $.011$ | $.01$ | $.0008$ |

The mass of retained roots with $V_q>a$ exceeds $\beta+10^{-6}$ by a fixed margin. Otherwise the total weighted score would be at most
$$
          a/2+6.31(\beta+10^{-6}+20000\sigma)+o(1)
$$
by the ordinary cap in §4 of common prime moduli. This is strictly below the corresponding $1/12$ or $.0106$ in (1) there. Thus there are more than $P^{.5+\beta+10^{-6}}$ good roots by the ordering argument in that same section.

Define $\theta_j=1-1/(2k)+j/(4k^2)$ for $0\le j\le k$ and take disjoint sets
$$
 \mathcal R_j=\{r\text{ prime}: e^{L^{\theta_{j-1}}}<r\le e^{L^{\theta_j}},\ r\nmid N\},
 \qquad \mu_j=\sum_{r\in\mathcal R_j}\frac1r
      =\frac{\log L}{4k^2}+o(1),\quad
 \pi_j(r)=\frac1{\mu_jr}.
$$
The omitted primes dividing $N$ cost $O(L\exp(-L^{\theta_0}))$ in reciprocal sum. Any product $n=q\prod_{j\in J}r_j$ with $r_j\in\mathcal R_j$ satisfies $n\le P^{1-\sigma/2}$ for all sufficiently large $P$. All such products remain in the same grid cells as $q$ since the sum of the added exponents is $o(1)$. The root grid refines the meshes of widths $1/8000,1/2000,1/10000$ in the tests. Consequently the index weights are identical for all these moduli.

## 3. Extension by a prime in one unused interval

Fix any such $n$ and $j\notin J$. For each component $X$ among $m,D,B,H,L_n$ (the last denotes the eleven-factor test), and every fixed $\eta>0$, we claim
$$
    \sum_{\substack{r\in\mathcal R_j\\|X_{nr}-X_n|>\eta}}\frac1r
                       \ll_{k,\eta}1 .                            \tag{2}
$$
All constants are uniform in the root, its chosen extensions and $N$. Each component up to sign is an actual count multiplied by the modulus and divided by $M$, with a possible reference term independent of the modulus. Its index weight $G(i)$ is bounded by a fixed constant, including for the signed test by the bound in §1 of [rough crossing](chatgpt-2026-12-19-rough-crossing.md). All composite weights are supported on $P^-(i)>P^\alpha$ with $\alpha=\sigma/100$, since even the smallest cutoff exponent in these tests is at least $1/1200000$. The same applies to the prime weight after omitting primes through $P^\alpha$.

Take **any** subset $A\subseteq\mathcal R_j$ and put
$$
 h=\sum_{r\in A}1/r,\qquad
 Y_A(i)=\sum_{r\in A}(\mathbf1_{r\mid N-i}-1/r).
$$
Because $r\nmid n$, the difference of the actual counts gives, up to the component sign,
$$
    \sum_{r\in A}\frac{X_{nr}-X_n}{r}
     =\frac nM\sum_{\substack{i\le P\\ n\mid N-i}}G(i)Y_A(i).     \tag{3}
$$
The omitted small prime indices cost $o(1)$ uniformly here. At most one satisfies the congruence, $|Y_A(i)|=O(L)$ and $n/M\le LP^{-\sigma/2}$.

Write $\mathcal I_n=\{i\le P:n\mid N-i,\ P^-(i)>P^\alpha\}$. We have
$$
    \frac nM|\mathcal I_n|\ll1,\qquad
    \frac nM\sum_{i\in\mathcal I_n}Y_A(i)^2\ll h+o(1).           \tag{4}
$$
Indeed take a nonnegative upper linear sieve majorant $U(i)=\sum_{d\mid i}\lambda_d^+$ for the roughness condition at level $P^{3\alpha}$. Its coefficients are bounded, supported on $d\le P^{3\alpha}$, and $\sum_d\lambda_d^+/d\ll_\alpha 1/L$. Multiply the majorant by $1$ or by the nonnegative polynomial $Y_A^2$. In the expansion let $c$ be the product of the distinct primes selected from $A$, so a repeated selection of $r$ gives $c=r$. The count with $d\mid i$ and $nc\mid N-i$ is $P/(dnc)+O(1)$ for $(d,nc)=1$. Otherwise it is zero by $(nc,N)=1$.

The total rounding error is $O(P^{3\alpha+o(1)})$ before scaling, since $|A|=P^{o(1)}$. After scaling this is $o(1)$ since $3\alpha<\sigma/2$. The missing main terms for noncoprime $d$ also cost $o(1)$ after scaling. Indeed
$$
 \sum_{\substack{d\le P^{3\alpha}\\(d,nc)>1}}1/d
             \ll_k L\exp(-L^{\theta_0}),
$$
and the sum of the absolute polynomial coefficients weighted by $1/c$ is $O(1+h+h^2)$, with $h=O_k(\log L)$. The remaining main term after scaling is $L\sum_d\lambda_d^+/d$ times the expectation of the polynomial under independent indicators of probabilities $1/r$. For the square this expectation is $\sum_{r\in A}(1/r)(1-1/r)\le h$. This proves (4).

By Cauchy the absolute value of (3) is $O_k(\sqrt h)+o(1)$. Apply this first to the set with $X_{nr}-X_n>\eta$ and then to the set with $X_{nr}-X_n<-\eta$. Each has $\eta h\ll_k\sqrt h+o(1)$ and hence bounded $h$, proving (2).

## 4. Simultaneous success and common choices

Take $\eta=10^{-4}/k$. Independently draw one prime from each $\pi_j$. For a given good root and any nonempty subset of the coordinates compare its product with the product obtained by removing its largest coordinate index. Conditional on the remaining draws, (2) bounds the failure probability of any one component by $O_k(1/\log L)$. Take the union over all components and subsets. With probability at least $1-C_k/\log L$ every component changes by at most $\eta$ on every comparison. Thus each score changes by at most $k\eta$ from the root by following the successive removals. This gives (1) since $a-b>10^{-4}$. Take a fixed $C_k\ge1$ valid for every good root.

To get common sets put
$$
 c_k=\frac1{4\cdot10^6(C_k+k)},\qquad
 m=\left\lfloor(c_k L\log L)^{1/k}\right\rfloor.
$$
Draw $m$ samples independently in each window. For each fixed root the probability that the draws are distinct within each window and that **all** tuples of the resulting Cartesian product work is at least
$$
         \left(1-\frac{C_k+k}{\log L}\right)^{m^k}
                     \ge P^{-1/(2\cdot10^6)}.                    \tag{5}
$$
For the first inequality start with one draw per coordinate and expand one coordinate at a time to $m$ draws, requiring distinctness there. Conditional on all other coordinates, if the set of acceptable single draws has probability $x$, the probability of $m$ distinct acceptable draws is at least $(x-m\omega)_+^m$, where $\omega=\max_{j,r}\pi_j(r)\le\exp(-L^{\theta_0})$ for large $P$. Jensen therefore replaces a current lower bound $v$ by $(v-m\omega)_+^m$.

Write $u_j=1-(C_k+j)/\log L$. Inductively the probability after $j$ expansions is at least $u_j^{m^j}$. Indeed
$$
 u_{j-1}^{m^{j-1}}-u_j^{m^{j-1}}
      \ge (\log L)^{-1}u_j^{m^{j-1}-1}>m\omega
$$
for large $P$, since $m^{k-1}/\log L=o(L^{\theta_0})$. This proves the first bound of (5), and the second follows from $\log(1-x)\ge-2x$ for $0\le x\le1/2$.

Sum (5) over more than $P^{.5+\beta+10^{-6}}$ good roots. One realization has more than $P^{.5+\beta}$ successful roots for those same sets of distinct primes, as required.

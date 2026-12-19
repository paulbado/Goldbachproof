# A partner condition at every surviving modulus for the original weight

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed conditional reduction for independent review. The arithmetic upper bound is open.
- **Checks** [Directed constants and deletion tests](../../scripts/deficit_core_20261219.py), [original singles budget](../../scripts/original_kernel_20261219.py)

## 1. A test using the original pair weight

Let $N=P^K$ be even, $5/3\le K\le1.68$, $M=P/\log P$. Write $\ell$ for odd primes through $P$, $q,r$ for primes in $(\sqrt P,P)$, and $t_p=\log_P p$. Take
$$
 a=2671/2000,\quad X_i=\sum_{p\le\sqrt P}v_p(N-i)t_p,\quad
 F_i=1-a X_i,\quad m=1-a/2=.33225,
$$
with $p$ prime. The index set in this note has **fixed** cutoff
$$
 \mathcal C=\{1<i\le P:P^-(i)>P^{1/41},\ 2\le\Omega(i)\le10\}.
$$
Use the two tests
$$
 Y_n^*=\frac nM\sum_{\ell:\,n\mid N-\ell}F_\ell,\qquad
 Z_n^*=\frac nM\sum_{i\in\mathcal C} F_i
              \left(\frac1n-\mathbf1_{n\mid N-i}\right).
$$
The second test uses only composite indices. These signed weights differ from $g_i=K-1-X_i$ in [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md). The intercept is chosen to match the original certificate.

Make a weighted graph on the moduli. A pair $q,r$ is an edge when $qr\mid N-\ell$ for some $\ell$. The index is unique since $qr>P$. Use the weight in the question
$$
 c(q,r)=\max\{1/3,1-a(K-t_q-t_r)-w(t_q)-w(t_r)\},
 \qquad w(t)=(1-a(K-t))_+ .
$$
For a vertex set $H$ let $T_H$ denote the sum of the weights of unordered internal edges, $h(H)=\sum_{q\in H}1/q$, and $D_H(q)$ the sum of weights of all edges from $q$ to vertices of $H$. The exclusion of $\ell=2$ changes the original total by $O(1)$.

**Proposition.** Assume that every $N-\ell$ is $P$-smooth. For each of the following two choices, at all sufficiently large heights there must be a nonempty set $H$ satisfying simultaneously
$$
 \begin{aligned}
 &Y_q^*>\lambda,\quad Z_q^*>\lambda-m,\quad
                   D_H(q)>\lambda\,M/q &&(q\in H),\\
 &T_H/M>\lambda h(H)+b,\quad h(H)>h_0,\quad T_H/M>B_0 .
 \end{aligned}                                                       \tag{1}
$$

| $\lambda$ | Required $Z_q^*$ | $b$ | $h_0$ | $B_0$ |
|---:|---:|---:|---:|---:|
| .34 | $>.00775$ | .05567 | .111 | .093 |
| .42 | $>.08775$ | .00022 | .056 | .0237 |

The sets need not coincide. In the second line each retained modulus must have more than $.42M/q$ distinct partners in that very set because $c\le1$. Also its weighted average degree, normalized by $M/q$ and averaged with weights $1/q$, exceeds $.84$, by double counting. The minimum and average constraints have different constants.

In particular one may take just the single composite selector
$$
                    G=\{q:Z_q^*>.08775\}.
$$
A pointwise upper bound $T_G/M\le .42h(G)+o(1)$ would exclude the counterexample in this range. Another sufficient result would be that successive deletion of vertices of degree at most $.42M/q$ from this induced graph leaves an empty set. Neither assertion has been proved. The tests and the graph refer to the **same height** throughout.

## 2. Transfer of the new weight

For every subset $Q$ of moduli one has
$$
 \sum_{q\in Q}\frac{Y_q^*-m-Z_q^*}{q}<.00085+o(1).                  \tag{2}
$$
Apply (3) and (4) of signed pair deficits at $x=41$ and $k=10$. Their proofs work at this fixed cutoff since $d_2 x\ge6.56$ and $d_1 x\ge9.02$. With the same notation $U,D,R=R(41),V=\sum_{j>10}R_j(41)$ there, the cost for the full rough set is at most
$$
                 h(Q)\big(U-R+(a/2)(R-D)\big)+o(1).
$$
The tail reference after removing $\Omega(i)>10$ costs $m V h(Q)$. On a negative term involving a modulus the actual tail costs at most $aX_i/(2K-1)$, since $F_i=a g_i+1-a(K-1)\ge a g_i$. Such a row has at most one modulus. By (3) of that note, (2) follows from
$$
      \log 2\left(U-R+(a/2)(R-D)+mV\right)+a V/(4K-2)
                      <.00085 .
$$
The checker gives an upper enclosure $.000849495$, using $K=1.68$ for the sieve functions and $K=5/3$ in the last denominator. In particular (2) is valid even when $Q$ is chosen after evaluating both scores.

## 3. A row charge followed by deletion

Under restricted support discard $o(M)$ prime rows with a repeated prime above $\sqrt P$ and the at most one row divisible by the endpoint $P$ if it is prime. Let $A_\ell$ denote the large prime divisors of $N-\ell$. For **any** initial vertex set $G$, put $b_\ell=|A_\ell\setminus G|$. The row inequality is
$$
 F_\ell-\sum_{q\in A_\ell}w(t_q)
       \le b_\ell F_\ell+\sum_{\{q,r\}\subseteq A_\ell\cap G} c(q,r)+o(1).
                                                                    \tag{3}
$$
If there are zero or one large factors, $F_\ell\le\sum w+o(1)$ from $\log_P(N-\ell)=K-o(1)$. When the single factor is outside $G$, its charge $b_\ell F_\ell$ covers the left side even for negative $F_\ell$. With at least two large factors we have $X_\ell<K-1$, hence $F_\ell>0$. One missing endpoint then suffices. If all endpoints are retained, use the defining second entry of $c$ for two factors and $3\cdot(1/3)=1$ for three.

Averaging the left side gives at least $1-.70779636-o(1)$ by the H++ line of the [original kernel calculation](chatgpt-2026-12-19-original-kernel.md). In brief, the small-factor mean is $1/2+o(1)$ and the medium-prime cost is bounded using the profile $12/(5-K-2t)$ on the support of $w$. Its product with $w$ has derivative in $K$ with sign $1-a(5-3t)<0$ there, so the initial endpoint suffices. The same profile follows from the absolute estimate in §2 of [unweighted prime pairs](chatgpt-2026-12-19-unweighted-prime-pairs.md). The exceptional rows can be restored in signed sums with an $o(M)$ error since their multiplicities and weights are bounded.

Take $G=\{q:Y_q^*>\lambda,\ Z_q^*>\lambda-m\}$. On the complement charge $Y_q^*\le\lambda$ directly. On the rest of the complement use (2) once. Equations (2) and (3) yield
$$
          \frac{T_G}M-\lambda h(G)
              > .29135-\lambda\log2-o(1).                         \tag{4}
$$
The same inequality holds with just the composite selector at the same threshold, applying (2) on its whole complement. The checker uses the directed estimate on the sieve cost before rounding, giving a budget above $1-.70779636-.000849495$ in all threshold tests.

Delete successively any vertex $q$ of current weighted degree at most $\lambda M/q$. The functional $T_H/M-\lambda h(H)$ cannot decrease since deletion removes exactly $D_H(q)$ edge weight. The empty set would have value zero. Thus the process stops at a nonempty set with all the pointwise degree conditions and the stated excesses. The two endpoint scores remain computed on all indices.

It remains to bound the possible reciprocal mass from below. For any induced set the argument giving (7) of signed pair deficits also applies to the edge weights $c$ themselves. If both exponents are at most $K-1$, then $c\le1-a(2-1.68)=.57264$. Otherwise use $c\le1$. The two limiting levels $.076,.16$ give
$$
             T_H/M\le\max(.57264/.076,1/.16)\, h(H)^2+o(1).
$$
The coefficient is below $7.535$. The difference of this last quadratic and the lower line in (1) is negative at $0$ and $h_0$ in each case. Convexity gives $h(H)>h_0$, then (1) gives the claimed $B_0$. These bounds count actual prime rows as well, since on a three-factor row each pair has $K-t_q-t_r>1/2$, hence weight $1/3$, so the sum on one row is at most one.

## 4. The partner condition after restricting the cofactor

One can require a version of the second line of (1) on every divisor of a common integer. Use the windows, $R_0$, $\mathcal P$, $R=pR_0$ and positive constants as in [common pair cofactors](chatgpt-2026-12-19-common-pair-cofactors.md), allowing new choices. For each such $R$ there is one root set $G_R$ with
$$
               Y_{qe}^*>.42,\qquad Z_{qe}^*>.08775
                  \qquad(q\in G_R,\ e\mid R).
$$
For **each** $d\mid R$ retain edges only if $d\mid (N-\ell)/(qr)$. With this restriction denote the edge and degree sums by $T_{H,d}$ and $D_{H,d}(q)$. There is a nonempty subset $H_d\subseteq G_R$ such that
$$
       \frac{d}{M}T_{H_d,d}>.42 h(H_d)+.00012,\qquad
       D_{H_d,d}(q)>.42\,\frac{M}{qd}\quad(q\in H_d).               \tag{5}
$$
The subsets $H_d$ are allowed to vary with $d$. No uniform pair estimate at a fixed cofactor is invoked.

Indeed first take both root tests at threshold $\lambda=.4201$ in (4). The initial excess over $\lambda h(G)$ exceeds $.00016$ with fixed margin using the unrounded constants. Remove the terminal moduli and those dividing $N$ as in §2 of common pair cofactors. The loss is below $10^{-5}$ since the edge mass per row is at most one. In (2) of that note use as actual weight on each prime row the total weight of internal pairs of the remaining root set on that row, fixed before the random choices. This lies in $[0,1]$. For the two endpoint tests use $Y^*,Z^*$, which have bounded weights and the same rough support properties needed in §§3–4 there. The difference estimate and sampling argument therefore give the same tolerance $10^{-5}$ in the normalized weighted row sum at every divisor, with a further loss at most $10^{-5}$ from discarding unsuccessful roots by Brun–Titchmarsh. Since the thresholds had reserve $.0001$, the indicated root tests hold on the remaining common set. Every divisor of $R$ is coprime to the large factors, identifying the restricted edge weight with the contribution from rows divisible by that divisor. Deletion at the new threshold $.42 M/(qd)$ now gives (5) separately for each $d$.

Thus a counterexample must support large internal degrees even after these restrictions. An arithmetic estimate excluding those degrees on all nonempty surviving sets would close this range. The level estimates used above currently give only the quadratic upper bound at $d=1$.

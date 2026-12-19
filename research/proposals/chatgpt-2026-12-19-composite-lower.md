# A direct lower bound for composite pair incidences

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 4f4cecac1c777b1546984be3714b102cb1546784 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed arithmetic lower bound for independent review. The gap to the sufficient lower estimate remains open.
- **Checks** [Directed constants and joint integration](../../scripts/composite_lower_20261219.py), using [the original kernel check](../../scripts/original_kernel_20261219.py) for the left endpoint.

## 1. Lower bounds without a support assumption

Use the full vertex set and exactly $B=B_V$ and $R=R_V$ of [composite pair cuts](chatgpt-2026-12-19-composite-pair-cuts.md) §1. Thus $B$ counts weighted incidences on indices with two through six prime factors, with roughness $1/53$ on the lower triangle and $1/28$ elsewhere. The normalization is $M=P/\log P$ and $R=26.968J_L+14.472J_U$. Throughout $N=P^K$ is even and $5/3\le K\le1.68$. No hypothesis on the prime factors of $N-\ell$ at prime indices is imposed.

Define $B_{28}$ by keeping the same weights and multiplicities but using the common exponent $1/28$ on both triangles. Write $B_{28,\mathrm{all}}$ for this variant with every multiplicity at least two. Put $R_{28}=14.472(J_L+J_U)$ and $R_{28,\mathrm{all}}=14.720(J_L+J_U)$. Both coefficients round down their corresponding rough composite masses.

**Proposition.** On the distribution estimates of [pair values](chatgpt-2026-12-19-pair-values.md) §§1–4, [grouped dual](chatgpt-2026-12-19-grouped-dual.md) §§1–2 and [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), for all sufficiently large $P$,
$$
 \begin{aligned}
 B&>.580 R+.0006,\\
 B_{28}&>.648R_{28}+.0003,\\
 B_{28,\mathrm{all}}&>.718R_{28,\mathrm{all}}+.0002.
 \end{aligned}
$$
These are lower bounds on actual composite incidences. The [improved sufficient ratios](chatgpt-2026-12-19-triangle-transfer.md) are $.956,.947,.931$, respectively. The three ratios have different denominators or different populations.

The proof reduces the lower-triangle weights on triples, counts all rough indices by the lower sieve, then subtracts prime and high-multiplicity rows together using a mixed second moment. The downweighting applies only to the lower estimate.

## 2. A quadratic majorant for what must be subtracted

Put $a=2671/2000$ and $t_p=\log_P p$. On a feasible pair with coordinates $u,v$ and $w=K-u-v$ set
$$
 g_K(u,v)=\begin{cases}
 c_K(u,v),& w<1/2,\\
 .253+.44(.68-w),&w\ge1/2.
 \end{cases}
$$
This is nonnegative and at most the original $c_K$, since $.253+.44\cdot.18<1/3$. Altered pairs have both coordinates below $K-1$. For a fixed small $\eta>0$ and a row $1<i\le P$, use the distinct prime factors of $N-i$ to define
$$
 x=\sum_{\eta<t_p\le1/4-\eta} t_p,\qquad
 y=\sum_{1/4<t_p\le1/2-\eta} t_p,\qquad
 F(x,y)=1.02665-1.681x-.38945y+1.12x^2 .
$$
Write $m_i$ for the sum of $g_K$ over the unordered distinct prime pairs from $(\sqrt P,P)$ dividing $N-i$. We claim
$$
                              m_i\le F(x,y).                         \tag{1}
$$
Write $A=1.02665$, $b=1.681$, $c=.38945$ and $D=1.12$. For any $x+y\le h$ we have
$$
       F(x,y)\ge A-ch-(b-c)^2/(4D).
$$
This is positive at $h=1.68$, proving (1) when there is no pair. If exactly two distinct vertices occur, $x+y\le w\le.68$. Taking $h=.68$ gives $F>1/3$. Also
$$
       F(x,y)-(1-a(x+y))\ge A-1-(b-a)^2/(4D)>0.
$$
This covers the pair, even with repeated factors.

For three vertices let $X=K-t_q-t_r-t_s$. We have $x+y\le X\le.18$. Each effective $w$ is $X$ plus the unused vertex coordinate, so each exceeds $1/2$ and their sum is $K+2X\ge1.5+3X$. Thus
$$
             m_i\le.9966-1.32X\le.9966-1.32(x+y)\le F(x,y).
$$
The last inequality follows by completing the square with $A-.9966-(b-1.32)^2/(4D)>0$. Four vertices are impossible. The same proof allows factors outside the vertex range.

## 3. The second moment on rough classes

Let $\mathcal R_j=\{1<i\le P:P^-(i)>P^{1/28},\ \Omega(i)=j\}$ and $R_j=R_j(28)$ as in [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md) §2. For each fixed $j$ with $1\le j\le28$, in units of $M$,
$$
 \begin{aligned}
 \sum_{\mathcal R_j}1/M&=R_j+o(1),\\
 \sum_{\mathcal R_j}x/M,\quad\sum_{\mathcal R_j}y/M
       &=(1/4+O(\eta))R_j+o(1),\\
 \sum_{\mathcal R_j}x^2/M&=(3/32+O(\eta))R_j+o(1).                  \tag{2}
 \end{aligned}
$$
All limits in $P$ are taken before $\eta\downarrow0$. The first moments, and the diagonal terms of the second moment with a bounded extra factor $t_p$, follow from the same proof as for the first powers in that note. The diagonal integral is $\int_0^{1/4} t\,dt=1/32$ in the limit. The ordered off-diagonal integral is $(1/4)^2=1/16$.

For clarity, the off-diagonal involves moduli $p p'$ for distinct primes with $\eta<t_p,t_{p'}\le1/4-\eta$. At prime indices these are below $P^{1/2-2\eta}$ with bounded multiplicity, so maximal Bombieri–Vinogradov applies away from prime factors of $N$. The cost of restricting the prime indices to the given rough set is negligible by bounded row weight. For all classes the primes $p\mid N$ in this range may be omitted at cost $O_\eta(P^{1-\eta})$ rows, since then $p\mid i$. The associated reciprocal sums are negligible.

For $j\ge2$ use the same multiplicative rectangles and bounded factorization coefficients as in signed pair deficits §2. Equivalently, one may include all labelled factorizations, divide by $j!$ and discard multiple-factor errors of total $o(M)$ by bounded row weight. The two polynomial lengths $U,V'$ are each at least a fixed positive power of $P$, with $UV'\le P$ up to constants. The rectangles crossing the product boundary contribute a vanishing normalized error as the relative width tends to zero. For $p\asymp Q,p'\asymp Q'$ the contribution from primitive characters modulo $p p'$ on one rectangle is bounded by a constant times
$$
      \frac{\sqrt{((QQ')^2+U)((QQ')^2+V')UV'}}{QQ'} .
$$
This follows by Cauchy and the multiplicative large sieve with bounded multiplicity of the modulus. It saves a power since $P^{2\eta}\ll QQ'\ll P^{1/2-2\eta}$. For nonprincipal characters of conductor $p$, hold $p'$ fixed, restrict both coefficients to arguments coprime to $p'$, and use the same estimate with $Q$ in place of $QQ'$. The remaining weight $1/(p'-1)$ sums to a bounded amount on a dyad. The other conductor is symmetric. The principal character may drop the coefficient restrictions at cost $o(M)$ in total since a row has at most $j$ prime factors and all displayed primes exceed $P^\eta$. Replacing $1/(p-1)$ by $1/p$ in these main terms is harmless. Mertens gives the stated integrals. This proves (2).

Consequently the total possible weighted contribution at all discarded multiplicities, including the primes, is at most
$$
 \begin{aligned}
 \frac1M\sum_{i\in\mathcal R_1\cup\bigcup_{j>6}\mathcal R_j}m_i
 &\le \left(A-\frac{b+c}4+\frac{3D}{32}\right)
            \left(1+\sum_{j>6}R_j\right)+o(1)\\
 &\le .6140375\cdot1.24822+o(1).                                     \tag{3}
 \end{aligned}
$$
Here and below vanishing errors may be read in the limsup sense. The tail upper bound follows by the same directed trapezoid rule as in signed pair deficits §4.

## 4. Lower sieve on all rough rows

Use the **same** exponent $1/28$ on both sides. This only shrinks the admissible set on the lower triangle. For $u\le v\le K-1$ put
$$
 \begin{aligned}
 d(u,v)&=\max\{.076,.16-u/8,\min(.16,2-2u-v)\},\\
 L(u,v)&=\min\{15.6155,E(28d(u,v))/d(u,v)\},
 \end{aligned}
$$
where $E$ is the lower sieve function of signed pair deficits §3. The first two entries in $d$ follow from pair values since $1-K/2\ge.16$ and $1-11K/20\ge.076$.

For the last entry, it matters that one can work separately by primitive conductor in the proof. In the notation of pair values §2 hold the complementary divisor $e$ fixed and let $P^s$ be the primitive conductor scale. Up to $s=.05$ use the power saving on the normalized integral in §§2–4 of pair values. Its coefficient bounds are uniform in $e$ since the only extra restrictions are coprimality to $eN$, with $\tau(eN)=P^{o(1)}$ still valid up to the larger level. In particular nothing in that integral bound restricts the **product** of conductor and complementary divisor to the old level. The principal term calculation remains unchanged since both primes exceed $P^{.16}$.

For $s\ge.05$ use the grouped dual estimate (2) with its four squared exponents
$$
           2s+K-2,\qquad s+2u+v-2,\qquad v-1,\qquad 2u+2v-1-K-s .
$$
The first two are strictly negative at fixed slack below $\min(.16,2-2u-v)$, the third is at most $-.32$, and the last is at most $3K-5-.05\le-.01$. Dyads crossing the switch can use either proof in a small fixed neighborhood of $.05$. Summing over $e$ uses the same harmonic weight as in hybrid pairs. Thus one has the stated maximum of levels from below. In the upper triangle use limiting level $.16$ as in the earlier argument with an auxiliary mark.

Denote by $J_c$ the total continuous kernel integral and use $J_L,J_U$ also for their integral limits, since Mertens permits this with $o(1)$ error uniformly for the moving boundaries. Then
$$
  \frac1M\sum_{j=1}^{28}\sum_{i\in\mathcal R_j}m_i
   \ge 15.6155 J_U+
        \int_{1/2<u<v<K-1}L(u,v)g_K(u,v)\frac{du\,dv}{uv}-o(1).      \tag{4}
$$

Indeed apply the rectangle proof of composite pair cuts §2 using a smooth minorant of the window, lower step approximations on the retained boxes and the **lower** linear sieve as in signed pair deficits §3. Omitted strips need only be removed from the integral by nonnegativity. For the mark on the upper boxes, the comparison in absolute value by the rough-index variance works in either direction. Work with fixed slack at each level before letting the mesh, slack and trims tend to zero. At level $d$ the lower multiplier is $E(28d)/d$. At $.16$ the recurrence gives a multiplier exceeding $15.6155$, which also justifies the cap on the lower triangle. This proves (4).

Subtract (3) once. The remaining incidences all belong to $B_{28}$, hence also to $B$, with at least their present weights. For $B_{28,\mathrm{all}}$ subtract the prime contribution alone at cost $.6140375+o(1)$ by (1)–(2).

## 5. Joint comparison over the critical interval

Write the desired ratio as $p$, the reference as $rJ_c+sJ_L$ up to $o(1)$, and the mass upper bound for discarded indices as $m$. The three quadruples $(p,r,s,m)$ are
$$
 (.580,14.472,12.496,1.24822),\qquad
 (.648,14.472,0,1.24822),\qquad
 (.718,14.720,0,1).
$$
The corresponding count minus $p$ times its reference is at least
$$
             (15.6155-rp)J_c-\mathcal L_{p,s}-.6140375m-o(1),
$$
where
$$
 \mathcal L_{p,s}=\int_{1/2<u<v<K-1}
        \big((15.6155+sp)c_K(u,v)-L(u,v)g_K(u,v)\big)\frac{du\,dv}{uv}.
$$
Two uniform comparisons avoid sampling $K$.

First $J_c\ge.1281033$. To see this use $J_c=V-\int_{K-1/a}^1 w_K(u)\log(2(K-u))\,du/u$ from [original kernel](chatgpt-2026-12-19-original-kernel.md). Its formulas and integral check give $V'(5/3)>0$ and $V''>-1.9$ on this interval, since $g$ there is bounded by $.47$. The derivative of the negative integral is at least
$$
          (a\cdot.287-.11/(2/3))\cdot.068>.95(1.68-5/3).
$$
Here $K-u\ge2/3$, $w_K<.11$, the integration length exceeds $.068$ and the endpoint term vanishes. The resulting linear gain offsets the possible quadratic loss in $V$. Apply the original lower enclosure at $5/3$.

Second $\mathcal L_{p,s}$ is largest at $K=1.68$. Put $z=K-1.5$, $u=.5+z h$, $v=.5+z k$ on the fixed triangle $0<h<k<1$. The Jacobian factor $z^2/(uv)$ increases and $L(u,v)$ decreases weakly, since $E(t)/t$ is nondecreasing. The integrand in parentheses is nonnegative by the cap on $L$. If $h+k>1$ then $w=.5+z(1-h-k)<.5$ and $c_K=g_K$ increases weakly with $z$ because both single weights vanish. If $h+k\le1$ then $c_K=1/3$ and $g_K$ decreases weakly with $z$. This proves the comparison.

For $K=1.68$ integrate over the full lower square, sorting the two arguments of $L$ and dividing by two. On each of $1512^2$ rectangles the checker takes the upper corner for $c_K$, the lower corner for $g_K$, the upper corner for a lower bound on $L$, and the lower corner for an upper bound on $1/(uv)$. Both pair weights are nondecreasing in each coordinate, including the jump of $g_K$. The level grid uses integer indices $28d\cdot7200$. The constant $.076$ is rounded down to this grid and the other affine data at the corners are exact. The earlier directed lower table then gives an enclosure for the capped multiplier. All products use directed integer rounding. The resulting reserves exceed $.0006441$, $.0003974$ and $.0002294$ respectively. This proves the proposition. The method still allows the deficits required by the restricted-support hypothesis.

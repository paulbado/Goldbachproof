# A test on composite indices with at most six prime factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Arithmetic reduction proposed for independent review. The required lower bound on composite incidences remains open.
- **Checks** [Directed sieve and budget comparisons](../../scripts/composite_pair_cuts_20261219.py)
- **Inputs** [Original kernel](chatgpt-2026-12-19-original-kernel.md), [pair values](chatgpt-2026-12-19-pair-values.md), [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md). The five-factor variant additionally uses [hybrid values](chatgpt-2026-12-19-hybrid-values.md).

## 1. A sufficient lower estimate with no prime-index test

Let $5/3\le K\le1.68$, $N=P^K$ even and $M=P/\log P$. Use the original kernel $C_{qr}=c_K(\log_P q,\log_P r)\mathbf1_{qr\le N}$ on distinct primes $\sqrt P<q,r<P$, with zero diagonal. Write $V$ for all these vertices. Keep the original $a=2671/2000$. Split the feasible unordered pairs into

- $L$ if both primes are at most $P^{K-1}$,
- $U$ otherwise.

Write $J_L(H),J_U(H)$ for sums of $C_{qr}/(qr)$ over the corresponding pairs in a set $H$, $J_H=J_L(H)+J_U(H)$ and $h(H)=\sum_{q\in H}1/q$. Put
$$
 \mathcal I(x,k)=\{1<i\le P:\ P^-(i)>P^{1/x},\ 2\le\Omega(i)\le k\}.
$$
Here $P^-$ is the smallest prime factor and $\Omega$ counts factors with multiplicity. For the main test use $(x_L,x_U,k)=(53,28,6)$. Define
$$
 \begin{aligned}
 B_H&=\frac1M\sum_{s=L,U}\ \sum_{\{q,r\}\subset H,\ \{q,r\}\in s}
 C_{qr}\sum_{i\in\mathcal I(x_s,k)}\mathbf1_{qr\mid N-i},\\
 R_H&=26.968 J_L(H)+14.472 J_U(H),\qquad D_H=R_H-B_H .
 \end{aligned}                                                        \tag{1}
$$
The two constants round **down** the respective reciprocal predictions per unit of $J_s$. In particular, $D_H$ is a conservative deficit. All three quantities in (1) use only composite indices and the candidate prime moduli. A pair has at most one index because $qr>P$. For disjoint sets use $D(A,B),J(A,B)$ for the corresponding cross terms, counted once.

**Proposition.** Write $W=M^{-1}\#\{\ell\le P:\ell\text{ odd prime},\ P^+(N-\ell)>P\}$, using the largest prime factor $P^+$. This is a normalized count, with no logarithmic weight. At every such height, for sufficiently large $P$, the stated analytic inputs give
$$
  \boxed{\, W+D_V>.0808,\qquad W+.9613R_V-B_V>.0001 .\,}
$$
In particular suppose that every $N-\ell$ for an odd prime $\ell\le P$ is $P$-smooth, so $W=0$. Then
$$
 \boxed{\quad D_V>.0808,\qquad B_V<.9613R_V-.0001.\quad}              \tag{2}
$$
Thus either $B_V\ge R_V-.0808-o(1)$ or $B_V\ge .9613R_V-o(1)$ would suffice to contradict this support hypothesis. The strict limiting margins are given below. The second comparison asks to retain just over $96$ percent of the rounded prediction. No upper bound for the original prime-pair sum is assumed here.

There is also a set $H\subset V$, $h(H)>.00783$, satisfying
$$
 \begin{aligned}
 D_H&>.060h(H)+.25J_H+.01h(H)^2,\\
 D(A,B)&\ge .25J(A,B)+.02h(A)h(B) &&(A\sqcup B=H),\\
 qD(\{q\},H\setminus\{q\})&\ge .060+.25\sum_{r\in H}C_{qr}/r
                               &&(q\in H).
 \end{aligned}                                                        \tag{3}
$$
Every nontrivial cut has positive prediction and a strictly positive deficit, even if one side is a single prime. It suffices to find one violating cut in each candidate set of the indicated mass.

The remainder of the argument derives (2) and (3), gives a version restricted to the composite-selected roots of [full-band cuts](chatgpt-2026-12-19-full-band-cuts.md), and gives an alternative test with only five factors for $K\le1.67$.

## 2. Upper sieve on the union of prime and composite rows

Write $T_H$ for the weighted sum on odd prime indices with both vertices in $H$. We claim, uniformly for arbitrary $H$ and **without** the smoothness hypothesis, that
$$
           T_H/M+B_H\le 30.362 J_L(H)+15.828 J_U(H)+o(1).             \tag{4}
$$
Here enlarging the composite class has the correct sign. On each side keep **all** indices with least factor above $P^{1/x_s}$, including the prime indices there. The smaller prime indices contribute $o(M)$ by bounded pair multiplicity. Indices sharing a factor with $N$ cost $O(P^{1-1/x_s})$ on that side since only boundedly many prime divisors of $N$ can exceed $P^{1/x_s}$. All following bounds refer to the remaining indices.

Use a smooth majorant of $[0,1]$ with integral tending to one on the scale $i/P$. Work first on boxes separated by a fixed $\tau>0$ in exponent coordinates from $1/2$, $1$, the transition at $\max(t_q,t_r)=K-1$ and the product boundary $t_q+t_r=K$. The coefficient on each of the two primes is its membership indicator in the observed set $H$ and its own box. The available levels on these boxes are

| Region | Limiting level used | Reason |
|---|---:|---|
| $L$ | $.076$ | $1-11K/20\ge .076$ by pair values §1 |
| $U$ | $.16$ | $1-K/2\ge .16$ by the first region of hybrid pairs, with an auxiliary prime |

Use each level from below with fixed slack. In $U$ mark primes $f\nmid N$ with a smooth weight $g(t_f)$ as in §3 of signed pair deficits. Take the support in $(\alpha,\omega)$, with $0\le g\le1$, $g=1$ on $[2\alpha,\omega/2]$ and $\omega<\min(\tau/4,1/(5x_s))$. Write $N-i=bfqr$ and name the larger prime $q$. The free length has a positive power of $P$ to spare. Both $q$ and the length of $br$ exceed $P^{K-1}$ by fixed powers. This is precisely the marked first-region estimate with arbitrary separated coefficients. In $L$ write $N-i=bqr$ and use the unmarked distribution estimate. These inputs handle the mass of the actual products in the short window.

At a sieve divisor coprime to $N$ the density is its reciprocal. The cost of omitting $f$ dividing that divisor in the principal term is power-saving as in the signed transfer. The factor $\varphi(N)/N$ times the product over sieve primes not dividing $N$ is $(1+o(1))e^{-\gamma}x_s/\log P$. The dimension condition follows by comparison with the complete product. Thus the upper linear sieve at cutoff $P^{1/x_s}$ and limiting level $d$ gives the multiplier
$$
              C(dx_s)/d,\qquad C(v)=2\sum_{j\ {\rm odd}} R_j(v)
$$
against the observed reciprocal sums, where $R_1(v)=\mathbf1_{v\ge1}$ and $R_j(v)=\int_{j-1}^{v-1}R_{j-1}(t)\,dt/t$ for $v\ge j$, zero below $j$. See signed pair deficits §§2–3 for the normalization and the sieve inputs. The mark adds a factor $A=\int g(t)\,dt/t$ in $U$.

To remove that factor on the actual rows use the mean $A+o(1)$ and variance at most $A+o(1)$ of the mark on the full rough index set. This is the largest-prime decomposition and maximal Bombieri–Vinogradov calculation in §3 of signed pair deficits. The largest index factor has summation length $P/m\ge P^{1/x_s}$, while the moduli from the two marks are below $P^{2\omega}<(P/m)^{.4}$. The unmarked count and the marked count divided by $A$ differ, in units of $M$, by $O_{x_s}(A^{-1/2})+o(1)$ by Cauchy applied once **after** aggregating the boxes, since a row has bounded weight. Let $\alpha\downarrow0$ after the height limit.

The discarded strips at a single coordinate have cost $O_{x_s}(\tau)+o(1)$ by the first bound in (4) of signed pair deficits on all rough rows, including its terminal argument, and bounded partner multiplicity. For the product boundary, the cofactor is at most $P^\tau$. Apply the same variance bound with a separate mark supported above $2\tau$ and below $1/(5x_s)$. Its mean tends to infinity as $\tau\downarrow0$ and the mark vanishes on those rows. These bounds allow removal of every trim.

The weight $c_K$ on retained rectangles is handled by upper step approximations on finer fixed meshes. One can count ordered pairs and divide by two, using both independent coefficient sequences even on overlapping boxes. Equal labels can be included in the positive upper estimate on diagonal boxes, whose reciprocal product masses sum to a vanishing quantity as the mesh goes to zero. All errors are additive and uniform in $H$. This proves (4) by the following rounded comparisons. The reference is $\sum_{j=2}^k R_j(x)$ by the same rough-index formula.

| $d$ | $x$ | $k$ | Upper bound for $C(dx)/d$ | Lower bound for the composite reference |
|---:|---:|---:|---:|---:|
| .076 | 53 | 6 | 30.362 | 26.968 |
| .16 | 28 | 6 | 15.828 | 14.472 |
| .076 | 59 | 7 | 33.350 | 31.363 |
| .16 | 25 | 5 | 14.341 | 12.329 |

The checker encloses the recurrence by the directed trapezoids of signed pair deficits §4 with mesh $1/7200$ and integer scale $10^{13}$. It rounds $dx$ upwards for the increasing function $C$, keeping the exact denominator $d$. The test uses the direct lower sum through $k$, with no need to estimate the actual tail of incidence counts.

## 3. The cost of the lower triangle

From (4) we have
$$
 D_H\ge T_H/M-1.356 J_H-2.038 J_L(H)-o(1).                         \tag{5}
$$
Uniformly in $H$,
$$
       J_L(H)\le .060 h(H)+o(1),\qquad J_L(V)\le .060\cdot.308+o(1).
                                                                        \tag{6}
$$
Indeed on $L$ all entries for distinct vertices lie between $1/3$ and $.573$, since $t_q+t_r\le2K-2$. On the lower vertices alone, filling a hole of mass $1/q$ increases the ratio of internal prediction to reciprocal mass. For current mass $h>0$ the old ratio is at most $.573 h/2$, while the added prediction divided by $1/q$ is at least $h/3$. The maximum ratio on this side is therefore attained on the full lower set. Higher vertices can only increase the denominator.

Put $b=K-3/2$, so $1/6\le b\le .18$. The full lower set has limiting mass $h_0=\log(1+2b)$. The floor contributes $h_0^2/6$ to the limiting integral. Since $2/(3a)<1/2$, at coordinates $u=1/2+x,v=1/2+y$ the excess over the floor is at most $a(x+y-b)_+$. Use $1/(uv)\le4$ and integrate over $[0,b]^2$, dividing by two for unordered pairs. The resulting ratio is at most
$$
               h_0/6+ab^3/(3h_0)<.060 .
$$
It increases with $b$ since $\log(1+2b)/b$ decreases. The checker uses $.307<h_0<.308$ at $b=.18$. This proves (6).

## 4. The deficit forced by smoothness

The row charge and H++ profile of the original kernel note give $W+T_V/M\ge1-S(K)-o(1)$, since the rows counted in $W$ can be omitted at unit cost. Omitting the even prime changes the sum by $O(1/M)$. Mertens gives $J_V=J_c(K)+o(1)$. For $0\le p\le.25$ and $0\le y\le.0387$ with $\lambda=1.356+p+14.472y\le2.31$, (5)–(6) and monotonicity of $S+\lambda J_c$ yield
$$
 \begin{aligned}
 W+D_V-pJ_V-yR_V
 &\ge1-S(K)-\lambda J_c(K)-(2.038+12.496y)\cdot.060\cdot.308-o(1)\\
 &\ge1-.70779636-\lambda\cdot.1281034
                   -(2.038+12.496y)\cdot.060\cdot.308-o(1).
 \end{aligned}                                                        \tag{7}
$$
At $p=y=0$ the constant is $.0808331896$. At $p=0,y=.0387$ it exceeds $.0001499$. These prove the unrestricted inequalities and (2). Set $W=0$ for the remaining support implications. At $p=.25,y=0$ use $h(V)<.694$ for large $P$ to get
$$
       D_V-.25J_V-.060h(V)-.01h(V)^2>.0023 .                        \tag{8}
$$

For a set $W$ let $\Phi(W)$ be the left side of (8) evaluated there. Split a member at a nontrivial cut whenever this increases the sum of the potentials. Remove a vertex whenever this increases the potential, and discard nonpositive members. All steps terminate by finiteness and the sum stays positive. This works for signed entries since the difference on splitting is exactly
$$
            .25J(A,B)+.02h(A)h(B)-D(A,B).
$$
Any surviving member satisfies the three comparisons of (3) by the stopping rules. For the size conclusion, nonnegativity of the actual counts gives
$$
 D_H-.25J_H\le \max(26.718\cdot.573,14.222)\,h(H)^2/2 .
$$
The right side must exceed $.060h(H)$, hence $h(H)>.00783$. This proof needs no additive sieve estimate on a tiny cut.

## 5. Keeping the same composite-selected endpoints

Use the set $G$ defined by $Z_q^*>.08776$ alone in full-band cuts, with its own moving cutoff and all multiplicities. The restriction to six factors here concerns the **edge** indices. In (2) and (3) no separate test is needed on the endpoints. For this optional restriction, (1) and (5) of full-band cuts give
$$
      T_G/M>2.28J_G,\qquad T_G/M>.42 h(G)+.00107 .
$$
For $p\ge0$ with $r=1-(1.356+p)/2.28>0$, (5) and (6) therefore imply
$$
          D_G-pJ_G\ge(.42r-2.038\cdot.060)h(G)+.00107r-o(1).
$$
This yields the following three simultaneous bounds, each of the form $D_G>pJ_G+l h(G)+e$.

| $p$ | $l$ | $e$ |
|---:|---:|---:|
| 0 | .047 | .00043 |
| .15 | .020 | .00036 |
| .25 | .001 | .00031 |

For the middle line use the potential $D_H-.15J_H-.020 h(H)-.0005 h(H)^2$, initially above $.00011$. By the same argument there is $H\subseteq G$ with $h(H)>.00260$ and $D(A,B)\ge.15J(A,B)+.001h(A)h(B)$ for every cut. The first line separately gives $h(H)>.00607$ with $D(A,B)\ge.001h(A)h(B)$, using the corresponding potential with the same quadratic term. The size estimates follow by bounding the two coefficients as in §4.

One alternative uses the last two rows of the sieve table, thus allowing seven factors below the transition and five above it. Let $D'_G$ use their rounded references and cutoffs. Then
$$
        D'_G\ge T_G/M-2.012J_G-o(1)>.267 J_G+.00007
$$
by the strict reserve in full-band cuts. This is a different test.

## 6. Five factors near the critical endpoint

For $5/3\le K\le1.67$ one can additionally invoke the character estimate of hybrid values, with its stated external large-value input. This section alone needs that improvement. Take $x_L=40$, $x_U=25$ and $k=5$ on both sides. Use the lower-triangle level $.0934<1-19K/35$ and upper-triangle limiting level $.165\le1-K/2$. The corresponding upper sieve multipliers are below $23.338,14.264$ and the composite references exceed $18.926,12.329$. Retaining the term $W$ as in (7), the deficit $D_V^{(5)}$ formed with those rounded references satisfies
$$
 W+D_V^{(5)}\ge 1-S(K)-1.935 J_c(K)-2.477 J_L(V)-o(1).
$$
Here $b\le.17$ and $h_0<.293$, so $J_L(V)\le.293^2/6+a\cdot.17^3/3+o(1)$ by §3. Applying the same monotonicity as in (7) gives
$$
                       \boxed{W+D_V^{(5)}>.0034.}
$$
The limiting lower margin before rounding is $.0034647759715$. This restricts the alternative arithmetic question to indices with two through five prime factors, none below the indicated cutoff.

## 7. A constraint that excludes a size model

For $5/3\le K\le1.68$, consider prime indices and, separately, composite indices with $P^-(i)>P^{.1}$. For each index use these two statistics on the distinct prime factors of $N-i$.

- The first statistic is the sum of $t_q$ on $.75<t_q<.76$, divided by $.01$.
- The second counts ordered pairs of distinct factors in $.831<t_q,t_r<.833$, divided by $\log^2(.833/.831)$. The whole rectangle is feasible.

Both are normalized to have ordinary reciprocal prediction one in the limit. Let $A,B$ be their means over odd prime indices and $U,V_c$ their means over the specified composites. The reference to a mean always uses the actual number of indices of that type. Then, regardless of restricted support,
$$
   A\ge5.16,\quad B\ge9\quad\Longrightarrow\quad
      (A-1)(V_c-1)-(B-1)(U-1)>1.22 .                              \tag{9}
$$
Indeed the absolute level $(5-K-2t)/6\ge.30$ in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3 gives the upper multiplier $2/.30<6.667$ on the first interval at the indicated index cutoff. The composite mass in units $M$ exceeds $4.61$ by the recurrence. Small primes below the cutoff cost $o(M)$. Thus $A+4.61U\le6.667$ for sufficiently large $P$. As $U<1$ and $V_c\ge0$, the determinant is at least
$$
          8\left(1-\frac{6.667-A}{4.61}\right)-(A-1)>1.22,
$$
an increasing affine expression for $A\ge5.16$.

For the [planted-part law](chatgpt-2026-12-19-planted-part.md), $A=(K-.75)/(K-1.5)>5.16$ and $B\ge 2\cdot.831/(K-1.5)>9$. Its composite extension has zero determinant because the composite law differs from the ordinary law by a scalar multiple of the same prime displacement. All indices under test there have at most ten parts and are in its original composite pool. The same contradiction applies if the averaged deviations are proportional up to $o(1)$. Indeed both prime statistics are bounded independently of $P$ by the bounded number of factors. This includes a scalar varying across composite labels before averaging when their displacement direction stays fixed. The prime law alone is not excluded by (9). More general assignments can vary the two deviations separately.

The open question is a lower estimate for the actual composite counts in (1), or an arithmetic reason that (3) cannot occur. The sieve controls their sum with the prime rows. It does not provide that lower estimate for the indicated multiplicities.

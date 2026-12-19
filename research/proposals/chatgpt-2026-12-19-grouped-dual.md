# A mixed second moment for the free cofactor and the smaller prime

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposal for independent review. The pointwise upper bound needed to exclude restricted support remains open.
- **Checks** [Rational endpoint tests](../../scripts/grouped_dual_20261219.py)

## 1. Estimate for one conductor block

Use the notation and the common setup of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md) without an auxiliary prime. Let $N=P^K$, $5/3\le K<2$, and $1/2<u\le v<1$, $u+v<K$. The smaller and larger prime lengths are $R=P^u$ and $Q=P^v$, the free length is $B=N/(RQ)$. In the expansion for a sieve modulus $he$ let $h\asymp H=P^s$ be the primitive conductor. Hold $e$ fixed. Put
$$
 T=P^{K-1+\xi},\qquad U=H^2T,\qquad D=HT/B
$$
for a small positive $\xi$. Write $\int_*$ for the sum over the primitive characters of these conductors and the integral over $|t|\le T$.

Write $\mathcal R,\mathcal Q$ for the prime polynomials with terms $\chi(n)n^{it}$ and coefficients bounded by one, including the restriction $(n,eN)=1$. Write $B_\chi^*(t)$ for the smooth cofactor polynomial with its continuous pole term subtracted, as in [short hybrid](chatgpt-2026-12-19-short-hybrid.md) §2. Then
$$
 \begin{aligned}
 \int_* |\mathcal R B_\chi^*|^2
     &\ll P^{o(1)} BR(U+RD), \\
 \frac{1}{HN}\int_* |\mathcal Q\mathcal R B_\chi^*|
     &\ll P^{o(1)}\frac{\sqrt{(U+Q)(U+RD)}}{H\sqrt N}.
 \end{aligned}                                                     \tag{1}
$$
Here $P^{o(1)}$ allows a loss of any arbitrarily small fixed power of $P$.

For the first line, expand the coprimality condition on the cofactor over $l\mid eN$. Use exactly the Mellin shift, primitive functional equation, truncation and return to the critical line from §2 of short hybrid, stopping before taking any moments. The pole contributions sum to the continuous main term for $h=1$. For each $l$ and each dyad $X\le P^\delta lD$, with $\delta>0$ arbitrarily small, the remaining expression is majorized by
$$
 (B/l)^{1/2}\int_{\mathbb R}|\widehat\psi(1/2+iw)|
 \left|\sum_{m\asymp X}\frac{\overline\chi(m)m^{iw-it}}{\sqrt m}\right|\,dw .
$$
The final dyad may be shortened by a cutoff independent of $\chi,t$. The error is smaller than any fixed power of $P^{-1}$ on choosing the initial contour sufficiently far left. The dyad and divisor counts cost $P^{o(1)}$.

For each fixed $w$ conjugate the inner polynomial inside the absolute value. Its product with $\mathcal R$ now has terms $\chi(n)n^{it}$ with coefficients
$$
 c_n=\sum_{rm=n,\; r\asymp R,\ m\asymp X} a_r m^{-1/2-iw}.
$$
In particular these coefficients are independent of the primitive character and of $t$. By Cauchy on each factorization and the divisor bound,
$$
 \sum_n|c_n|^2\ll P^{o(1)}\sum_{r\asymp R}|a_r|^2\sum_{m\asymp X}m^{-1}
 \ll P^{o(1)}R .
$$
The [hybrid large sieve, Koukoulopoulos, Lemma 3.1](https://arxiv.org/pdf/1405.6592#page=8) gives a squared norm bounded by $P^{o(1)}R(U+RX)$. The Mellin weight has finite integral. Minkowski and
$$
 (B/l)R(U+RX)\le P^\delta BR(U+RD)
$$
give the first line of (1) after summation and letting $\delta$ be arbitrarily small. In particular no restriction on the prime factors of $eN$ is needed. Cauchy and the same large sieve applied to $\mathcal Q$, with squared norm $\ll Q(U+Q)$, prove the second line since $BRQ=N$.

## 2. Range of the estimate

The four terms in the **square** of the right side of the second line of (1) have exponents, up to $O(\xi)+o(1)$,
$$
 2s+K-2,\qquad s+2u+v-2,\qquad v-1,\qquad
 2u+2v-1-K-s.                                                     \tag{2}
$$
Thus at any given $s\ge0$ this argument saves a power if
$$
             2u+2v-1-K<s<\min(1-K/2,\,2-2u-v),\qquad v<1 .
$$
One needs fixed margins before choosing $\xi$ and $\delta$. This statement applies at $s=0$ when the left side is strictly negative.

In particular the unweighted distribution estimate (1) of hybrid pairs holds at every level strictly below
$$
 \lambda=\min(1-K/2,\,2-2u-v)
$$
on compact boxes with $2u+2v<1+K$ and $2u+v<2$. Indeed (2) is then strictly negative on the full conductor range up to that level. Apply the common setup and upper square there to obtain the multiplier $2/\lambda$ against $du\,dv/(uv)$. The restriction $v<K-1$ is unnecessary. Overlapping dyadic boxes are allowed.

With $5/3\le K\le1.70$ and $u+v\le z=K-.499$, we have
$$
 2z<1+K,\qquad 2u+v\le3z/2<1+K/2,\qquad v\le z-1/2<1.
$$
It follows that the **entire excluded triangle** has limiting level $1-K/2$. The same conclusion holds upon requiring the free cofactor to be divisible by a fixed odd squarefree $w$ coprime to $N$. Replace $B$ by $B/w$, $D$ by $wD$ and restrict the sieve moduli to be coprime to $wN$. Only constants change in (1). The main term divided by $w$ and the lower bound on the sieve denominator multiplied by $\varphi(w)/w$ give the required factor $1/\varphi(w)$, as in [local score](chatgpt-2026-12-19-local-score.md) §2.

## 3. Consequences for the truncated score

Assume $N$ is even and all prime factors of each $N-i$, for $i\le P$ an odd prime, are at most $P$. Use the exact statistic $A_4^{\le .499}$ of short hybrid, with $P^{.00001}\le d\le P^{.499}$ and horizon $8\rho(\log P)^2$. The first two columns below bound $A_4^{\le .499}(C)$ from below and hence also $A=A_4^{\le .499}(I)$. The third bounds $A/C_N$ for all odd prime indices, where $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})$ and $b_N=1-1/C_N$. The bounds are strict for sufficiently large $P$ and start at $K=5/3$.

| Upper endpoint | Ordinary F | Signed | Local |
|---|---:|---:|---:|
| $1.67$ | $.5322$ | $.5445$ | $.4822+.125b_N$ |
| $1.675$ | $.5170$ | $.5287$ | $.4688+.122b_N$ |
| $1.68$ | $.50009$ | $.51114$ | $.4535+.119b_N$ |
| $1.69$ | $.4610$ | $.4708$ | $.4178+.112b_N$ |
| $1.70$ | $.4154$ | $.4241$ | $.3755+.106b_N$ |

Apply short hybrid §§1 and 3 for the first two columns with $a=.929$ and $.925$ respectively. The ordinary single-prime argument on $[.925,1)$ applies unchanged on its subinterval $[.929,1)$. Use the local-score argument with $a=.946$ for the last column. That column needs neither the ordinary factorable nor the signed single-prime bound. In all three calculations the pair cost is now
$$
 E(K)=\frac{1}{1-K/2}\int_{1/2}^{z/2}
 \frac{z-2u+(u-2a/3)\log((z-u)/u)}{u}\,du .                       \tag{3}
$$
This follows by integrating the pair charge in $v$ at the level just proved. The edge approximations in short hybrid still apply, with no cut required at $v=K-1$. The same convexity proof applies since $u\le .6005<2a/3$ and $(1-K/2)^{-1}$ is increasing and convex. The bounds at both endpoints therefore suffice at each fixed sliding parameter. For the local correction take the lower endpoint in the increasing coefficient of $b_N$.

The linked script lists the parameters, uses the same mesh and downward logarithm bound as short hybrid and checks all entries with rational arithmetic. It tests numerical inequalities only. The analytical inputs, including the prior proposals cited above, require independent review. Estimate (1) concerns one incidence with a free cofactor. An upper bound for the joint short-shift statistic at each height is still missing.

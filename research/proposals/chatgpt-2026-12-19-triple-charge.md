# Charging the third prime by the logarithm left in the cofactor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposal for independent review. The pointwise upper estimate needed for exclusion is open.
- **Checks** [Exact endpoint tests](../../scripts/triple_charge_20261219.py)

Let $N=P^K$ be even, $5/3\le K\le1.70$, $M=P/\log P$, $y=.499$. Use $A=A_4^{\le y}(I)$ and $A_4^{\le y}(C)$ as defined in [short hybrid](chatgpt-2026-12-19-short-hybrid.md), with $P^{.00001}\le d\le P^y$ and horizon $8(\varphi(N)/N)(\log P)^2$. Assume every prime factor of every $N-i$ for odd prime $i\le P$ is at most $P$.

The following are strict lower bounds for sufficiently large $P$ on the interval from $5/3$ to the indicated upper endpoint. The two columns apply to $A_4^{\le y}(C)$, hence also to $A$.

| Upper endpoint | Ordinary F | Signed |
|---|---:|---:|
| $1.67$ | $.6790$ | $.6862$ |
| $1.675$ | $.6692$ | $.6758$ |
| $1.68$ | $.6569$ | $.6629$ |
| $1.69$ | $.6249$ | $.6295$ |
| $1.70$ | $.5830$ | $.5864$ |

For the normalization in [local score](chatgpt-2026-12-19-local-score.md) put $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})$ and $b_N=1-1/C_N$. The next columns apply to $A/C_N$ on all odd prime indices.

| Upper endpoint | Local | Weil | Ordinary F | Signed |
|---|---:|---:|---:|---:|
| $1.67$ | $.6511+.143b_N$ | $.6767+.146b_N$ | $.6774+.146b_N$ | $.6847+.147b_N$ |
| $1.675$ | $.6435+.141b_N$ | $.6668+.144b_N$ | $.6676+.144b_N$ | $.6742+.144b_N$ |
| $1.68$ | $.6333+.138b_N$ | $.6543+.141b_N$ | $.6553+.141b_N$ | $.6613+.141b_N$ |
| $1.69$ | $.6053+.133b_N$ | $.6219+.135b_N$ | $.6232+.136b_N$ | $.6279+.136b_N$ |
| $1.70$ | $.5673+.127b_N$ | $.5796+.129b_N$ | $.5811+.128b_N$ | $.5845+.129b_N$ |

## 1. A different charge for triples

Use the row score $\sum\min(t,a)-a$ of short hybrid, where the sum ranges over distinct prime factors above $\sqrt P$ and $t$ is their logarithm to base $P$. Here $.952\le a\le.966$. A retained double still costs at most $K-a-\log_P d$. For an excluded double write $u<v$ for the two exponents. Its score is $u+v-a$ since $u+v\le K-y$ forces $v\le.701$. Charge this same baseline to each pair of a triple. With triple exponents $u,v,w'$ of sum $S$, the baseline gives $2S-3a$ against a required $S-a$.

Set
$$
 b=4a/3,\qquad r(u,v)=\frac b{u+v}-1.
$$
This is nonnegative on the triangle $1/2<u<v$, $u+v\le K-y$. Give each pair of a triple the additional charge $w'r(u,v)$ where $w'$ is the third exponent. The three additional charges sum to
$$
 b\sum_{\rm cyc}\frac{w'}{u+v}-S\ \ge\ \frac{3b}{2}-S=2a-S .
$$
Indeed $\sum S/(u+v)\ge9/2$ by Cauchy. Every such pair belongs to the smaller triangle $u+v\le K-1/2$.

Write $q,r_0$ for the larger and smaller primes of a pair, and $m=(N-i)/(q r_0)$. For **any** subset $\mathcal T$ of $(0,1/2)$ the quantity
$$
 W(m)=\log_P m-
 \sum_{p\mid m,\ p\ {\rm prime},\ \log_Pp\in\mathcal T}\log_Pp         \tag{1}
$$
is nonnegative, including on nonsquarefree cofactors. On a triple it is at least $w'$. Thus it suffices to estimate the sum of $r(u,v)W(m)$ over all prime rows and pairs in the smaller triangle. The prime divisors subtracted in (1) will be chosen so that the same sieve square can be evaluated before and after subtraction.

## 2. The sieve with the logarithmic weight

Here and below one can work on all prime indices or impose $i\equiv N\pmod{w}$ for any **fixed** odd squarefree $w$ coprime to $N$. In the latter case divide the main count by $\varphi(w)$. On a compact box in $1/2<u<v$, $u+v<K-1/2$, put
$$
 \lambda=1-K/2,\qquad t_0=K-1-v,\qquad
 \Delta=(2u+K/2-2)_+,\qquad C(u)=K-1+\Delta .
$$
The admissible exponents $t=\log_P p$ for (1) fill the two open intervals
$$
       (0,t_0-\Delta)\ \cup\ (t_0,1-u) .                           \tag{2}
$$
Indeed $0<t_0<1-u$ and $t_0>\Delta$. For the latter, $t_0\ge u-1/2$ and $3/2-K/2-u\ge1.5-.85-.6>0$. The intervals have total length $1-u-\Delta$. The resulting upper multiplier for the third exponent against $du\,dv/(uv)$ in units $M/\varphi(w)$ is
$$
              \frac{2}{\lambda}(K-u-v-(1-u-\Delta))
               =\frac{2}{\lambda}(C(u)-v).                         \tag{3}
$$

We prove (3). Start with a small fixed rectangle and a finite union $\mathcal T$ of closed intervals interior to the common range of (2) on the rectangle. Allow a finite subdivision for the choices of grouping below. Replace $\log_P m$ in (1) by a constant $c$ slightly above the supremum of $K-u-v$ on the rectangle. The resulting weight is nonnegative on the entire smoothed window of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md) for large $P$, including on its extension beyond $N$. In fact $q r_0 m=N+O(P)$ there. Use the **same** auxiliary selector
$$
 Z_i=\sum_{f\mid N-i,\ f\ {\rm prime}} g(\log_P f),
 \qquad M_g=\int g(x)\,dx/x
$$
as in the first region of hybrid pairs. The smooth weight is supported in $(\eta,\delta)$ with $0<\eta<\delta$ and equals one on $[2\eta,\delta/2]$. Take $\delta$ smaller than the lower endpoint of $\mathcal T$ and small compared to the strict margins below. The selector is a divisor of the free cofactor in the sense that each selected $f$ divides $m$. It is distinct from $p,q,r_0$ and coprime to the fixed $w$ for large $P$. This also holds for every $p$ in (2) after trimming.

Multiply the nonnegative weight by $Z_i$. In the smoothed sieve count impose $(q r_0 m,N)=1$, losing only the exceptional prime rows $i\mid N$. Use the common upper square of hybrid pairs, restricting its moduli to be coprime to $wN$ and working at any fixed level strictly below $\lambda$. For the distribution calculation **expand the weighted count before applying the square**. Its positive term has $m=w f d'$ with $d'$ unrestricted and coefficient $c$, and its negative terms have $m=w f p d'$ and coefficient $-\log_P p$. Each free length is bounded below by a fixed power of $P$ because $K-u-v>1/2$ and $t<1-u<1/2$. The following estimates give the absolute remainder sum of (1) in hybrid pairs for each term. Throughout, a fixed $w$ changes only constants as in [grouped dual](chatgpt-2026-12-19-grouped-dual.md) §2. Smooth dyads and a cutoff on $d'$ equal to one on the window can be chosen as in hybrid pairs, with slightly enlarged fixed support for the additional factor.

1. For the positive term group $qf$ as one block and $r_0$ as the other. Apply the mixed second moment of grouped dual to the remaining free length. The margins of §2 there hold for $v$ replaced by $v+\log_P f$ if $\delta$ is small enough.
2. For $0<t<t_0-\Delta$, group $qpf$ and $r_0$. Before adding the small exponent of $f$, we have
$$
 v+t<K-1,\qquad
 2(u+v+t)<1+K,\qquad
 2u+v+t<1+K/2 .
$$
For the second inequality use $u\le.6$ and $K\le1.70$. The third follows from the definition of $\Delta$. All margins survive adding $\log_P f$ on the fixed trimmed boxes. Thus grouped dual applies at the same limiting level.
3. For $t_0<t<1-u$, either $K-1<v+t<1$ or $K-1<u+t<1$. These open ranges overlap since $v-u<2-K$ on the smaller triangle. Put the two primes giving that sum in one block, the remaining prime, $f$ and $d'$ in the other. The proof of the first region of hybrid pairs applies verbatim to these two lengths. More explicitly, the first block has length $Q'$ with exponent strictly between $K-1$ and $1$. The second has length comparable to $N/Q'$. Both exceed $P^{K-1}$ by a fixed power, even after removing $f$ from the second. For conductors above a large power of $\log P$, Cauchy and the hybrid large sieve give the four bounds there, the last being $HT/\sqrt N$ for conductor size $H$ and $T=P^{K-1+\xi}$. For smaller conductors the smooth $f$ polynomial supplies the logarithmic saving of that proof outside the small principal range. In the small principal range the sum on $d'$ is replaced by its continuous density integral exactly as there.

Products of the indicated prime polynomials have bounded coefficients for fixed cutoffs, by bounded multiplicity of prime factors above a fixed power of $P$. In the mixed second moment the larger polynomial enters only through its coefficient square sum. The smaller polynomial remains the prime $r_0$. Coprimality restrictions on each factor persist after grouping. In the main term the primes $p$ and $f$ dividing a sieve modulus can be excluded with a power saving because each exceeds a fixed power of $P$ and there are boundedly many of them per modulus. The same applies to divisors of $N$. Thus the distribution bounds hold with the harmonic main terms in the common setup. The divisor weights from expanding the square are absorbed as in hybrid pairs, since the fixed cutoffs give bounded multiplicity on each dyad.

By linearity, on this rectangle the upper square now costs at most
$$
 \frac{M}{\varphi(w)}\frac{2}{\lambda}
 M_g (c-|\mathcal T|)\iint_{\rm rectangle}\frac{du\,dv}{uv}
 +o(M)
$$
in the limit of the levels and smooth window majorants. Here $|\mathcal T|$ is interval length. Indeed the harmonic sum of $\log_Pp/p$ tends to that length, and the same sieve denominator occurs in every term. For fixed $w$ the free main term has the factor $1/w$ and the lower bound on the sieve denominator has the factor $\varphi(w)/w$. The small prime indices below the square cutoff have negligible total weight at fixed cutoffs. In particular the subtraction has used distribution estimates inside a single nonnegative square.

On the prime rows the selector has mean $M_g+o(1)$ and variance at most $M_g+o(1)$ in units $M/\varphi(w)$, by Bombieri–Vinogradov for the moduli $wf$ and $wff'$ with $2\delta<1/2$. Chebyshev bounds the proportion with $Z_i<(1-\epsilon)M_g$ by $1/(\epsilon^2 M_g)+o(1)$. Both the unselected weight and the number of pairs per row are bounded. Divide by $(1-\epsilon)M_g$ on the other rows and let $P\to\infty$, $\eta\downarrow0$ and $\epsilon\downarrow0$ in that order. Finally refine the rectangles, decrease $c$ to the limiting exponent and exhaust (2) from within. This proves (3). One may take different selectors for different rectangles since each estimate is an upper bound for its unselected sum.

The boundary strips of the smaller triangle are harmless. Bound (1) by $K$ and use the unweighted pair estimate of grouped dual on the slightly larger triangle up to $K-y$. This handles the sloping edge and the diagonal via overlapping boxes. At $u=1/2$ use Brun–Titchmarsh with a bounded number of partners. The same estimates hold on fixed progressions. Taking convergent subsequences of $K$ and working first on compact interior boxes gives uniformity.

## 3. First moments and numerical tests

Put $z=K-y$. Extend the charge (3) to the larger triangle by using the positive part. The baseline is bounded there by the unweighted pair estimate of grouped dual. Hence an upper bound for all excluded scores in units $M/\varphi(w)$ is $E(K)+o(1)$ with
$$
 E(K)=\frac{2}{1-K/2}\int_{1/2}^{z/2}\int_u^{z-u}
 \left[u+v-a+\left(\frac b{u+v}-1\right)(C(u)-v)_+\right]
 \frac{dv\,du}{uv}.                                               \tag{4}
$$
This extension uses only nonnegativity of the integrand added outside the smaller triangle. No claim about the sieve for a third prime there is needed.

Use
$$
 B(K)=K-1/2-a-\int_a^1 (1-a/t)G_K(t)\,dt-E(K)-\mathrm{loss}.
$$
The profiles and cutoffs for the displayed tables are as follows.

| Profile | $a$ | $G_K(t)$ |
|---|---:|---|
| Local | $.966$ | $16/(5-K-2t)$ |
| Weil | $.954$ | $12/(5-K-2t)$ |
| Ordinary F | $.955$ | $12/(6-K-3t)$ |
| Signed | $.952$ | $36/(18-4K-7t)$ |

For the first table use the ordinary or signed single-prime estimate, loss $.000135$ and the integer sliding inequality (3) of short hybrid. Its proof works unchanged at the displayed $a$ since the tail intervals have only shrunk. For the second table use the loss $.000045$, the fixed-progression first moment (1) and sliding inequality (2) of local score. The local profile uses only the single-prime input there. The other three normalized columns additionally use the respective single-prime estimates of [fixed progression](chatgpt-2026-12-19-fixed-progression.md). The argument above gives precisely the correction (4) in each case. Both calculations retain the original cutoff $P^{.00001}\le d\le P^y$.

### Endpoint reduction

For completeness, (4) is convex in $K$ even across the moving breakpoints. Put $h=K-1-y$, $u=1/2+\alpha h$, $v=1/2+\beta h$ on the fixed triangle $0<\alpha<\beta$, $\sigma=\alpha+\beta\le1$. Set
$$
 s=u+v,\quad F=(C(u)-v)_+,\quad
 p=s-a+(b/s-1)F,\qquad D=\frac{h^2}{uv(1-K/2)} .
$$
The integral is now that of $2Dp$. The piecewise affine $F$ is convex, $0\le F\le.251$ and $0\le F'\le2$ on each piece. Indeed when both positive parts are active its slope is $1.5+2\alpha-\beta\le2$. Since $1\le s\le1.201<b\le1.288$,
$$
 p'\ge.67\sigma,\qquad
 p''=2b\sigma^2 F/s^3-2b\sigma F'/s^2\ge-5.152\sigma
$$
away from breaks, and $p'$ jumps only upwards at breaks. Also
$$
 D'/D=2/h-\alpha/u-\beta/v+1/(2-K)\ge2/h+1,\qquad
 D''/D\ge (2/h+1)^2-2/h^2>0 .
$$
As $h\le.201$ and $p\ge0$, this yields $(Dp)''\ge0$ on each piece with nonnegative derivative jumps. The other subtracted terms are convex as in short hybrid and local score. Thus the smaller endpoint value suffices for any fixed sliding parameter. The coefficient of $b_N$ is increasing, so its lower bound is taken at $5/3$.

### Quadrature

The linked script uses mesh $1/120000$ and directed rounding in units $10^{-16}$. On a cell $[u_0,u_1]$ widen the $v$ interval to $[u_0,V]$, $V=z-u_0$, and use the factor $1/u_0$. For the baseline an upper bound on the integral against $dv/v$ is
$$
 V-u_0+(u_1-a)\log(V/u_0).
$$
For the additional term use $u_0$ in $b/(u+v)$ and $c=C(u_1)$ in the positive part. With $W=\min(c,V)>u_0$ the resulting integral is
$$
 W-u_0+c(b/u_0-1)\log(W/u_0)
   -b(1+c/u_0)\log((u_0+W)/(2u_0)).
$$
It vanishes if $W\le u_0$. All logarithm arguments lie in $[1,2]$. Use 21 terms of the odd series in $(x-1)/(x+1)$, with downward rounding for negative coefficients and upward rounding plus one unit of tail for positive coefficients. The tail is bounded by $2/(43\cdot3^{43}(1-1/9))<10^{-16}$. The single-prime tail uses the increasing integrand at the right endpoints. The checker includes the sliding parameters and all endpoint comparisons.

The checker certifies only the numerical inequalities. The analytical estimates, including earlier proposals, require independent review. The remaining pointwise upper estimate concerns two products tied by a short shift and is not obtained here.

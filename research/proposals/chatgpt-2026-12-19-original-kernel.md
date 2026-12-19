# The original weight with a constant of 2.27 throughout the residual band

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, branch parent e6ce3027dd6ecf55c1ab3377f0c4fa5c72b412b3
- **Task ID** Issue #1, original weighted pair question
- **Status** A uniform calculus result and a conditional arithmetic implication for review. The pair inequality is open.
- **Assumptions** For the arithmetic implication use the prime number theorem, Mertens, Bombieri–Vinogradov, Brun–Titchmarsh, and the dyadic H++ and top-range switching bounds as stated in [the paper, sections 5–6](../../docs/tex/closure-chain-reduction-and-obstruction.tex). The two alternative profiles use [F](claude-2026-12-16-factorable-dispersion.md) or [the proposed signed dispersion estimate](chatgpt-2026-12-19-dispersion.md).
- **Dependencies** [Rational check](../../scripts/original_kernel_20261219.py) using the two integration helpers from [the pair script](../../scripts/pair_budget_20261219.py). The [different linear correction for triples](chatgpt-2026-12-19-pairs.md) is unnecessary here.

## Statement

Fix $a=2671/2000$ and $5/3\le K\le2$. Throughout this note use exactly
$$
 w_K(u)=(1-a(K-u))_+,\qquad
 c_K(u,v)=\max\{1/3,1-a(K-u-v)-w_K(u)-w_K(v)\}.
$$
Let $D_K=\{1/2<u<v<1,\ u+v\le K\}$ and $J_c(K)=\int_{D_K}c_K(u,v)\,du\,dv/(uv)$. For a single-factor profile $C_K$, define
$$
 S_C(K)=\frac a2+\int_{1/2}^1 w_K(u) C_K(u)\frac{du}u,\qquad
 B_{C,\kappa}(K)=S_C(K)+\kappa J_c(K).
$$

**Proposition.** For each profile in the table and every $0<\kappa\le2.31$, the cost $B_{C,\kappa}(K)$ is strictly decreasing on $[5/3,2]$. The table gives outward bounds. The last column gives a sufficient multiplier with the original weights, without claiming optimality. The formulas for the profiles are needed only where $w_K>0$.

| Single-factor profile | $S_C(5/3)$ below | Uniform cost at $2.27$ below | Uniform sufficient multiplier |
|---|---:|---:|---:|
| $C_H=12/(5-K-2u)$ from H++ | 0.70779636 | 0.998592 | 2.28099 |
| $C_F=12/(6-K-3u)$ from F | 0.70704657 | 0.997842 | 2.28685 |
| $C_L=36/(18-4K-7u)$ from signed dispersion | 0.70460687 | 0.995402 | 2.30589 |

Thus the original target $2.27$ has uniform budget slack even using H++ alone for the large singles. The multiplier $2.30764$ in the separate pair note applies to different weights.

## Proof of the proposition

### Reduction to one-dimensional integrals

Put $b=K-1/a$, $d=2/(3a)$ and define
$$
 g(s)=\begin{cases}
 \log(2s-1)/s,&1\le s\le 3/2,\\
 -\log(s-1)/s,&3/2\le s\le2 .
 \end{cases}
$$
This is the density of $s=u+v$ for $du\,dv/(uv)$ on the ordered half-square, by integrating $1/(u(s-u))$ from $\max(1/2,s-1)$ to $s/2$.

Since $K>2/a$, at most one of $u,v$ in $D_K$ exceeds $b$. If $u>b$ after relabeling, the other size $v$ satisfies $1/2<v\le K-u<1/a<b$. The adjusted deficit is $av>1/3$. Hence the subtraction of $w_K(u)$ takes place entirely above the floor. By symmetry, with every integral from $b$ to $1$ understood to be zero for $b\ge1$,
$$
 \begin{aligned}
 V(K)&=\frac13\int_1^{K-d}g(s)\,ds+
       \int_{K-d}^{K}(1-a(K-s))g(s)\,ds,\\
 J_c(K)&=V(K)-\int_b^1 \frac{w_K(u)}u\log(2(K-u))\,du,\\
 B_{C,\kappa}(K)&=\frac a2+\kappa V(K)+
 \int_b^1\frac{w_K(u)}u\big[C_K(u)-\kappa\log(2(K-u))\big]\,du .
 \end{aligned}
$$
In particular, monotonicity of $J_c$ itself is unnecessary.

### Uniform derivative bounds

Write $I(K)$ for the last integral. On its active range $K<1+1/a<1.75$, $u>0.9$ and $K-u<1/a<0.75$. Here $C_K\ge7$, $\partial_K C_K\le9$ for all three profiles, $w_K<0.11$ and $\kappa\log(2(K-u))\le2.31\log(1.5)<1$. The moving endpoint contributes zero. The derivative of the numerator of the integrand is at most $-6a+0.11\cdot9<-7$. Consequently
$$
 I'(K)\le -7(1+1/a-K)_+ .
$$
The one-sided derivatives agree at $K=1+1/a$.

The two branches of the integrand in $V$ meet at $s=K-d$. Thus
$$
 V'(K)=g(K)-a\int_{K-d}^K g(s)\,ds,\qquad
 V''(K)=-\frac1{K(K-1)}-(a+1/K)g(K)+a g(K-d).
$$
Since $g$ increases up to $3/2$ and decreases thereafter, $0\le g\le 2\log(2)/3<0.47$. It follows that $V''<0$ through $K=1.8$ and $V''<0.13$ on $[1.8,2]$. The rational script proves
$$
 V'(5/3)<0.001,\qquad V'(1.7)<-0.03 .
$$
On $[5/3,1.7]$, therefore, $B'\le2.31\cdot0.001-7(1+1/a-1.7)<0$. On $[1.7,1.8]$ both $V'<0$ and $I'\le0$. On $[1.8,2]$ use $V'<-0.03+0.2\cdot0.13<0$. This proves strict decrease.

### Numerical enclosures

Run from the repository root with assertions enabled.

~~~sh
python3 -B scripts/original_kernel_20261219.py
~~~

The script gives $0.1281033<J_c(5/3)<0.1281034$, the first two numerical columns of the table, and cost below $0.9999999$ at each multiplier in the last column. It evaluates only the two derivatives above and integrals at the lower endpoint. The derivative argument controls every intermediate $K$.

All calculations use fractions. In the logarithms $1\le x\le2$ and the series in $z=(x-1)/(x+1)$ through $2z^{19}/19$ has error at most $2z^{21}/(21(1-z^2))<2\cdot10^{-11}$. On splitting at $3/2$, the log numerator of $g$ and its first two derivatives have bounds $1,2,4$. Thus $|g'|\le3$ and $|g''|\le10$. The linear multipliers in $V$ give a second derivative bound of 20. At $K=5/3$ the three profiles and their first two derivatives in $u$ have bounds $9,21,92$ on $[b,1]$. The corresponding bounds for $w_K(u)/u$ are $0.2,2,4$ and those for $\log(2(K-u))$ are $1,1.5,2.25$. Hence 200 and 20 bound the second derivatives of the single and correction integrands. The helper adds the composite midpoint error on each smooth piece with 2048 subintervals and $10^{-10}$ times the piece length for the series and rounding errors.

## Conditional arithmetic consequence

Fix $0<\epsilon<1/3$, let $P^{5/3}\le N\le P^{2-\epsilon}$ with $N$ even, $L=\log P$ and $K=\log N/L$. Let $T$ be the original sum
$$
 T(N,P)=\sum_{\substack{\sqrt P<q<r<P\\ q,r\ \mathrm{prime}\\ qr\le N}}
 c_K(\log q/L,\log r/L)
 \sum_{\substack{\ell\le P\\ \ell\ \mathrm{prime}}}\mathbf1_{qr\mid N-\ell}.
$$
Let $R$ count odd prime indices $\ell\le P$ for which $N-\ell$ has a prime factor larger than $P$. On the stated single-factor inputs, uniformly in this band,
$$
 \frac{R}{P/L}\ \ge\ 1-S_C(K)-\frac{T(N,P)}{P/L}-o_\epsilon(1). \tag{1}
$$

Indeed, discard the at most one row divisible by $P$ when $P$ is prime. Discard rows containing $q^2$ with $q>\sqrt P$. Writing $N-\ell=mq^2$ gives $m\le N/P$ and, for each $m$, at most $1+P/(2\sqrt{m(N-P)})$ possible integers $q$. Thus $O(N/P+\sqrt P)=o_\epsilon(P/L)$ rows are lost.

Each remaining row counted outside $R$ has total normalized factor size $K-\delta_\ell$ with $0\le\delta_\ell\ll P/(NL)$. Count small prime factors with multiplicity at linear weight $at$ and large primes with weight $w_K$. With zero or one large factor this gives at least $1-a\delta_\ell$. With two, the pair deficit ensures the same bound. With three, the three floors alone give one. Four are impossible. All weights are nonnegative, so summing over all odd prime indices can only raise the bound. The term $\ell=2$ in $T$ is harmless by the same positivity.

The small contribution is at most $(a/2+o(1))P/L$ by Bombieri–Vinogradov through $\sqrt P/L^B$ for sufficiently large $B$ and Brun–Titchmarsh across the transition. Prime divisors of $N$ cost at most $\log N$ in unnormalized base mass. For higher powers $q^j\le P$, $j\ge2$, the count divided by $P$ is at most $2/q^j$ and tends uniformly to zero for each fixed power, since there are only $\pi(P)$ indices. Apply dominated convergence with the factor $\log q$. For powers above $P$ with base $q\le\sqrt P$ at most one row per base is involved, and their total log mass is $O(\sqrt P\log N)$.

The large single contribution vanishes for $K\ge1+1/a$. Otherwise its support satisfies $u>K-1/a>0.917$ and $u>K/2$. Thus each indicated dyadic profile applies on compact subsets below $1$. Sum over dyadic intervals with weight $w_K(u)/u$, taking the upper endpoint bound on $K$ within a finite partition of $[5/3,1+1/a]$ and then shrinking the mesh. For the signed profile, the positive margin above $K/2$ persists on sufficiently fine subintervals. On the remaining top range $1-\eta<u<1$, Theorem S of the repository gives an unnormalized log mass $O(\eta P)+o(P)$ uniformly since $K<1.75$. Let $\eta$ tend to zero. This yields the integral in $S_C$ and proves (1).

Consequently the original hypothesis
$$
 T(N,P)\le (2.27+o_\epsilon(1))J_c(K)P/L \tag{P-original}
$$
would imply $R\ge(0.001408-o_\epsilon(1))P/L$ with H++ alone for the large singles. This would exclude restricted support throughout the stated band. If the hypothesis were available only under restricted support, (1) with $R=0$ would already give a contradiction there. A result only near $5/3$ would exclude only that neighborhood.

## First unsupported estimate and next action

The open estimate is (P-original). The proof here removes the separate question about uniformity of the numerical budget. It does not prove a distribution theorem for the weighted multiset, or either global Williamson wall. An independent attack on the original estimate can keep all the weights and the original constant unchanged.

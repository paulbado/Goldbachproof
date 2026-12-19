# Weighted pairs at the lower endpoint of the residual band

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID** Issue #1, weighted pairs after PRs #11–14
- **Status** Proposal for review. The continuum results are independent of a prime-distribution conjecture. The application to bad families requires an unproved arithmetic estimate.
- **Assumptions** The profile in each row of the table defines a cost functional. Its use for actual incidences requires the corresponding upper bound on singles. The pair estimate is stated below.
- **Dependencies** [Proposition F](claude-2026-12-16-factorable-dispersion.md), [proposed dispersion improvement](chatgpt-2026-12-19-dispersion.md), [weighted pair discussion](https://github.com/paulbado/Goldbachproof/pull/11), [rational certificate](../../scripts/pair_budget_20261219.py).

## Statement

Put $K=5/3$. This is a continuum endpoint, interpreted arithmetically along $\log N/\log P\to5/3$ from above. Write
$$
 \Omega=\{(u,v):1/2<u<v<1,\ u+v<K\}.
$$
A pointwise certificate assigns a weight $h$ to small sizes $0<t\le1/2$, a weight $w$ to large sizes $1/2<u<1$, and a weight $c$ to unordered pairs of large sizes. For every finite partition of $K$ with distinct large sizes listed in increasing order, require
$$
 \sum_i h(t_i)+\sum_j w(u_j)+\sum_{j<l} c(u_j,u_l)\ge1.
$$
The small part may be empty. Boundary weights for $u+v=K$ are defined separately if needed. Assume $w,c$ are nonnegative and measurable, and $\int_0^{1/2}|h(t)|\,dt/t<\infty$. The cost at multiplier $\kappa\ge0$ is
$$
 \mathcal B_\kappa(C)=\int_0^{1/2}h(t)\frac{dt}t+
 \int_{1/2}^1 w(u) C(u)\frac{du}u+\kappa\int_\Omega c(u,v)\frac{du\,dv}{uv}.
$$

For the original profile use
$$
 C_F(u)=\frac{2}{\max(1-u,\min(13/18-u/2,\,2/3-2u/5))}.
$$
For the proposed profile $C_L$ retain $C_F$ up to $7/8$ and use $108/(34-21u)$ above $7/8$. Only $u>0.92$ matters for the single costs in the constructions below. The dual argument only needs $C(u)\ge k\log 2$ below the one-large-size cutoff $a$.

| Profile | Slope $r$ | Sufficient $\kappa$ | Obstruction $k$ | Dual cutoff $a$ |
|---|---:|---:|---:|---:|
| $C_F$ | 1.3535 | 2.29138 | 2.2945 | 0.928204 |
| $C_L$ | 1.3449 | 2.30764 | 2.3107 | 0.923494 |

For each row there is a certificate of cost less than $0.999999$ at the sufficient multiplier. Every certificate of this form has cost greater than $1.000001$ for $\kappa\ge k$. This leaves a gap of at most $0.00312$ in the optimum for either profile. The obstruction is confined to this precise class of pointwise inequalities and marginal cost bounds. In particular it does not assert that the actual prime sums attain their upper bounds.

## Pointwise certificate

Choose $r$ from the table, set $a_r=K-1/r$, and use small weight $rt$ on
$0<t\le1/2$ and large weight $w(u)=r(u-a_r)_+$ on $1/2<u<1$.
For each unordered pair of large factors put $s=u+v$ and use
$$
 c(u,v)=\begin{cases}
  \displaystyle\frac13+\frac r2(s-2K/3), & s\le7/6,\\[3pt]
  1-r(K-s)-w(u)-w(v), & s>7/6 .
 \end{cases}
$$
For $s\le7/6$ both sizes are below $2/3<a_r$. The first branch is
positive and dominates $1-r(K-s)$, since their difference decreases
with $s$ and at $7/6$ is $19r/36-2/3>0$.
For $s>7/6$ the second branch is at least $1-r/2>0$ if both
large weights vanish. At most one size can exceed $a_r$, and then
the second branch equals $r$ times the other size.

Let $T$ be the total small size in a partition of $K$. With no
large factor, the score is $rK>1$. With one, the score is at least
one by the definition of $w$. With two, the branch comparison just
proved gives at least one. With three, all pairs have $s<7/6$,
all single large weights vanish, and the sum of pair scores is
$$
 1+\frac r2\big(2(K-T)-2K\big)=1-rT .
$$
This yields exactly one after adding the small score. Four large
factors cannot occur. The same lower bound holds up to $r\delta$
if the total is $K-\delta$ for $\delta\ge0$. The certificate
counts multiplicities, so a pair bound for distinct primes requires
separate control of repetitions.

## Cost

Use the chosen profile $C$. Only $u>a_r$ contributes. Write
$$
 S=r/2+\int_{a_r}^1\frac{w(u)C(u)}u\,du,\qquad
 W=\int_{a_r}^1 w(u)\log(2(K-u))\,\frac{du}u.
$$
On $1/2<u<v<1$, $u+v<K$, put $t=K-u-v$, $s=K-t$.
The density of $t$ under $du\,dv/(uv)$ is
$$
 f(t)=\frac1s\log\frac{\min(1,s-1/2)}{\max(1/2,s-1)}.
$$
Indeed this is the integral of $1/(u(s-u))$ over the ordered
half of the section. Consequently the pair integral is $J_c=V-W$
with
$$
 V=\int_0^{1/2}(1-rt)f(t)\,dt+
    \int_{1/2}^{2/3}\left(\frac13+\frac r2(K/3-t)\right)f(t)\,dt.
$$
The sufficient inequality is $S+\kappa J_c<1$. The correction $W$ accounts for both subtracted large weights
by symmetry, as the partner ranges from $1/2$ to $K-u$.

The following are upper bounds, rounded outward after interval integration.

| Profile | $S$ | $J_c$ | $S+\kappa J_c$ at the stated sufficient multiplier |
|---|---:|---:|---:|
| $C_F$ | 0.707607026 | 0.127605100 | 0.999998800 |
| $C_L$ | 0.705012941 | 0.127830095 | 0.999998781 |

The last column uses unrounded enclosures.

## A measure on the large sizes

Use the obstruction multiplier $k$ and cutoff $a$ in the corresponding row. Start with configurations of
two large sizes, with measure $k\,du\,dv/(uv)$ on $\Omega$. Put
$$
 J=\int_\Omega\frac{du\,dv}{uv},\qquad
 E=\int_\Omega(K-u-v)\frac{du\,dv}{uv}.
$$
Make the following replacement on the face
$1/2<x<y<z,\ x+y+z=K$. For each triple, add the configuration
$(x,y,z)$ of measure $k\,dx\,dy/(yz)$ and remove its three
two-size configurations with the same measure, using the three
projections onto pairs. Each projection has absolute Jacobian one.
A projected pair has a unique possible third size, so the images are
disjoint up to boundaries. In every projection the removed density
is at most the original density since $yz$ is the largest pair
product. This leaves a nonnegative measure. The pair marginal is
unchanged, and the single-size marginal can only decrease because
each size previously occurred twice and now occurs once.

The mass added in triples is $kB$, where
$$
 B=\int_{1/2}^{K/3}\int_x^{(K-x)/2}\frac{dy\,dx}{y(K-x-y)}
  =\int_{1/2}^{K/3}\frac{\log((K-2x)/x)}{K-x}\,dx.
$$
The total mass becomes $k(J-2B)$. The residual small size
$T=K-\sum_j u_j$ has integral $k(E-KB)$ since the removed
three residual sizes sum to $K$ and the triple has zero residual.

Finally add configurations with one large size on $[a,1)$ with
measure $\lambda d(u)\,du$, where
$$
 d(u)=\frac{C(u)-k\log(2(K-u))}{u},\qquad
 S_d=\int_a^1d(u)\,du,\quad R=\int_a^1(K-u)d(u)\,du,\quad
 \lambda=\frac{1/2-k(E-KB)}{R}.
$$
Indeed the original pair measure has single-size marginal
$k\log(2\min(1,K-u))\,du/u$, bounded by $C(u)\,du/u$
as $C\ge4$ and $k\log 2<4$. On $[a,1)$ the difference
is exactly $d(u)\,du$. The rational calculation below gives
$$
 0.9999<\lambda<1,\qquad \lambda S_d>0.55,\qquad
 M=k(J-2B)+\lambda S_d>1.000001 .
$$
Consequently the resulting measure $\mu$ has total mass $M$,
single-size marginal bounded by $C(u)\,du/u$, pair marginal
$k\,du\,dv/(uv)$ and $\int T\,d\mu=1/2$.

## Partitioning the residual small size

Discard zero residuals. Keep each $0<T\le 1/2$ as one piece.
For $T>1/2$, split it into $X,T-X$, choosing $X$ uniformly
on $[T-1/2,1/2]$. All residuals are below one. The resulting
expected counting measure of pieces is $g(t)\,dt/t$, where
$$
 f(t)=\frac1s\log\frac{\min(1,s-1/2)}{\max(1/2,s-1)},\qquad s=K-t,
 \qquad
 g(t)=k t f(t)+\int_{1/2<T\le1/2+t}\frac{2t}{1-T}\,d\mu .
$$
Here $f(t)\,dt$ is the pushforward of $du\,dv/(uv)$ by
$t=K-u-v$, obtained by integrating $1/(u(s-u))$ over the
ordered half of the section. All pairs removed in the triple
replacement had residual $>1/2$. All added singles also have
residual $>1/2$. This accounts for the first term of $g$.
Size conservation gives $\int_0^{1/2}g=1/2$.

The function $g$ is bounded and nondecreasing. In fact $f$
increases for $0<t<1/6$. For $1/6<t<1/2$,
$f=\log(2s-1)/s$ and $f'\ge-2/(s(2s-1))\ge-9/7$.
Up to $t=1/4$ on this interval, $f\ge(2/3)\log(11/6)>1/3$,
so $(tf)'>0$. For $t\ge1/4$ all singles already contribute
to the integral in $g$, because $K-a<3/4$. Their contribution
is linear with slope at least $6\lambda S_d>3$, exceeding the
maximum possible loss $9k/14$ from $ktf$. The remaining
integral contribution is nondecreasing.

We now refine this distribution to the exact small-size marginal
$dt/t$ in the limit of finite partitions. Put
$$
 b(t)=\frac1t\int_0^t g,\qquad H(t)=g(t)+2(1-b(t)),\qquad
 p(t)=1-1/H(t).
$$
Since $b(t)\le g(t)$ and $b(t)\le b(1/2)=1$, we have
$1\le H\le\|g\|_\infty+2$ and $0\le p\le p_*<1$.
For a density $v(t)\,dt/t$, split a piece $y$ with probability
$p(y)$ at a uniform point of $(0,y)$, keeping it permanently
otherwise. The new active density is $(Uv)(t)\,dt/t$, with
$$
 (Uv)(t)=2t\int_t^{1/2}\frac{p(y)v(y)}{y^2}\,dy .
$$
For $v\ge0$, $\int Uv=\int pv\le p_*\int v$ by Tonelli.
Also $H=g+UH$, by integrating
$((b(y)-1)/y)'=(H(y)-1)/y^2$ and using $b(1/2)=1$.
Therefore $\sum_{j\ge0}U^jg=H$ almost everywhere by iteration
and the contraction in $L^1(dt)$.

After $n$ rounds stop all remaining pieces. Every partition is
finite and the small-size counting density relative to $dt/t$ is
$$
 (1-p)\sum_{j<n}U^jg+U^ng .
$$
This is bounded by $H$ and tends almost everywhere to
$(1-p)H=1$. Dominated convergence against $h(t)\,dt/t$
is valid even for signed $h$. Integrate the pointwise certificate
for these finite partitions and let $n\to\infty$. The large
marginal bounds give $M\le \mathcal B_k$, proving the claim by
monotonicity in $\kappa$.

## Rational enclosures

The script uses exact fractions and 2048 equal subintervals per smooth piece. It computes enclosures directly without using rounded decimal outputs. For $J$ and $E$ integrate $f(t)$ and $tf(t)$ over $0<t<2/3$, respectively. The following estimates justify all numerical error
allowances. In each logarithm $1\le x\le2$, so $z=(x-1)/(x+1)$
lies in $[0,1/3]$. The ten terms through $2z^{19}/19$ in
$2\operatorname{arctanh}z$ have remainder bounded by
$2z^{21}/(21(1-z^2))<2\cdot10^{-11}$. Every logarithm coefficient
has magnitude at most 3. Rounding each integrand down at scale
$10^{12}$ leaves total pointwise error below $10^{-10}$.

The composite midpoint error on an interval of length $L$ with
step $\delta$ is at most $L\delta^2\sup |F''|/24$.
For $f$, the logarithm is $-\log(s-1)$ or $\log(2s-1)$,
with absolute value and first two derivatives bounded by $1,2,4$.
Since $s\ge1$, this gives $|f'|\le3,\ |f''|\le10$ and
$|(tf)''|\le13$. For the integrand of $B$, the logarithm
has corresponding bounds $1,6,17$ and $K-x>1$, so 50 bounds
the second derivative. On $[a,1]$, $C=36/(13-9u)$ or $C=108/(34-21u)$
has bounds $9,21,92$. The logarithm of $2(K-u)$ has bounds
$1,1.5,2.25$. With $u>0.9$ the product rule gives 400 as a
common bound for the second derivatives of $d$ and $(K-u)d$.

The linear coefficients in
$V$ have magnitude at most one and slope of magnitude at most
$1.4$, so 20 bounds the second derivatives of its integrands.
On $[a_r,1]$ the function $w(u)/u$ and its first two derivatives
have bounds $0.2,2,4$. The corresponding bounds for $C$
are $9,21,92$ and for $\log(2(K-u))$ they are $1,1.5,2.25$.
The product rule thus gives second derivative bounds of 200 for
the large term of $S$, and 20 for $W$.

## The arithmetic estimate still needed

Let $K_P=\log N/\log P\to K$ with $N$ even and $P^{5/3}\le N$. Put $I=\{\ell:3\le\ell\le P,\ \ell\text{ prime}\}$ and $u_q=\log q/\log P$. In the formula for the weight $c$ use $K_P$ in place of $K$, including in the cutoff $K_P-1/2$ in place of $7/6$, and write $c_P$ for this weight. Use $a_r=K_P-1/r$ in $w$. All strict inequalities in the pointwise proof persist near $K$. The sum of sizes for a row is $K_P-\delta_\ell$ with $0\le\delta_\ell\ll P/(N\log P)$.

A sufficient input for the row of the table with profile $C_L$ is the uniform inequality
$$
 \frac1{|I|}\sum_{\ell\in I}
 \sum_{\substack{\sqrt P<q<q'<P\\ q,q'\ \mathrm{prime}\\qq'\mid N-\ell}}
 c_P(u_q,u_{q'})
 \le 2.30764\,J_c+o(1). \tag{P}
$$
Use $2.29138$ and the corresponding weight for $C_F$. Here $J_c$ is always the limiting integral for the selected slope. The inequality is open. It concerns all rows and has no selection by a lower tail.

To see the implication, assume restricted support with prime factors below $P$. Rows with a repeated prime above $\sqrt P$ have density $o(1)$ by Lemma L1 of the repository or by the distinct-base bound (4) in the height note. In the latter argument each prime square exceeding $P$ occurs in at most one row. On the remaining rows sum the certificate over $\ell$. Small factors, with multiplicities, cost at most $r/2+o(1)$ by Bombieri–Vinogradov, Brun–Titchmarsh on the short transition and the prime power bounds of the [height note](chatgpt-2026-12-19-height.md). The large singles cost at most $S-r/2+o(1)$ by upper sums on compact dyadic ranges, then trimming the endpoint as in section 4 of the [dispersion note](chatgpt-2026-12-19-dispersion.md). The factors $1/u$ come from converting $\log q$ to $\log P$. The single weights converge uniformly as $K_P\to K$ and the normalized integrals have fixed slack. Thus (P) would contradict the pointwise inequality. The numerical calculation proves the slack only.

If a sieve delivered the multiplier $2/\theta$, the sufficient level for the second row would be $2/2.30764$. The signed determinant estimate for a single modulus does not deliver this. In the direct substitution $q\mapsto qq'$ with $qq'\asymp P^s$, $s>1$, the diagonal estimate $\sqrt{P\,P^s S_0}$ already exceeds $P$ for every outer sieve scale $S_0\ge1$. A gain on just the off-diagonal in that estimate cannot repair the loss.

## Next action

An independent review can test the two sides separately with the supplied script. The open arithmetic problem is to control (P), or to exploit additional information about the cofactor that is absent from the continuum model.

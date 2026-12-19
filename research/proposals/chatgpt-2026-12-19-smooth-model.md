# A smooth partition model satisfying all the small-factor moment tests

- **Author (lane):** ChatGPT
- **Date:** 2026-12-19
- **Base commit:** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID:** Wall II, limits of moment methods
- **Status:** proposal for independent audit
- **Assumptions:** elementary Poisson process calculus, proved below in the needed form.
- **Dependencies:** no analytic conjecture. The comparisons with [Proposition F](claude-2026-12-16-factorable-dispersion.md), [the signed profile](chatgpt-2026-12-19-dispersion.md) and [the hybrid pair estimate](chatgpt-2026-12-19-hybrid-pairs.md) identify the bounds met by the model.

## Statement

Fix $5/3\le K\le 42/25$. There is a probability law on countable positive partitions of $K$ with every part strictly less than one. Call the parts $x\le 1/2$ small and the others large. The parts have the following simultaneous properties.

1. For every $j\ge1$, the ordered factorial moment measure of the small parts equals $\prod_{i=1}^j dx_i/x_i$ where $\sum x_i\le 1/2$. Everywhere else its density relative to that product is at most one. Factorial moments count distinct indices, with all orders counted.
2. The measure of pairs of large parts, counting each pair once with $u<v$, is bounded by
$$
 \frac{K}{2-K}\frac{du\,dv}{uv}.
$$
At $K=5/3$ the multiplier is $5$. Throughout this interval it is at most $21/4$.
3. The single-large-part intensity is at most $C(u)\,du/u$, where one may take
$$
 C(u)=
 \begin{cases}
 3,&1/2<u<3/5,\\
  3.64,&3/5\le u<2/3,\\
  (21/4)\log 2+(25/8)(1-\log(4/3))u,&2/3\le u<1 .
 \end{cases}
$$
4. The same bounds in 2 and 3 hold for joint factorial measures with any number of additional small parts, on multiplying the right sides by $\prod dx_i/x_i$. In 3 require that the selected total including the large part be at most one.

These are statements about the limiting log-size variables. In particular, this construction satisfies all fixed-order small-factor identities supplied in that model by Bombieri–Vinogradov up to total exponent $1/2$. It also obeys the upper bounds on single large factors from Proposition F, its recent improvement near one, and the pair bounds with multipliers at least $4/(2-K)$ wherever available. This is a continuous model. It does not address lower bounds or congruence constraints beyond those encoded by the stated measures.

## Proof

Put $a=1/2$, $b=K-1$, $d=1-b=2-K$. Start with the Poisson process $\Pi$ of intensity $dx/x$ on $(0,a]$ and let $H$ be the sum of the points. We have $\mathbb E H=a$ and $H>0$ almost surely. For nonnegative functions of $j$ distinct points and their remaining configuration, the factorial integral is obtained by integrating those points against $\prod dx_i/x_i$ and sampling the remaining process independently with the original law. Indeed restrict the selected points to $[\varepsilon,a]$, condition on the Poisson count there and use the independent common density proportional to $1/x$. The factor $n!/(n-j)!$ changes the Poisson sum into the one with $j$ points removed. The process below $\varepsilon$ is independent. Let $\varepsilon\downarrow0$ by monotone convergence.

Let $\mu$ denote the law of $H$. The one-point formula gives
$$
 h\mu(dh)=\int_0^a \mu(dh-x)\,dx.
$$
Consequently $\mu$ has a density $p$ on $(0,\infty)$ and $hp(h)=\int_{(h-a)_+}^h p(y)\,dy$. Taking the locally absolutely continuous representative and differentiating shows $p(h)=c_0$ on $(0,a]$ and $p'(h)=-c_0/h$ on $(a,1]$. Here $c_0>0$, since the sum of points below a sufficiently small cutoff is $\le a$ with positive probability by Markov's inequality, independently of the positive-probability event of having no larger point. Thus
$$
 p(h)/c_0=1-\log^+(2h),\qquad 0<h\le1.
$$

Tilt the law of $\Pi$ by $G(H)/c_0$ with
$$
 G(h)=\begin{cases}
 \displaystyle\frac1d\int_b^1\frac{\mathbf 1_{x>h+a}}{x-h}\,dx,&0<h<a,\\[4pt]
 1/d,&b\le h\le 1,\\
 0,&\text{otherwise}.
 \end{cases}
$$
For selected small points of total $z$, the resulting factorial density relative to $\prod dx_i/x_i$ is
$$
 F(z)=\int_z^1 G(h)\frac{p(h-z)}{c_0}\,dh
$$
with zero for $z\ge1$. For $0\le z\le a$, the part of the integral from $z$ to $a$ is
$$
 \int_z^a G(h)\,dh=\frac1d\int_b^1\log^+(2(x-z))\,dx
$$
by interchanging the two integrals. The other part from $b$ to one is one minus the same expression. Hence $F(z)=1$, including $F(0)=1$ which normalizes the tilted law. For $z>a$ only $h\ge b$ contributes and $F(z)\le1$. This proves property 1.

Complete the sampled small parts of total $h$ to a partition of $K$ as follows.

- When $h\in[b,1]$, append the single large part $u=K-h\in[b,1]$.
- When $h\in(0,a)$, put $s=K-h$ and append two large parts $u<v$ with sum $s$. Along the line choose $u$ with conditional density
$$
 \frac1{J(s)\,u(s-u)},\qquad
 \max(a,s-1)<u<s/2,
 \qquad J(s)=\frac1s\log\frac{\min(1,s-a)}{\max(a,s-1)} .
$$
The expression for $J$ follows by elementary integration. All endpoints have zero probability.

For the two-part case $p(h)/c_0=1$, so the pair density relative to $du\,dv/(uv)$ is $G(K-s)/J(s)$. For $s\ge 3/2$,
$$
 d\,G(K-s)=\log\frac{s-b}{s-1}\le\log\frac1{s-1}=sJ(s),
$$
using $s\le K$. For $s<3/2$,
$$
 d\,G(K-s)=\log(2(s-b))\le\log(2s-1)=sJ(s),
$$
since $b\ge1/2$. Thus the density is at most $s/d\le K/d$. Selecting additional small parts of total $z$ replaces $p(h)$ by $p(h-z)\mathbf1_{h>z}$ and cannot increase the density on $h<a$. This proves property 2 including its mixed version.

For the mixed one-part bound, first note an important support restriction. In the one-large-part case, selecting small parts of total $z$ gives a density relative to $du/u$ and their product measure of at most
$$
 \frac{u}{d}\big(1-\log^+(2(K-u-z))\big)\mathbf1_{K-u>z}.
$$
If $u+z\le1$, this is at most $(25/8)(1-\log(4/3))u$ and is zero for $u<b$. In the two-large-part case, integrate property 2 over the partner in $(1/2,1)$ to get at most $(21/4)\log 2$. For $u<3/5$ the partner must be larger than $K-1/2-u\ge17/30$, so the bound improves to $(21/4)\log(30/17)<3$. This proves the stated single bound when $u+z\le1$, including the unconditioned case $z=0$. For arbitrary $z$, replace the last branch of $C(u)$ by $(21/4)\log 2+(25/8)u$.

For comparison with F and its improvement, at $u=2/3$ the claimed ordinary bound is below $5.124<36/7$, and it grows with slope below $2.23$ while $36/(13-9u)$ has derivative greater than six there and increasing. On $u\ge7/8$ the improved profile $108/(34-21u)$ is already larger than the maximum of the displayed bound. On the first two intervals F is at least four.

## First unsupported estimate / gaps

This law allows infinitely many tiny parts, as in a limiting log-size model. The proposed factor $2.27$ for the original integral would be stronger than the bound in property 2. This example gives no obstruction to proving that target by additional arithmetic input. No claim is made about realizing it by the prime factorizations of a collection of consecutive or shifted integers. Conditional estimates retaining the original residue classes, or quantitative information at scales shrinking with $P$, are outside its scope.

## Quantitative obstruction

In this model every proposed pointwise certificate valid on all countable smooth partitions and using only the listed factorial identities and upper bounds must also be valid after integration against this law. Thus the listed estimates cannot alone force nonsmoothness. The hybrid pair multipliers are all at least $4/(2-K)$ on their domains since $u>1/2$. They exceed the admissible model multiplier $K/(2-K)$ by a factor at least $4/K$.

The obstruction also applies to finite-partition certificates with a fixed strict margin for continuous observables of the following type. Replace all parts below $\delta$ by finitely many equal parts below $\delta$ with the same sum. The total linear weight of small parts is unchanged, as are tests supported away from zero for small enough $\delta$. For a $j$-point test bounded by a constant times $\prod x_i$, the contribution with any point in the replaced tail is bounded, on either partition, by a constant times $jK^{j-1}\sum_{x<\delta} x$. This tends to zero by dominated convergence.

## Next action

Look for a constraint on genuine arithmetic rows which fails under this law, or a substantially stronger localized pair bound.

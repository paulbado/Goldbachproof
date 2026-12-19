# A size model with large excess on every cut and every small cofactor layer

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 3556311e089b91513e8c5d230e10130ec04ec310 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Limitation of specified moment and cut tests. This does not construct a bad arithmetic height.
- **Checks** [Rational margins](../../scripts/planted_part_20261219.py)

**Arithmetic limitation.** The [two-statistic determinant in §7](chatgpt-2026-12-19-composite-pair-cuts.md) excludes this particular composite extension for actual integers. The example below concerns the listed size tests alone.

## 1. What the example realizes

Fix $5/3\le K\le1.68$. A row is modeled by a random partition of $K$ into countably many positive parts, the analogues of prime-factor logarithms in base $P$. Use reciprocal size measure $d\nu(u)=du/u$. Factorial intensities below are densities against products of this measure, counting ordered lists of distinct parts.

Put $b=3/4$, $d=K-2b$, $I=(b,K-b)$ and $a=2671/2000$. We give a probability law for prime rows with all parts below one. It has the following properties.

1. The factorial intensity of every finite order equals one whenever the selected total is at most $3/4$. In fact there is such an example through **any** fixed cutoff strictly between $K-1$ and $K/2$ if no intensity caps are required.
2. At cutoff $3/4$, single intensities are at most $5.5$ and all ordered factorial intensities are at most $10$. These meet the upper single profiles of [combined levels](chatgpt-2026-12-19-combined-levels.md) and the pair upper multipliers of the critical-range argument.
3. At the [deficit core](chatgpt-2026-12-19-deficit-core.md) cutoff $1/41$, one can assign joint partition laws to the composite labels so that their mixture with the prime rows gives the ordinary law **exactly**. Each label still has all factorial identities through total $3/4$.
4. There is a single interval $H$ of reciprocal mass above $.1$ on which, in every layer of prescribed small parts with total at most $.001$, the internal weighted degree is above $.63$ and every cut with positive prediction has actual-to-predicted ratio above $8$. Both original signed endpoint tests hold with room to spare.

This is a continuous model of size data. It does not assign residues at an integer $N$, realize a simple graph of actual primes, or impose the separate index-divisor identities of [conditional marginals](chatgpt-2026-12-19-conditional-marginals.md). In particular, matching the ordinary law on the whole composite pool together with the primes is weaker than matching it on every prescribed subpattern of the index. The example isolates which parts of the graph tests can hold together without such extra constraints.

## 2. An ordinary partition and its change of law

For total $T>0$ the ordinary law splits off a uniformly chosen amount in $(0,T)$ and repeats independently at the remaining total. The expected remainder after $j$ draws is $T/2^j$, so by monotone convergence the total of the parts is $T$ almost surely. Its ordered factorial density of order $k$ at $x_1,\ldots,x_k$ is $\mathbf1_{s<T}$, where $s=\sum x_j$.

Indeed, recursively separate tuples omitting the first draw from those including it. In the proposed formula the former contribute $(T-s)_+/T$ by integrating the first draw. The latter contribute $\mathbf1_{s<T}\sum_j x_j/T$ by induction on $k$, since specifying the first draw at $x_j$ contributes $x_j/T$ against $d\nu(x_j)$. These sum to the proposed density. For uniqueness, iterate the recursion on the omitted branch. On restricting selected sizes to $x_j\ge\epsilon>0$ the number of tuples is bounded by $(T/\epsilon)^k$, and the proposed measure is finite there as well. The remainder of the recursion vanishes since the remaining total tends to zero. Let $\epsilon\downarrow0$.

Under the ordinary law $P_0$ of total $K$, reweight by
$$
             L=\frac1d\sum_{u\in I} u .
$$
The sum runs over parts of the sampled partition. The single intensity gives $\mathbb E_0 L=|I|/d=1$. Thus $P_*=L P_0$ is a probability law. It has a part in $I$ almost surely and the rest have sum below $K-b<1$. In particular all parts are strictly below one. The density $L$ is at most $K/d\le10$.

For $s<K$ the new factorial intensity at any tuple is
$$
           f_*(x_1,\ldots,x_k)=
           \frac{(\min(K-b,K-s)-b)_++\sum_{x_j\in I}x_j}{d}.       \tag{1}
$$
It is zero for $s>K$. This follows by expanding $L$ according as the weighted part is unselected or selected. Ignore null boundaries throughout. In particular $f_*=1$ for $s\le b$. The same argument works for every $K-1<b<K/2$, with the bound $K/(K-2b)$ in place of $10$.

For the rest of this note fix $b=3/4$. The single intensity is one below $b$, $(K-b)/d\le5.5$ on $I$, and zero above $K-b$. On $I$ the largest continuous level in (3) of combined levels is bounded by the value at $K=5/3,t=b$ by monotonicity, and this is less than $2/5.5$ as checked in the script. Below $b$ the single bound is automatic. All two-part densities are at most $10$ and vanish on pairs of medium parts both in $(1/2,b)$. For the nonzero pairs with both parts above $1/2$, the larger part exceeds $K-1$ and the upper multiplier $2/(1-K/2)$ is at least $12$.

## 3. Signed deficits with ordinary combined mass

The composite pool of deficit core uses rough labels with least part above $1/41$ and between two and ten parts. Its reference mass is
$$
 C=\sum_{j=2}^{10} R_j(41),\qquad
 R_j(41)=\frac{1}{(j-1)!}
       \int_{y_i\ge1,\ \sum_{i=1}^{j-1}y_i\le40}
            \prod_{i=1}^{j-1}\frac{dy_i}{y_i}.
$$
This is the ordinary rough simplex formula, obtained by distinguishing one part of the index with its log weight. Using the cubes $[1,40/(j-1)]^{j-1}$ for $2\le j\le4$ gives $C>11$. Assign to every label in this pool the residual probability law
$$
               P_c=\frac{(1+C)P_0-P_*}{C}.
$$
It is nonnegative by $L\le10$ and has total mass one. Its factorial intensities through total $b$ equal one by (1). This treatment allows large parts above one on the composite rows.

For a row write $X$ for the sum of all parts at most $1/2$ and put $F=1-aX$, $m=1-a/2=.33225$. Its mean under each law is $m$. For prescribed extra small parts $z_1,\ldots,z_j$ of total $z\le.001$, let $Y_z(u)$ be the prime-row intensity of the selected tuple $(u,z_1,\ldots,z_j)$ weighted by $F$, for $u>1/2$. It includes the contribution of the prescribed parts to $X$. Let $Y_z^0,Y_z^c$ be the corresponding ordinary and composite quantities. Define the composite deficit $Z_z(u)=C(m-Y_z^c(u))$. These model the normalized scores on a modulus extended by the prescribed factors, with the same centering as the original score. For $u\le K-b$,
$$
 \begin{aligned}
 Y_z(u)&=(1-az) f_*(u,\mathbf z)
             -a\int_0^{1/2} f_*(u,\mathbf z,t)\,dt,\\
 Y_z^0(u)&=m-az,\\
 Z_z(u)&=Y_z(u)-m+(C+1)az .
 \end{aligned}                                                     \tag{2}
$$
The second line holds since $u+z+1/2<K$. The third uses the exact mixture. In particular $Z_0(u)=Y_0(u)-m$.

For $u\in I$ the density in the integral is at most $f_*(u,\mathbf z)$. Therefore
$$
       Y_z(u)\ge (m-az)\frac{K-b-z}{d}>1.69 .
$$
Also $|f_*(u,\mathbf z)-f_*(u)|\le z/d$, and likewise for the integrand. It follows from (2) that $|Y_z-Y_0|\le(1+a/2)z/d+5.5az$. The same bound with $(C+1)az$ added holds for $Z_z$. Since $C\le41$ by the recurrence $R'(s)=R(s-1)/(s-1)$ for $R=\sum_jR_j$, starting from $R=1$ on $[1,2]$, these changes are both below $10^{-5}$ when $z\le10^{-11}$.

For completeness, on $1/2<u\le b$, (1) gives
$$
 Y_0(u)=1-a(K/2-u).
$$
Indeed the integral in (2) at zero extra total has integrand one up to $t=b-u$ and then decreases linearly to zero at $K-b-u<1/2$. Thus $Y_z(u)\ge1-a(K/2-u)-z/d-az>.53$. In both ranges the original thresholds $.42001,.08776$ hold at all tested totals by (2).

## 4. One set for all cuts

Use $c_K(x,y)=\max(1/3,1-a(K-x-y)-w_K(x)-w_K(y))$, with $w_K(t)=(1-a(K-t))_+$. Let
$$
   H=(b,(K-.001)/2),\qquad w=|H|=(d-.001)/2,\qquad
   h=\nu(H)=\log(1+w/b)>.1.
$$
For $x,y\in H$ and every prescribed layer above we have $x+y+z<K$ and $w_K(x)=w_K(y)=0$ since $ab>1$. The actual and predicted kernels against $d\nu(x)d\nu(y)$ are respectively
$$
      c_K(x,y)f_*(x,y,\mathbf z)
          =c_K(x,y)\frac{x+y}{d},\qquad c_K(x,y)=1-a(K-x-y).
$$
The predicted kernel is unchanged by the choice of layer. Write $T_z(A,B),J(A,B)$ for integrals on disjoint measurable sets $A,B\subset H$, $T_{H,z},J_H$ for half the integrals on $H\times H$, and $D_z(x),D^0(x)$ for the single-variable integrals in $y\in H$. These are the continuous versions of the row-normalized quantities, including the reciprocal normalization for prescribed factors.

Since $(x+y)/d\ge 2b/.18>8$ and $c_K\ge1-.18a>.75$, for every such layer
$$
 \begin{aligned}
 T_z(A,B)&\ge 8J(A,B),\\
 D_z(x)&>.63,\\
 D_z(x)&>.00008+2.28001D^0(x),\\
 T_{H,z}&>.00008 h+2.28001 J_H+.00006 .
 \end{aligned}                                                     \tag{3}
$$
In the third line use $D^0(x)>.75h$ and in the fourth $J_H>.75h^2/2$. Thus even a single interval meets these cut requirements in all the layers. The first inequality is strict when the prediction is positive.

There is also a surplus over the raw degree budget. For independent points in $H$ distributed according to $d\nu/h$ the mean of either coordinate is $w/h$. Convexity of $s\mapsto s(1-a(K-s))$ gives
$$
 \frac{T_{H,z}}h\ge \frac wd\big(1-a(K-2w/h)\big)>.428 .
$$
Use $w/h\ge2b(b+w)/(2b+w)$ by the trapezoidal upper bound on the integral of $1/t$, $d\le.18$, and $w\ge(1/6-.001)/2$. In particular $T_{H,z}>.42h+.00022$. The checker uses rational comparisons and positive partial sums of the series for twice the inverse hyperbolic tangent to bound the needed logarithms from below.

The example leaves the arithmetic question intact. A proof excluding the required graph must use more than the displayed marginal identities and continuum cut bounds, for instance restrictions linking the actual residues of distinct moduli, or finer conditioning on the factorization of the index.

## 5. The entire selector and larger composite pools

In the same critical range, at zero extra total, the active set $G$ for either threshold $.42001$ on $Y_0$ or $.08776$ on $Z_0$ is exactly $(1/2,K-b)$ up to endpoints. Above $K-b$ the prime intensity vanishes, and (2) at $z=0$ gives $Z_0=-m$ there as well, since $u+1/2<K$ throughout $u<1$. The conclusion is unchanged on enlarging the pool by any finite mass of additional labels, each with law $P_0$. This includes the pool with threshold $1/x$ and every multiplicity at least two for fixed $x\ge41$. At positive layer total $z$, the change on the added labels in the composite deficit is $az$ times their reference mass. For the [full-band selector](chatgpt-2026-12-19-full-band-cuts.md) in this critical range the enlarged mass is at most $75$ by the same recurrence bound, so $z\le10^{-11}$ still gives score changes below $10^{-5}$. For still larger pools take the layer total sufficiently small depending on the mass.

No part in the prime law has a positive single charge, and at most two parts can exceed $1/2$, since one part is above $b$ and the remainder has total below $1$. On rows with just one such part we have $F\le 1-ab<0$, and on rows with two the edge contributes at least $F$. Consequently $T_{G,0}\ge m$. Take $J_G$ with the usual cutoff $x+y\le K$. Outside the block $(1/2,b)^2$ every feasible pair of $G$ has intensity at least $b/.18$ by (1). The prediction from the block itself is at most $(1-a/6)\log^2(1.5)/2$. Hence with $\kappa=2.28001$ we obtain
$$
 T_{G,0}-\kappa J_G\ge m(1-.18\kappa/b)
           -\tfrac12\kappa(1-a/6)\log^2(1.5)>.004 .
$$
Thus the model accommodates both the initial excess on the entire selector and the cut requirements on a single common subset. The statement about enlarging the pool does not impose ordinary identities separately on arbitrary subcollections of the original pool.

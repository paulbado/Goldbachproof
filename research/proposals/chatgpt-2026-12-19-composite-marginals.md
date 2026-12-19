# Why neither composite type can simply be omitted from the moving-cutoff test

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Limitation of specified first-moment inequalities, proposed for independent review. No arithmetic counterexample.
- **Inputs** [Smooth partition law](chatgpt-2026-12-19-smooth-model.md), [composite logarithmic test](chatgpt-2026-12-19-composite-log.md), [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md).
- **Checks** [Rational bounds](../../scripts/composite_marginals_20261219.py)

## 1. Which constraints are retained

Fix $K=5/3$. One unit of index mass corresponds to $P/\log P$. Use $t=\log_P q$ for the size of a prime divisor of the complement. A density $w(t)$ means expected log mass $w(t)\,dt$, or expected count $w(t)\,dt/t$. For $x>1$ keep the indices whose least prime factor exceeds $P^{1/x}$. The limiting index masses by multiplicity are
$$
 R_1(x)=\mathbf1_{x\ge1},\qquad
 R_j(x)=\int_{j-1}^{x-1}R_{j-1}(v)\frac{dv}{v}\quad(x\ge j),\qquad
 R_j(x)=0\quad(x<j),\quad j\ge2 .
$$
Write $R=\sum_{j\ge1}R_j$. For the count of retained indices use all the ordinary $R_j$ simultaneously. For composite indices of type $j$, use a Lebesgue label $y>0$, retaining $0<y\le R_j(x)$ at cutoff $x$. This realizes the nested family of roughness thresholds.

There are two marginal models, each with **no prime-index mass above $t=1$**. In the first all composite types except $j=2$ have ordinary intensity one, pointwise in size and label. In the second all composite types except $j=3$ have ordinary intensity one. Hence $D_3=0$ in the first and $D_2=0$ in the second, even if one changes the moving cutoff or restricts the prime-size range. In both models:

1. The prime rows have the smooth partition law of the linked note, with all its small-part identities. For every composite label the log density equals one below $1/2$, integrates to $K$ over the entire range, is nonnegative and gives expected count at most one above $t=1$.
2. For every $x>1$ the total log density $B(t,x)$ on retained indices satisfies **both** rough linear-sieve inequalities
$$
        E(dx)/d\le B(t,x)\le C(dx)/d                             \tag{1}
$$
for $0<d\le d_*(t)$, with
$$
 d_*(t)=
 \begin{cases}
  1&0<t\le1/2,\\
  \max(1-t,(13-9t)/18,(34-21t)/54)&1/2<t<1,\\
  .16&1<t<K .
 \end{cases}
$$
Here $C(s)=2\sum_{h\ {\rm odd}}R_h(s)$ and $E(s)=2\sum_{h\ {\rm even}}R_h(s)$ for $s\ge1$. Extend $C=2$, $E=0$ below one. All density equalities are up to null endpoints. These are the usual upper and lower normalized functions $s e^{-\gamma} F(s)$ and $s e^{-\gamma} f(s)$, by the recurrence below. The range of levels intentionally includes the stronger signed profile near one.

These constraints alone cannot force a deficit on one prescribed composite type, even while using every size cutoff. The two models are separate. Simultaneous vanishing of both deficits would contradict the composite logarithmic test. This construction only supplies marginal measures on the composite rows. It does not realize the divisibility relations $q\mid N-i$, or even joint partitions for those rows. In particular it leaves open additional tests using joint divisibility, forced index factors, or products of counts.

## 2. Construction

Let $m(t)$ be the log density from the smooth partition law at prime indices on $1/2<t<1$. With $b=2/3$, it is
$$
 m(t)=3t(1-\log(2(K-t)))\mathbf1_{t\ge b}
    +\int_{\max(K-1/2,t+1/2)}^{\min(K,t+1)}
                        \frac{A(s)}{s-t}\,ds ,
$$
$$
 A(s)=3s\begin{cases}
     \log(2(s-b))/\log(2s-1)&K-1/2<s\le3/2,\\
     \log((s-b)/(s-1))/\log(1/(s-1))&3/2<s<K.
 \end{cases}
$$
Indeed the first term comes from a single large part. With two large parts the pair density in the linked note is $A(s)$ relative to $du\,dv/(uv)$ with $u<v$, $u+v=s$. Integrating over the other part gives the integral. The small log mass is $1/2$, so $\int_{1/2}^1 m(t)\,dt=7/6$. The checker gives $.79<m(t)<3.32$.

Choose the exceptional composite type $j\in\{2,3\}$. On $1/2<t<1$ let its cumulative log density through label $y$ be
$$
 H_t(y)=
 \begin{cases}
 (y+1-m(t))_+&m(t)\ge1,\\
 y+(1-m(t))\min(y,1)&m(t)<1 .
 \end{cases}
$$
The per-label intensity $w_y(t)=\partial_y H_t(y)$ exists for almost every label and lies between zero and two. For $0<t<1/2$ take density one. At $1<t<K$ use the constant
$$
         c_y=\frac{7/6-\int_{1/2}^1 w_y(t)\,dt}{2/3}.
$$
Thus $1/4\le c_y\le7/4$ and $c_y\log(5/3)<1$. Every label has the correct total logarithm. All unaltered composite types have density one everywhere.

On $1/2<t<1$, with $y=R_j(x)$, the total is
$$
 B(t,x)=R(x)+
   \begin{cases}
    (m(t)-1-y)_+&m(t)\ge1,\\
    -(1-m(t))(1-y)_+&m(t)<1 .
   \end{cases}                                                   \tag{2}
$$
For $1<t<K$ it is
$$
       B(t,x)=R(x)-1+\tfrac32\int_{1/2}^1(y-H_t(y))\,dt,            \tag{3}
$$
where the variable of integration is a dummy variable over the lower size interval. For $x\ge14$ both $R_2(x)$ and $R_3(x)$ exceed $2.5$. Then $y-H_t(y)=m(t)-1$, so (2) and (3) both equal $R(x)$. In particular for the earlier [six- and seven-factor tests](chatgpt-2026-12-19-large-factor-indices.md) at $x=25$ both models give excess $\log(1.226)>.20$ on the composite types combined. This follows since the single altered type has exactly one extra unit of density above $t=1$ at that cutoff.

## 3. Checking all levels and cutoffs

The ordinary function $R(x)$ lies between the two bounds in (1) at every $0<d\le1$. Indeed $C=2$ and $E=0$ through $s=2$, then $C'(s)=E(s-1)/(s-1)$ and $E'(s)=C(s-1)/(s-1)$. The difference $G=C-E$ stays positive since $(s-1)G(s)=\int_{s-1}^s G(v)\,dv$ for $s\ge2$ by differentiation and the initial value. A first zero would contradict this identity. To see that $C(s)/s$ decreases and $E(s)/s$ increases, use a first-change argument. If the derivative of $C(s)/s$ first changed sign while the derivative of $E(s)/s$ remained nonnegative, one would have $C(s)/s=E(s-1)/(s-1)\le E(s)/s$, contradicting $G>0$. The reverse first change would likewise force $E(s)/s\ge C(s)/s$. The initial strict derivative signs for $s>2$ sufficiently close to two follow from $C=2$, $E=2\log(s-1)$. This proves the monotonicity. At level one, $R(x)=(C(x)+E(x))/2$. Consequently it suffices to check (1) at the highest level and only where (2) or (3) differs from $R$.

For (3) with $x\le14$, $R(x)-2.74\le B(t,x)\le R(x)+.74$ by $|y-H_t(y)|\le2.32$. The upper bound in (1) is at least $12.5$ and $R(14)<8$. The lower bound is zero for $x\le12$. Above $12$ it is at most $12.5\log(1.24)<3$, whereas $R(12)>6.7$. This settles all sizes above one.

For (2) the remaining comparisons are finite monotone enclosures. The checker takes $t$ cells of length $1/240$, with $b$ an endpoint. For the pair contribution it enlarges the integration interval for an upper bound and contracts it for a lower bound. On $s$ cells of length $1/2400$ it bounds the two monotone logarithms in $A(s)$ separately at their endpoints and uses extrema of $s-t$. A positive series for $2\operatorname{atanh}$ and a geometric tail give rigorous logarithm bounds. For $x$ use cells of length $1/600$ through $14$. Upper and lower sums for $R_h$ take endpoints of $R_{h-1}$ and $1/v$ separately, in opposite directions. All arithmetic for the comparisons is integral with outward rounding.

On each $t$ cell use $d=d_*(t_{\rm left})$. Let $a,c$ bound $m$ from below and above. In an $x$ cell $[v,w]$ with $R_j(v)<c-1$, a positive correction in (2) can be bounded by comparing
$$
              R(w)-R_j(w)+c-1\le C(dv)/d.
$$
Here $R-R_j$ is increasing and is summed directly without subtracting interval errors. For $a<1$ and $R_j(v)<1$ check
$$
          R(v)-(1-a)(1-R_j(v))\ge E(dw)/d .
$$
Every active comparison has margin above $.20$. Elsewhere the ordinary inequalities suffice. This proves the asserted limitation for the entire nested family.

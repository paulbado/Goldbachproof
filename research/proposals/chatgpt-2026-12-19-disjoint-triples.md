# Removing the common triples from the two composite tests

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed necessary conditions for independent review. The prime-index conclusion remains open.
- **Inputs** [Composite log](chatgpt-2026-12-19-composite-log.md), [marked indices](chatgpt-2026-12-19-marked-indices.md), [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md), [ordinary rough counts](chatgpt-2026-12-19-large-factor-indices.md).
- **Checks** [Rational bounds](../../scripts/disjoint_triples_20261219.py)

## 1. Two comparisons

Let $P$ tend to infinity, $N=P^K$ even, $5/3\le K\le2$, $M=P/\log P$. For primes $q$ write $t_q=\log_P q$. Let $W$ denote the total log mass of prime factors above $P$ on the complements of odd prime indices, divided by $M$, as in the composite log note. Put
$$
 X(H)=\frac1M\sum_{\sqrt P<q\le P}t_q
          \sum_{i\le P}H(i,t_q)\left(\mathbf1_{q\mid N-i}-1/q\right).
$$
Use $-X$ for a deficit. For all composite weights below restrict to squarefree $P^{.99}<i\le P$. These restrictions cost $o(1)$ in the normalized sums. Indeed the initial interval has $o(M)$ indices. Repeated factors above the least cutoff $P^{1/3600}$ occur on $O(P^{1-1/3600})$ indices. All weights have bounded multiplicity and per index the actual and reference log masses are bounded.

Use the two meshes from the input notes. For $1/2<t\le1$ define
$$
 k=\max(1001,\lceil600K\rceil),\quad K_+=k/600,\quad
 K_F=\lceil k/2\rceil/300,\quad t_+=\lceil2000t\rceil/2000,
$$
$$
 d=\max(1-t_+,(5-K_+-2t_+)/6),\qquad
 D=\max(1-t_+,(6-K_F-3t_+)/6).
$$
Set
$$
 h=.349,\quad y=\min(.99d,h),\quad z=.01276+.242D,\quad x=.11.
$$
For a triple write $a<b<c$ for the base-$P$ logarithms of its prime factors. For a cutoff $r$ let $E_j(r)$ be the indicator of $\Omega(i)=j$ and $P^-(i)>P^r$. Define $B$ by counting the distinct primes $p\mid i$ with
$$
 d/7<u=\log_P p\le y,\qquad P^{(d-u)/6}<P^-(i/p)<p.
$$
On triples only, replace that count by its minimum with one. This weight vanishes on primes and semiprimes since a mark implies $P^-(i/p)p<p^2\le P^{.698}<i$.

**First comparison.** Put $r=z$ and let
$$
 F_r=E_2(r)+E_3(r)\mathbf1_{b>y},\qquad
 H_r=B(1-E_3(r)).
$$
An expression involving $a,b,c$ multiplied by a triple indicator is always taken as zero off the triples. Uniformly at every height in the band, for sufficiently large $P$,
$$
 \boxed{\quad 2W-X(F_z)+X(H_z)>.220 .\quad}                         \tag{1}
$$
The two weights have disjoint support at each pair $(i,q)$. The ordinary reciprocal-density log mass cancelled from **each** of the two input sums is strictly between $.477$ and $.514$, in units $M$.

**Second comparison.** Now set $r=\min(z,x)$ and take
$$
 F_*=E_2(r)+E_3(r)\mathbf1_{b>y}\mathbf1_{\{a>x\ \mathrm{or}\ b>h\}},
 \qquad H_*=H_r .
$$
Then
$$
 \boxed{\quad 2W-X(F_*)+X(H_*)>.171 .\quad}                        \tag{2}
$$
No index $i$ in either weight can occur in the other, even for different $q$. In fact a triple in $H_*$ has $a\le x$ and $b\le h$, while these two inequalities cannot hold simultaneously for a triple in $F_*$. For both comparisons an upper bound at the displayed threshold, up to $o(1)$, on the composite terms alone would suffice to give $W\gg 1$.

## 2. Cost of counting a triple only once

Let $B_0$ be the count before replacing it by one on marked triples. The proof of (5) in the marked-index note applies with the capped $y$. The interval of conditional sifting only shrinks, so it gives
$$
 W+X(B_0)\ge K-\tfrac12-
  \frac1{2000}\sum_{j=1001}^{2000}
  \left[R(1/y)+\frac{G(7)+6.5G(6)}{d}\right]-o(1).               \tag{3}
$$
Here and below the sum uses $t_+=j/2000$. As in that note $R=\sum_{j\ge1}R_j$, $G(s)=2\rho(s-1)$ with $\rho$ the Dickman function, and $\log594<6.5$. Capping $y$ increases the ordinary cost $R(1/y)$, which is included in (3).

For a triple there can be at most two marks, at the middle and largest primes. For a double mark necessarily $c\le y\le h$. Conversely if $c\le h$ then $a>.99-2h=.292>d/7$ and both larger primes are marked whenever $y=h$. Thus on every cell with $1/2<t\le.647$ there is one duplicate on the whole set $\{c\le h\}$, since $.99(1-.647)>h$.

The number of such triples divided by $M$ tends to
$$
 T=\frac12\int_{1-2h}^h\log\frac h{1-h-v}\,\frac{dv}{v},
 \qquad .004976<T<.004981.                                       \tag{4}
$$
Indeed expand $\log i$ over the three primes, then sum over the distinguished prime by the prime number theorem. The other two exponents $u,v$ satisfy $u,v\le h$, $u+v\ge1-h$ on the limiting face. The reciprocal prime measure is $du\,dv/(uv)$ and these two primes are unordered. The region $u+v<1-h-\epsilon$ costs $o(M)$ since all three factors are capped. The width-$\epsilon$ boundary strip costs $O(\epsilon)M+o(M)$ by the same unrestricted prime estimate. This is the log-weight argument of the ordinary rough count.

Small primes $q\le\sqrt P$ contribute at least $(1/2-o(1))TM$ to the actual log mass on these triples. For detail use the rectangular argument of §5 of the marked-index note, separating the largest prime from the product of the two others. Subdivide the three primes into intervals of fixed small relative width, retaining whole boxes below the product boundary $P$ and respecting the ordering and the cap. Boundary cost at the product cutoff is $O(\epsilon M)+o_\epsilon(M)$ for relative width $\epsilon$, by the prime number theorem on one factor with bounded reciprocal sums on the other two. Ordering boundaries have vanishing relative mass by the same integral argument on a strip about the equal-exponent lines. All three factors exceed $P^{.292}$ and the ordered product coefficient is bounded by unique factorization. For $P^\delta<q\le P^{1/2-\delta}$, $q\nmid N$, the multiplicative large sieve as in (3) of the semiprime note saves a power on each box. Reciprocal density then gives $1/2-2\delta+o(1)$ per retained index on average. Let $\epsilon$ and $\delta$ tend to zero.

The cost in actual mass for the duplicates is consequently at most $(K-1/2)T+o(1)$. The reference mass for them is at least $.147T+o(1)$ by the full coverage just proved. Hence
$$
                 X(B_0)-X(B)\le (K_+-.647)T+o(1).                \tag{5}
$$
Together (3) and (5) give $W+X(B)>.191$. This accounts for the extra cost of allowing $y$ to exceed $1/3$.

## 3. Cancellation and the cost of separating the rows

For either choice of $r$ in §1, the proof of the composite log estimate gives
$$
 W-X(E_2(r)+E_3(r))\ge K-\tfrac12-
 \frac1{2000}\sum_{j=1001}^{2000}
 \left[\frac{C(D/r)}D-R_2(1/r)-R_3(1/r)\right]-o(1),              \tag{6}
$$
where $C(s)=2+2\int_3^{\max(3,s)}\log(v-2)\,dv/(v-1)$. In the second version the argument can exceed four, but remains below five as required in §3 of the semiprime note. The sieve is applied to all rough indices before the other multiplicities are discarded.

On $E_3(r)$ all three primes exceed $P^{d/7}$, since $r>d/7$. The least cannot be marked. The middle prime is marked exactly when $b\le y$, because $a>d/7>(d-b)/6$ in that case. A mark on the largest prime implies a mark on the middle prime. Thus $B E_3(r)=E_3(r)\mathbf1_{b\le y}$. Adding the two inequalities cancels this indicator identically in both the actual and the reference terms. This proves the form of (1).

For (2), a further deletion can only lose the reference mass on triples satisfying
$$
               r<a\le x,\qquad y<b\le h.
$$
Here $y>x$ and $x+2h<1$. In limiting coordinates $c=1-a-b$, so the displayed restrictions ensure $a<b<c$. For each cell the number divided by $M$ tends to
$$
 \int_r^x\log\frac{h(1-a-y)}{y(1-a-h)}
             \frac{da}{a(1-a)}
 \ \le\
 \log\frac{h(1-x-y)}{y(1-x-h)}
        \log\frac{x(1-r)}{r(1-x)} .                              \tag{7}
$$
The expression is zero when $r=x$ or $y=h$. This follows by summing over the largest prime with the prime number theorem and integrating $db/(ab(1-a-b))$. The logarithm increases with $a$. Multiply (7) by $1/2000$ and sum over the cells. This loses less than $.114$ everywhere, with a cost depending on the height cell. The numerical comparison subtracts it on each height cell before taking a minimum.

## 4. Mass of the cancelled triples and checks

For (1) the cancelled triples have $z<a<b\le y$, $b<c$. Put $v(a)=\min(y,(1-a)/2)$. The normalized reciprocal-density mass of the overlap equals
$$
 \frac1{2000}\sum_{j=1001}^{2000}
   \int_z^{\min(y,1/3)}\log\frac{v(a)(1-2a)}{a(1-a-v(a))}
                      \frac{da}{a(1-a)} +o(1).                    \tag{8}
$$
This uses the same ordered prime integral as (7). The logarithm is nonnegative and decreases on both pieces, directly by differentiation since $y<1/2$. The checker encloses (8) between $.477$ and $.514$. The actual divisibility mass need not equal (8). It is nonnegative and at most
$$
 \frac1{2000}\sum_j C(D/z)/D - K+1/2+W+o(1)<2.231+W
$$
by retaining just primes and the overlap inside the rough upper sieve. Neither comparison needs a prediction for this actual mass.

The checker uses the lower endpoint $(k-1)/600$ for $K$ in the positive terms of (3) and (6). It takes the upper endpoint in (5). It bounds $G$ by the left rectangles of the Dickman integral identity, $R$ and $R_2+R_3$ by opposite bounds in the rough-count recurrence, and $C$ by upper rectangles, with mesh $1/6000$. Logarithms in (4), (7) and (8) are bounded on a grid of width $1/120000$ by integrating $1/t$. The decreasing integrand in (8) uses mesh $1/3000$ and the monotonicity of the domain in $z,y$.

| Quantity | Minimum lower enclosure over height cells, rounded down |
|---|---:|
| $W+X(B)$ | $.191832$ |
| $2W-X(F_z)+X(H_z)$ | $.220748$ |
| $2W-X(F_*)+X(H_*)$ | $.171557$ |

The weighted terms in (2) now concern distinct composite indices. A positive deficit on one set and a positive excess on the other are still compatible. The missing estimate remains pointwise in $N$.

# Simultaneous excess in the lower band using two kinds of cofactor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary condition. No pointwise exclusion.
- **Assumptions** The analytic inputs of the paired-row and cofactor notes.
- **Dependencies** [Paired rows](chatgpt-2026-12-19-paired-rows.md), [small parts](chatgpt-2026-12-19-cofactor-cdf.md) for (4), [joint excess](chatgpt-2026-12-19-joint-excess.md), [rational checks](../../scripts/mixed_excess_20261219.py).

## Statement

Assume the hypotheses of the paired-rows note and $5/3\le K\le1.812$. Write $M=P/L$, $L=\log P$, $t_y=\log_P y$, $s=.500001$, $b=.999998$, $\kappa=1.01$ and $\lambda=1.05$. Partition this interval at
$$
 5/3,\ 1.670,\ 1.675,\ 1.680,\ 1.690,\ 1.700,\ 1.710,\ 1.720,\ 1.740,\ 1.770,\ 1.812 .
$$
Take any cell $[A,B]$ containing $K$. Set
$$
 a=B-1+.0001,\qquad
 z=\begin{cases}.615,&B\le1.71,\\ .75,&B>1.71,\end{cases}
 \qquad c=\frac{a}{2(3z-B)},\qquad
 f(t)=t-a/2+c(z-t)_+ .
$$
In particular $3z>B$ and $0\le f(t)\le t$ on $[1/2,1]$, since $2z+1/2\ge B$.

For sufficiently large $P$ there is a family of records of the following two kinds, all with deficient indices $i$ and with the displayed primes in $(P^s,P^b]$.

- An unordered pair $q,r$ on a row of $C$ with $N-i=dqr$.
- A prime $r>P^a$ with $N-i=xr$. This record may also come from a row with a second large prime.

A record includes its index. The two cofactor ranges are disjoint, since $d\le P^{K-2s}$ whereas
$$
 (1-P/N)P^{K-b}\le x\le P^{K-a}\le P^{.9999}.
$$
No smoothness restriction on $x$ is used.

There is a set $F$ of marked primes. Every retained record contains a marked prime **among its displayed primes**. Let $k(r)$ be the number of distinct indices on records displaying $r$, counting an index once even when several records display $r$ on that row. Then
$$
 k(r)>\kappa M/r\quad(r\in F),\qquad
 \frac1M\sum_{r\in F} f(t_r)\left(k(r)-\frac{\kappa M}r\right)>.0025,
 \qquad \frac1L\sum_{r\in F}\frac{\log r}{r}>.00015. \tag{1}
$$

At each represented cofactor count only the retained records of its kind. **Every positive count** satisfies the corresponding inequality
$$
 \begin{aligned}
 A_d&>\lambda\,g(K-t_d)\frac{P\mathfrak S(Nd)}{dL^2},\\
 A_x&>\lambda\,\frac{1}{K-t_x}\frac{P\mathfrak S(Nx)}{xL^2}. \tag{2}
 \end{aligned}
$$
Here $\mathfrak S$ and the unordered-pair profile $g$ are as in the joint-excess note. The profile $1/(K-t_x)$ is the single-prime reference at the complementary exponent. These are comparisons with both full profiles. For a fixed cofactor the records counted always have distinct indices, by uniqueness of the quotient or its unordered prime factorization.

The result allows only one kind to survive. In particular (1) in the lower band need not be supported by pairs alone.

## 1. Weights with one count per index

Begin with all records on $C$, and include the records of the second kind from deficient rows with exactly one distinct large prime $r$ and $a<t_r\le b$. Remove indices dividing $N$, costing $O(L)$ rows. Both sorts of cofactors are now coprime to $N$.

Give the second kind the weight $t_r-a$ at its displayed prime. For the first kind, on rows with two distinct large primes give each endpoint $r$ the weight $\min(t_r,a)-a/2$. On rows with three, give $r$ the weight $f(t_r)/2$ on each of its two incident pairs. In a triple every $t_r<K-1<a$, so no record of the second kind occurs on such a row. At one index the sum of the weights at $r$ is always at most $f(t_r)$, including the case of both kinds at the same prime.

The initial total weight divided by $M$ is at least
$$
 K-1/2-a-.00016-o(1). \tag{3}
$$
Indeed the mass of large prime exponents over all deficient indices is at least $K-1/2-o(1)$ in these units, by section 2 of the paired-rows note. Before restricting to $C$ and the indicated singletons, charge the allowance $a$ once per index. On a row with at most one large prime the remaining requirement is covered by $(t_r-a)_+$ when a prime exists. On a double row the sum of both kinds of weights is exactly $t_q+t_r-a$. On a triple it is at least $\sum t_r-a$ since
$$
 \sum_{r}(z-t_r)_+\ge 3z-K\ge3z-B,\qquad c(3z-B)=a/2.
$$
The sum on any row is at most $2$ since $f(t)\le t$. Restricting the multiple-prime rows from $C_0$ to $C$ costs at most $(2/1.5)\cdot.000085+o(1)$ by the row counts in section 3 of the paired-rows note. Dropping singleton primes above $P^b$ costs at most $16(1-b)/b+o(1)$ by that same terminal estimate. The two charges sum to less than $.00016+o(1)$, proving (3).

## 2. Pruning at a fixed height

Start with all displayed primes marked and use the functional
$$
 \mathcal B=\frac{1}{M}\sum_{\text{current records}}\ 
       \sum_{\text{marked displayed primes }r} w(r)
       -\kappa\sum_{r\in F}\frac{f(t_r)}r ,
$$
where $w(r)$ is the fixed weight assigned at that prime on that record. Unmark a prime whenever $k(r)\le\kappa M/r$, and remove records without a displayed mark. These operations cannot decrease $\mathcal B$ because of the per-index bound. Whenever a positive cofactor count fails (2), remove all records at that cofactor. Repeat until no operation applies.

Mertens bounds the initial reference sum before multiplication by $\kappa$ by
$$
 I+o(1),\qquad I=\int_{1/2}^1 f(t)\frac{dt}{t}
 =\frac12-\frac a2\log 2+c\left(z\log(2z)-z+\frac12\right).
$$
Each cofactor can incur its removal charge only once. For $v=K-t_d$ the total weight of a pair on a double row is at most $\min(v-a,a)$. On a triple the cofactor contains the third prime, so $v<K-1/2\le B-1/2$. Convexity as in section 1 of the joint-excess note bounds the weight of a single such pair by
$$
 h(v)+O(P^{1-K}/L),\qquad
 h(v)=\frac{v-a+c(z-1/2+(z+1/2-v)_+)}{2}.
$$
Use
$$
 H(v)=\max\left(\min(v-a,a),\ \mathbf1_{v\le B-1/2}h(v)\right).
$$
For a record of the second kind, $v=K-t_x$ satisfies $a<v\le1$ for sufficiently large $P$, as $t_r\le b<1$ and $v-t_r=O(P^{1-K}/L)$. Its weight is at most $v-a$.

Consequently, by the uniform mean (4) of the small-parts note and partial summation, the total loss in cofactor removals is at most
$$
 \lambda(J+X)+o(1),\qquad
 J=\int_1^B g(v)H(v)\,dv,\qquad
 X=\int_a^1 \frac{v-a}{v}\,dv=1-a-a\log(1/a).
$$
The two sums use $\mathfrak S(Ny)/(yL)$ over cofactors $y$ coprime to $N$. The profiles have bounded variation, and extending the upper limit for the first kind from $K$ to $B$ only increases the bound.

For every cell the verifier proves
$$
 A-1/2-a-\kappa I-\lambda(J+X)-.0002>.0025. \tag{4}
$$
Thus $\mathcal B>.0025$ at termination. The left weighted sum in (1) is at least $\mathcal B$ by the per-index bound. Its upper bound by $16L^{-1}\sum_{r\in F}(\log r)/r+o(1)$ follows from the selected-prime estimate in section 3 of the collision note. This proves (1) since $.0025/16>.00015$.

## 3. Rational verification

The [checker](../../scripts/mixed_excess_20261219.py) imports the rational logarithm bounds and the rounded upper bound for $g$ from the [joint checker](../../scripts/joint_excess_20261219.py). For $J$ it uses cells of width $1/2000$. On each cell $\min(v-a,a)$ is increasing and $h$ is convex. Take the right endpoint for the former and the larger endpoint value for the latter whenever the triple range meets the cell interior. This suffices for integration. The maximum of $g$ is at an endpoint since $1.5$ is a grid point. Both factors are rounded upwards to multiples of $10^{-13}$. The smallest certified lower bound in (4) exceeds $.00296$.

The proof gives simultaneous excess under restricted support. Excluding these families at a prescribed height remains open.


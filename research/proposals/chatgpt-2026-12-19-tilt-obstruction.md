# A mixed small-prime constraint on joint extensions of the conditional model

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Proposed necessary inequality at one height. A specified class of extensions is excluded. The arithmetic case is open.
- **Inputs** [Conditional marginals](chatgpt-2026-12-19-conditional-marginals.md), [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2 and [Poisson calculation](chatgpt-2026-12-19-smooth-model.md).
- **Checks** [Integer enclosures](../../scripts/tilt_obstruction_20261219.py), using the arrays and checks in [conditional marginals](../../scripts/conditional_marginals_20261219.py).

## 1. What is tested

Fix $K=5/3$, $N=P^K$ even and $P$ tending to infinity. Use $t_p=\log_P p$. At first take the index class
$$
  \mathcal I=\{i=pr\le P:\ p<r\text{ primes},\quad 44/90<t_p<1/2\}.
$$
Write $\mathbb E$ for the uniform average on this class. On the complement $n=N-i$ use prime factors with multiplicity. Define
$$
 H=\sum_{p\mid n,\ t_p\le1/2}v_p(n)t_p,\qquad
 U_I=\frac1{|I|}\sum_{p\mid n,\ t_p\in I}v_p(n)t_p.
$$
Here $I$ is a size interval. Set $a=1/3$, $b=1/2$, $\delta=1/6000$,
$A=(a,a+\delta]$, $B=(b-\delta,b]$. With $\rho$ the Dickman function, put
$$
 R_z(h)=\mathbf1_{h\ge z}\frac{\rho(2(h-z))}{\rho(2h)},\qquad
 R_I(h)=\frac{1}{|I|}\int_I R_z(h)\,dz.
$$
Set $R_z(h)=0$ for $h<z$ without evaluating the numerator. The statistic is
$$
       \mathcal D=\mathbb E\left[2(U_A-R_A(H))-(U_B-R_B(H))\right].
$$
The reference is the conditional intensity of a Poisson process on $(0,1/2]$ with intensity $dz/z$ given its total $H$. Indeed its total has density $c_0\rho(2h)$, and deleting a marked point of size $z$ replaces the density at $h$ by that at $h-z$. The log weight cancels the reciprocal in the intensity. Hence any tilt depending only on $H$ keeps the conditional expectations $\mathbb E[U_I\mid H]=R_I(H)$. This includes using different tilts for different index labels and then mixing them. The usual conditional reference at a specified total is understood by the displayed density formula.

**Result.** If the single-factor intensities on $t>1/2$ at these semiprime indices agree to $o(1)$ with the [conditional marginal model](chatgpt-2026-12-19-conditional-marginals.md), then
$$
                          \boxed{\mathcal D>.034 .}                \tag{1}
$$
Agreement of the finitely many bounded integrals in (3) below suffices. In particular, the model cannot be completed by assigning each composite index a small-part process depending on its total only by such a tilt. Even allowing arbitrary dependence between all the large parts cannot fix that specific failure. At least one of $\mathbb E[U_A-R_A(H)]$ and $\mathbb E[R_B(H)-U_B]$ must exceed $.011$.

This is a stress test of the actual marginal construction. A hypothetical counterexample need not have those marginals. A different conditional law of the small factors can have nonzero $\mathcal D$. The common-modulus argument does not establish the vanishing of $\mathcal D$.

## 2. Arithmetic input and a general packing bound

Write $M=P/\log P$. The size of $\mathcal I$ is $(\log(46/44)+o(1))M$, and
$$
             \mathbb E U_A=1+o(1),\qquad \mathbb E U_B=1+o(1).
$$
For the size use the prime number theorem and integrate $du/(u(1-u))$ over $(44/90,1/2)$. For each interval truncated at $1/2-\eta$, the multiplicative large sieve argument of the semiprime note §2 applies with these restricted index sizes. To recall the details, split $p,r$ into small multiplicative rectangles of lengths on scales $Y,Z$ with $YZ\ll P$. For prime moduli $q\asymp Q$ in either truncated interval, the nonprincipal error on a rectangle costs
$$
       \ll Q^{-1}\sqrt{(Q^2+Y)(Q^2+Z)YZ}
$$
by Cauchy and the primitive character large sieve. This saves a fixed power since both lengths exceed fixed powers and $P^{1/3}\ll Q\le P^{1/2-\eta}$. Boundary rectangles cost arbitrarily little by first fixing the relative widths and then shrinking them, since each index has bounded total log mass. Omitting $q\mid N$ costs $o(M)$ since each such $q$ is large and the indices would be multiples of $q$. The principal terms give reciprocal density up to negligible error, so Mertens gives the lengths of the intervals. The omitted strip costs $O(\eta M)+o(M)$ before dividing by the fixed interval length, by the elementary upper sieve on indices with least factor above $P^{.1}$ in a class modulo $q\le\sqrt P$. The higher-power correction costs $o(M)$ by summing $P/q^2+1$ over $P^{1/3}<q\le\sqrt P$. Let $\eta\downarrow0$.

Consequently $\mathcal D=\mathbb E\Phi(H)+o(1)$, where $\Phi(h)=1-2R_A(h)+R_B(h)$. This step only requires the same two average small-prime estimates, so the subsequent inequality applies also to non-arithmetic partitions with those two averages exactly. It also applies to fixed three-prime index regions of positive limiting mass with factor sizes bounded away from zero, cut out by a finite union of exponent boxes. For those regions the same proof groups two factors into the second variable with bounded coefficients, in rectangles respecting the exponent box, and the prime number theorem handles product boundaries. One can first sort distinct prime factors by disjoint size bins. Bins of adjacent or equal sizes can be made negligible in total by the simplex formula on fixed rough regions.

Let $C_1,C_2,C_3$ count factors of $n$ in $(1/2,.7],(.7,1],(1,K]$ respectively. Put
$$
 f(t)=\begin{cases}
  1-1/\rho(2(K-t)),&1<t\le 7/6-\delta,\\
  -1,&7/6-\delta<t\le4/3,\\
  1,&4/3<t\le K .
 \end{cases}
$$
The pointwise inequality for every row of total log in $[K-\delta,K]$ is
$$
 \Phi(H)\ \ge\ \sum_{p\mid n,\ t_p>1} f(t_p)
   -.58 C_1-1.08 C_2+\tfrac14(1-C_1-C_2-C_3).                    \tag{2}
$$
Thus the following bound holds at a single height, without any marginal assumption:
$$
 \boxed{\mathcal D\ge \mathbb E\sum_{p\mid n,\ t_p>1} f(t_p)
      +\tfrac14-.83\mathbb E C_1-1.33\mathbb E C_2
                          -\tfrac14\mathbb E C_3-o(1).}           \tag{3}
$$

To prove (2), $\Phi(h)=1$ for $h<a$ and $\Phi(h)\ge-1$ for $h<b$. For $h\ge b$ use
$$
 \Phi(h)\ge J(h)=1+
 \frac{\rho(2(h-b+\delta))-2\rho(2(h-a-\delta))}{\rho(2h)} .
$$
The checker verifies $J>1/4$ on $[K-\delta,K]$, $J>-.58$ on $[K-.7-\delta,K-b]$ and $J>-1.08$ on $[K-1-\delta,K-b]$. These settle the cases with no factor above $1/2$ or just one in $(1/2,1]$. On $[b,2/3]$ one has $\Phi(h)=1-1/\rho(2h)\ge-1$. Two or more factors in $(1/2,1]$ with none above one therefore satisfy (2) since $H\le2/3$.

Finally a factor above one with another above $1/2$ gives $H<1/6$. A sole factor above $1/2$ of size $t>1$ gives $H\in[K-t-\delta,K-t]$. On the first interval of $f$ this lies in $[b,2/3]$ and $1-1/\rho(2H)$ is bounded below by $f(t)$. On the middle interval use $\Phi\ge-1$ and on the last use $H<a$. This proves (2).

## 3. Testing the conditional construction

Use the arrays in the conditional marginal note at $K=5/3$. For each balanced semiprime label $u\in(44/90,1/2)$ the model removes density $r_i(u)(m(t)-1)/C_i$ in the $i$-th size cell $((15+i)/30,(16+i)/30)$ for $i=0,\ldots,14$. Here $C_i$ is the transfer capacity and $r_i=1$ whenever $D\le44$. For $D=45$, the pointwise projection on bin $44$ gives
$$
 r_i(u)\ge\frac{44\cdot46}{90^2}
                   \min(\text{left density},\text{right density}).
$$
Indeed the density is affine there and the reference is $1/(u(1-u))$. Above one the intensity is constant in $t$, equal to one plus $1/20$ times the sum of the fifteen cell-average removals. Only the last semiprime bin is used, so all estimates hold also after averaging over that bin.

The rational enclosures give
$$
   \mathbb E C_1<.06736,\qquad \mathbb E C_2<.02592,\qquad
   1.66118<c\le7/4,\qquad
   \int_1^K f(t)\frac{dt}t>.05956 ,
$$
where $c$ is the average high intensity, so $\mathbb E C_3=c\log K$ and $\mathbb E\sum f(t_p)=c\int_1^K f(t)dt/t$ on factors above one. Inserting the bounds in (3) gives (1) with strict limiting margin.

For reproducibility the script imports the verified arrays of the earlier checker and refines the lower bound on $m$ by using its individual subintervals. It rounds transfer capacities up, lower bounds removals and uses the largest reciprocal $1/t$ on each cell for the remaining mass. Dickman values are enclosed by integrating $v\rho(v)=\int_{v-1}^v\rho(x)\,dx$ for $v>1$ on a mesh of width $1/60000$, with opposite endpoints for upper and lower sums. On a cell for $J$ the numerator is negative, so the lower estimate uses the smaller denominator. The price integral uses three separate endpoint comparisons. The total lower estimate before $o(1)$ exceeds $.03509$.

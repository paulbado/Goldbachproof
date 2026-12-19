# Collective deficits, factorial moments and collisions between heights

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytic proposal for independent review. No pointwise exclusion is asserted.
- **Assumptions** Montgomery and Vaughan, *The large sieve*, Mathematika 20 (1973), 119–134, additive large sieve and Brun–Titchmarsh. Also the prime number theorem, Mertens, Bombieri–Vinogradov and the derivative estimates specified in the linked notes.
- **Dependencies** [Many deficits](chatgpt-2026-12-19-many-deficits.md) for the log mass and Selberg square, [height](chatgpt-2026-12-19-height.md) §6 for terminal blocks. The sharper exponent in §4 also uses [signed dispersion](chatgpt-2026-12-19-dispersion.md) §4. [Rational checks](../../scripts/collective_20261219.py).

Under restricted support $N$ is even and all primes dividing $N-\ell$, $\ell\in I$, are at most $P$. The definitions of private and deficient are those in [WilliamsonMurII.lean](../../Goldbach/WilliamsonMurII.lean). A deficient row shares each prime power with another row.

All cutoffs tend to infinity. Write $L=\log P$, $I=\{\ell\le P:\ell\text{ odd prime}\}$, $m=|I|$, $n_r(q)=\#\{\ell\in I:\ell\equiv r\bmod q\}$ and $n_N(q)=n_{N\bmod q}(q)$. For a subset $D\subset I$ let $m_D(q)$ denote the corresponding count for the class of $N$. Sums in $q$ are over primes.

## 1. A bound uniform in the height range

Let $\mathcal A$ be any set of $M$ distinct integers in an interval of length $Y\ge2$. For $\sqrt P\le B\le P$ one has
$$
 \boxed{\quad
 \sum_{N\in\mathcal A}\frac1P\sum_{\sqrt P<q\le B}
 (\log q)\left|n_N(q)-\frac m q\right|
 \ll \frac{B\sqrt M}{\sqrt P}+ M\sqrt{\frac{B\log Y}{P}} .
 \quad} \tag{1}
$$
Thus if $Y\le P^A$ for fixed $A$ and $B\le P^b$ for fixed $1/2<b<1$, a fixed positive lower bound $c$ for the inner normalized discrepancy at every height implies
$$
                         M\ll_c B^2/P. \tag{2}
$$
The threshold in $P$ can depend on $A,b,c$. In particular the estimate contains no $Y/P$ term and no logarithmic loss. It remains valid when $Y$ is much larger than $B^2$.

To prove (1), take a block $Q<q\le 2Q$ truncated to $(\sqrt P,B]$, with $Q\ge\sqrt P/2$. Write $R_q(r)=n_r(q)-m/q$ and $T(\alpha)=\sum_{\ell\in I}e(\ell\alpha)$. Discrete Parseval and the additive large sieve of Montgomery and Vaughan give
$$
 \sum_q (\log q)\sum_{r\bmod q}|R_q(r)|^2
 =\sum_q \frac{\log q}{q}\sum_{h=1}^{q-1}|T(h/q)|^2
 \ll\frac{L}{Q}(P+4Q^2)m\ll PQ .
$$
Indeed the fractions are distinct and $1/(4Q^2)$-separated modulo one. Put $M_q(r)=\#\{N\in\mathcal A:N\equiv r\bmod q\}$. Then
$$
 \sum_q (\log q)\sum_{r\bmod q}M_q(r)^2
 = M\sum_q\log q+
  \sum_{N,N'\in\mathcal A,\ N\ne N'}\sum_{q\mid N-N'}\log q
 \ll MQ+M^2\log Y .
$$
In the inner sum the product of the distinct prime divisors divides $|N-N'|$. Cauchy–Schwarz with these two estimates bounds the block's contribution by
$O(Q\sqrt{M/P}+M\sqrt{Q\log Y/P})$. The dyadic sums of $Q$ and $\sqrt Q$ are geometric, proving (1).

## 2. Ordered collisions of prime indices

For fixed $1/2\le a<b<1$, set $\mathcal Q=(P^a,P^b]$, $w_q=(\log q)/(qL)$ and $X_q=qLn_N(q)/P$. Define
$$
 F_N(D)=\frac{L}{P^2}\sum_{q\in\mathcal Q}q(\log q)m_D(q)(m_D(q)-1).
$$
This counts ordered pairs of different indices in a single class. Equivalently its value is
$$
 \frac{2L}{P^2}\sum_{q\in\mathcal Q} q(\log q)
 \sum_{h\ge1}\#\{\ell\in D:\ell+2hq\in D,\ \ell\equiv N\bmod q\}.
$$
For $D=I$ and any fixed $\epsilon>0$, there are at most $O_{b,\epsilon}(P^{2b-1})$ heights in any interval of length $P^A$ at which
$$
               |F_N(I)-(b-a)|>\epsilon. \tag{3}
$$
This is independent of the dispersion estimates for prime moduli.

Indeed Brun–Titchmarsh bounds $X_q\ll_b1$, also for $q\mid N$ since the only possible index is $q$. As $mL/P=1+o(1)$ and $qL/P=o(1)$ uniformly here,
$$
 F_N(I)=\sum_{q\in\mathcal Q}w_q X_q^2+o(1),\qquad
 |F_N(I)-(b-a)|\ll_b\frac1P\sum_{q\in\mathcal Q}\log q\left|n_N(q)-\frac m q\right|+o(1)
$$
by Mertens' theorem. Apply (2). Similarly each fixed positive lower bound on $\sum w_q (X_q-mL/P)^2$ occurs at most $O(P^{2b-1})$ times.

Under restricted support take $D$ to be all deficient indices, $5/3\le K=\log N/L\le2$, $a=0.501$, $b=0.9999$. The mass calculation of the many-deficits note, independent of its factorable shift input, gives
$$
 \sum_{q\in\mathcal Q} w_q\frac{qL m_D(q)}P
 \ge c_0-o(1),\qquad
 c_0=\frac76-2\log(500/499)-0.002.
$$
Cauchy–Schwarz and Mertens now force
$$
       F_N(I)\ge F_N(D)\ge \frac{c_0^2}{0.4989}-o(1)>2.700 .
       \tag{4}
$$
In particular a **pointwise** upper bound of $2.700$ on these ordered collisions would exclude this band. The typical value in (3) is $0.4989$. The estimate (3) alone still allows individual exceptions. For the numerical comparison one can use $\log(500/499)\le1/499$.

A further simultaneous consequence concerns the graph of common divisors. Call a prime $q\in\mathcal Q$ popular if $m_D(q)\ge P/(4qL)$. The popular primes carry log mass at least $(c_0-0.4989/4-o(1))P>1.035P$. Rows containing at most one popular prime contribute at most $L$ per row, and every row contributes at most $2L$. As $mL=(1+o(1))P$, at least $0.035P/L$ deficient rows each contain **two distinct** popular primes for large $P$. Select one such pair from each of those rows. These are edges of a simple graph on at most $\pi(P^{0.9999})$ vertices, since $qr>P$ prevents two rows sharing the same pair. A nonempty subgraph has minimum degree at least $0.03P^{0.0001}$ by iteratively removing vertices of smaller degree. Each edge in this subgraph is still witnessed by a different deficient index.

## 3. Elementary upper sieve for the transition across $K=2$

For $5/3\le K\le 2.1001$ and $0.932\le t\le1-\tau$ with fixed $\tau>0$, put $Q=P^t$. We prove
$$
 \sum_{Q<q\le 2Q}\log q\, n_N(q)
 \le \left(\frac{16}{5-K-2t}+o(1)\right)\frac{P\log2}{L}. \tag{5}
$$
This includes $K=2$ directly. Use the Selberg square and the Cauchy–Schwarz calculation in the many-deficits note, changing the sieve divisors from $a<P^{0.05}$ to $a<P^{\lambda/2}$, where
$$
 \lambda=\frac{5-K-2t}{8}-\eta,\qquad d=\lambda+t-1>0
$$
for small fixed $0<\eta<0.001$. The sieve main term is at most $(2/\lambda+o(1))P\log2/L$ in the limit of zero smooth excess. For a local size $R\le P^\lambda$ of the expanded divisor, put $H=10 R QP^{-1+\xi}$ with $0<\xi<\tau$ sufficiently small after $\tau,\eta$. Omit blocks with $H<1$ by rapid decay. The zero determinant contributes $\ll P^{\xi/2+o(1)}\sqrt{PQ}$, saving a power.

The close-to-zero frequencies in the off-diagonal will be averaged using their spacing. For clarity, in the expanded Cauchy–Schwarz square let $d_1=gu$, $d_2=gv$, $(u,v)=1$, $d_i\asymp R$, $M_0=guv$, $k=h_1v-h_2u$, $0<|h_i|\le H$. For $k\ne0$ one has, with $n=N/2$,
$$
 Z=Q/M_0\gg Q/R^2,\qquad T=\frac{n|k|}{M_0Q}\ll P^{K-1+\xi}.
$$
Reciprocity and the second derivative estimate on each progression modulo $M_0$ give
$$
 \frac1Q\left|\sum_{Q<q\le2Q\atop(q,M_0)=1}
 e(nk\overline{M_0}/q)\right|
 \ll \frac{\sqrt T}{Z}+\frac1{\sqrt T}.
$$
Here the $q$ sum after Cauchy–Schwarz is over integers. In a class $q=M_0 x+\rho$ the nonconstant part of the phase is $nk/(M_0^2(x+\rho/M_0))$, whose second derivative has magnitude comparable to $T/Z^2$.

The first term is at most $O(P^{(K-1+\xi)/2+2\lambda-t})$. For the second, average over both frequencies and both divisors. For fixed $h_1$ the nonzero integers $k$ obtained as $h_2$ varies are distinct in a progression of step $u$. Except for the two closest to zero on the two sides, the $j$-th terms by increasing absolute value cost $O((ju)^{-1/2})$ in the following sum. Hence
$$
 \sum_{h_1,h_2\atop k\ne0}|k|^{-1/2}\ll H(1+\sqrt{H/u}).
$$
The average of $1+\sqrt{H/u}$ over the $O(R^2)$ divisor pairs, normalized by $R^2$, is $O(1)$. Indeed $u\asymp R/g$, $H\ll R$ and the number of pairs with a given $g$ is $O(R^2/g^2)$. Thus the average contribution of $T^{-1/2}$, with denominator $R^2H^2$, is $O(R\sqrt{Q/N}/H)$. In the squared normalized remainder, relative to $P^2$, the two estimates cost at most
$$
 P^{o(1)}\left(H^2 P^{(K-1+\xi)/2+2\lambda-t}
               +H R\sqrt{Q/N}\right).
$$
Since $H\ll P^{d+\xi}$, the two exponents before the $O(\xi)$ losses are
$$
 2d+(K-1)/2+2\lambda-t=-4\eta,\qquad
 d+\lambda+(t-K)/2=\frac{1+4t-3K}{4}-2\eta\le-2\eta .
$$
Taking $\xi$ small enough and then sending $\eta$ to zero proves (5). The identical proof works with an arbitrary subset of primes retained on the left and the corresponding partial harmonic sum in the sieve main term. The error here is additive $o(P/L)$ per block uniformly over the choice of subset, with the integral of the smooth majorant kept fixed and the sieve level fixed below the limiting one.

For the interval $1-\tau<t\le1$, the uniform block bound $O_A(P/L)$ of the height note §6 holds for all $P^{5/3}\le N\le P^A$ on $P^{0.995}\le Q\le P$. In its reciprocal-sum proof one has $Z\gg P^{0.49}$, $T\gg P^{5/3-1.5-0.001}$ and $T\ll P^{A}$ on these blocks. The ordinary second derivative test suffices for $T<Z$ and a fixed order of Heath-Brown’s Theorem 3 for $T\ge Z$. Thus this omitted part costs $O_A(\tau P)+o(P)$ for $0<\tau<0.005$. Summing (5) and letting $\tau$ decrease to zero gives
$$
 \frac1P\sum_{P^{0.932}<q\le P}(\log q)n_N(q)
 \le 8\log\left(1+\frac{0.136}{3-K}\right)+o(1). \tag{6}
$$

In particular the limiting upper bound for the log mass divided by $P$ against any fixed nonnegative piecewise continuous weight on $[0.932,1]$ is the integral of that weight against
$$
                 g_K(t)\,dt=\frac{16}{5-K-2t}\,dt. \tag{6a}
$$
Use (5) for intervals cut off at $1-\tau$, with Brun–Titchmarsh on boundary blocks, then upper step functions and the terminal estimate. The comparison holds with an $o(1)$ error when $K$ varies in the stated range, by the uniform margins at fixed $\eta,\tau$.

An additional pointwise estimate used below follows from the same calculation at $5/3\le K\le2$, $0.875\le t\le1-\tau$ for every fixed $0<\tau\le0.0001$, with $\lambda=1/8$ and $d=t-7/8$. Here $H\ll R$ again and the two exponents before the $O(\xi)$ losses are bounded above respectively by $t-1$ and $1/4+(1-5/3)/2=-1/12$. Thus $X_q\le16$ in this range up to an excess of total $w_q$-weighted size $o(1)$. Indeed retain exactly the primes with positive excess in each block before applying the sieve, whose main term is at most $(16+o(1))P\sum_{q\text{ retained}}(\log q)/(qL)$ after the smooth excess tends to zero. Below $t=0.875$ use Brun–Titchmarsh directly. Consequently for $E$ as in the many-deficits note,
$$
 \sum_{q\in E}w_q\ge\frac{c_0-2.32\cdot0.4989}{16-2.32}-o(1)>0.00023 .
$$

### The gap in the second moment

The pointwise upper bound improves to
$$
                     F_N(I)\le 16(K-1/2)+o(1)\le24+o(1).
$$
Indeed $\sum_{q\in\mathcal Q}w_q X_q^2\le16\sum_{q\in\mathcal Q}w_q X_q+o(1)$ by the integrated excess estimate and Brun–Titchmarsh on this compact band. The small primes already carry $(1/2+o(1))P$ log mass by Bombieri–Vinogradov up to $\sqrt P/L^C$ and Mertens. Removing $q\mid N$ costs $o(L)$ in $\sum (\log q)/(q-1)$, as is seen by splitting at $q=L$ and using $\sum_{q\mid N}\log q\le2L$ above that cutoff. The full mass of all rows is $(K+o(1))P$. The bounds still leave a quantitative gap. At $K=5/3$ the abstract profile $X_q=7/3$ has first moment $(7/3)0.4989$ between $c_0$ and $K-1/2$, second moment above $2.700$, and satisfies the pointwise upper envelopes. This only tests the inequalities.

## 4. A global exceptional bound for restricted support

For any fixed $A\ge 2.1$, the number of integer heights $N\in[X,2X]$ admitting at least one cutoff $P$ with $P^{5/3}\le N\le P^A$ and restricted support is
$$
                           O_A(X^{0.48072}). \tag{7}
$$
Here $N$ is even. The portion through $K=1.8$ uses the signed dispersion input of the dispersion note §4. The remaining portion uses (5), and the top bound from the height note. The assertion is independent of Theorem W for fixed $A$. If Theorem W is accepted, take $A=959$ for the bad families to which it applies.

Use a common dyadic grid $x=2^j\le P<2x$, retaining the rows $\ell\le x$. Put $K'=\log N/\log x$. Then $K\le K'\le K+O_A(1/\log x)$ uniformly. The retained rows may have extra prime factors in $(x,P]$, but by the uniform count of distinct bases in the height note §6 at the original $P$, only $o(P/\log P)=o(x/\log x)$ such primes occur. Each divides at most one retained row, contributing at most $\log N$ including all powers. Their total cost is $o_A(x)$. This argument also applies at $K=2$ and above, where the exponent of a prime greater than $x$ need not be one.

Write $m_x$ for the number of odd primes through $x$, and let $n_N(q;x)$ count those congruent to $N\bmod q$. The same estimates as in the height note §4 and the many-deficits note, with cutoff $x$, remove all powers beyond the first and bound the log mass below $\sqrt x$ by $(1/2+o(1))x$. The latter uses Bombieri–Vinogradov, then Brun–Titchmarsh on the short range of omitted moduli. Mertens' theorem and the product of the retained rows therefore give for each fixed $1/2<b<1$
$$
 K'\le b+\frac1x\sum_{\sqrt x<q\le x^b}\log q
 \left|n_N(q;x)-\frac{m_x}q\right|
 +\frac1x\sum_{x^b<q\le x}\log q\,n_N(q;x)+o_A(1). \tag{8}
$$

Use the following overlapping ranges. The small overlap accounts for moving to the common dyadic cutoff.

* If $5/3\le K\le1.8$, take $b=0.9006$. Then $K'\le1.8001$ for large $X$. The dispersion note §4 bounds the final prime sum after division by $x$ by $(36/7)\log((18-4K'-7b)/(11-4K'))+o(1)$. With $b$ added this is less than $K'-0.0002$ up to $o(1)$ throughout $[5/3,1.8001]$.
* If $1.8\le K\le2.1$, take $b=0.932$. Then $1.8\le K'\le2.1001$. By (6) the corresponding total including $b$ is at most $0.932+8\log(1+0.136/(3-K'))+o(1)$. Subtracting $K'$ gives a convex function whose values at both endpoints are less than $-0.009$ before the $o(1)$ error.
* If $2.1\le K\le A$, take $b=1-\delta_A$ with $0<\delta_A<0.005$ fixed sufficiently small. The top-block bound, used with upper exponent $A+1$, yields a cost $O_A(\delta_A)+o_A(1)<0.1$ for the final sum divided by $x$. Here $K'\in[2.1,A+1]$.

In every case the normalized discrepancy in (8) exceeds $0.0001$ for large $X$. Apply (2) with $P$ replaced by $x$ and $Y=X\le x^{A+1}$. For a given grid point and band the number of exceptional heights is $O_A(x^{2b-1})$. Sum geometrically up to $x\le(2X)^{1/K_{\min}}$, where $K_{\min}$ is the original lower endpoint in that band. The exponents are respectively
$$
 \frac{2\cdot0.9006-1}{5/3}=0.48072,\qquad
 \frac{2\cdot0.932-1}{1.8}=0.48,\qquad
 \frac{2b-1}{2.1}<\frac1{2.1}<0.477.
$$
This proves (7) with no grid loss. It is an exceptional-set result. It does not rule out a single prescribed bad height.

Without the signed dispersion input, use (6a) with $b=0.937$ for the whole interval $5/3\le K'\le2.1001$. The endpoint gaps exceed $0.007$ by the same convexity check, giving $O_A(X^{0.5244})$ in (7) instead. Both versions concern distinct heights, with no extra factor for the number of ranks at a height.

## Remaining gap

For a prescribed $N$, even a single height could exhaust the obstruction. The effect of requiring a second large prime on the **same** deficient row is addressed in [the graph estimate](chatgpt-2026-12-19-paired-rows.md). Independent review should check in particular the average over the two divisors in §3 and the passage between cutoffs in §4.



# Two simultaneous restrictions on the deficient rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Necessary pointwise conditions for review
- **Assumptions** Prime number theorem, Mertens, Bombieri–Vinogradov, Montgomery–Vaughan Brun–Titchmarsh, the ordinary second derivative test and Poisson summation. The first condition also uses the proposed [factorable shift bound](chatgpt-2026-12-19-factorable-shift.md) through exponent $3/4$. The second condition is independent of that proposal. Both use the high-order derivative input of the height note only to bound the last arbitrarily narrow range.
- **Dependencies** [Height note](chatgpt-2026-12-19-height.md), sections 1, 2 and 6.

## Statement

Let $P^{5/3}\le N\le P^2$, with $N$ even, and suppose every $N-\ell$ indexed by an odd prime $\ell\le P$ has all prime factors at most $P$. Write $D$ for the set of deficient indices in the sense of [the Lean definitions](../../Goldbach/WilliamsonMurII.lean), $L=\log P$ and
$$
 m(q)=\#\{\ell\in D:q\mid N-\ell\}
$$
for prime $q$. Then for sufficiently large $P$ both conclusions below are necessary at the **same** height.

1. At least $0.001 P^{3/4}$ distinct primes in $(P^{3/4},P^{0.999}]$ each divide the complements of at least $0.002 P^{0.001}$ distinct deficient indices.
2. Let $E$ consist of the primes $P^{0.501}<q\le P^{0.9999}$ with $m(q)\ge 2.32P/(qL)$. Then
$$
 \sum_{q\in E}\frac{\log q}q\ge 10^{-7}L .
$$

The two sets of primes are not asserted to intersect. The second bound rules out a bad family whenever the indicated excess is confined to a set of smaller harmonic mass. Neither conclusion uses the first-failure or previous-rank hypotheses.

## An elementary dispersion estimate at the top

Write $n(q)$ for the corresponding count on all prime indices. For each fixed $0<\tau<0.0001$ and $P^{0.999}\le Q\le P^{1-\tau}$,
$$
 \sum_{Q<q\le 2Q,\ q\ {\rm prime}}(\log q)n(q)
 \le (20+o(1))P\log(2)/L. \tag{1}
$$
We supply the argument to handle the endpoint $N=P^2$ directly.

Use a smooth nonnegative compactly supported majorant $W$ of the indicator of $[0,1]$ with integral arbitrarily close to one. Apply the Selberg square on odd divisors $a< P^{0.05}$ as in section 2 of the height note. Its expanded coefficients $\xi_d$ are supported on odd squarefree $d<P^{0.1}$, have size at most $\tau_3(d)=P^{o(1)}$ and are independent of $q$. The main term per prime $q$ is at most $20 P\int W/(qL)$, since the sifting sum is at least $\tfrac12\log(P^{0.05})$. Small prime indices cost $O(P^{0.05}\log N)$ in total, and moduli dividing $N$ may be discarded at cost $O(\log N)$.

Here are details of the remainder. Let $n=N/2$ and $e(y)=\exp(2\pi i y)$. For odd indices divisible by $d$ in the class $N\bmod q$, Poisson summation on the single class modulo $2dq$ gives the nonzero terms
$$
 \frac{P}{2dq}\sum_{h\ne0}(-1)^h\widehat W\left(\frac{hP}{2dq}\right)
 e(hn\bar d/q).
$$
On a dyadic block $d\asymp R\le P^{0.1}$ truncate at $H=10 R Q P^{-1+\xi}$ with $\xi=\tau/4$, omitting a block with $H<1$. Rapid decay gives an arbitrarily small power error. Separate the weights at cost $P^{o(1)}$ by Fourier inversion of $y\mapsto\widehat W(\pm e^y)$ cut off smoothly on the required interval of length $O(L)$, whose Fourier transform has $L^1$ norm $O(L)$ by two integrations by parts. Thus one estimates
$$
 \frac{P}{RQ}\sum_{q\sim Q}\beta_q
 \sum_{d\asymp R,(d,q)=1}\gamma_d
 \sum_{0<|h|\le H}\nu_h e(hn\bar d/q)
$$
with coefficients $P^{o(1)}$, initially supported on prime $q$. Use Cauchy–Schwarz in $q$, extending the square over all integers in the block. For $d_1=gu,d_2=gv$ with $(u,v)=1$, set $M=guv$, $k=h_1v-h_2u$. The inner sum after expansion is over $(q,M)=1$ with phase $nk\bar M/q$. On $k=0$ there are $O(RH\log(2R))$ tuples by summing $O(Hg/R)$ over $d_1,d_2$. Their total contribution to the original normalized block is
$$
 \ll P^{o(1)}P\sqrt{H/R}\ll P^{\xi/2+o(1)}\sqrt{PQ}.
$$
This saves a fixed power since $Q\le P^{1-\tau}$.

For $k\ne0$, use reciprocity and separate $q$ by classes $\rho\bmod M$. The periodic factor is constant. The smooth phase for $q=Mx+\rho$ is $nk/(M^2(x+\rho/M))$. With $Z=Q/M$, $T=n|k|/(MQ)$ one has
$$
 Z\gg P^{0.799},\qquad P^{7/15}\ll T\ll P^{1+\xi}.
$$
Indeed $M\ll R^2\le P^{0.2}$, $|k|\ll HR/g$ and $M\asymp R^2/g$. The second derivative has magnitude comparable to $T/Z^2$. The usual second derivative bound per class is
$$
 \ll \sqrt T+Z/\sqrt T\ll ZP^{-0.23}.
$$
The inner sum is therefore $O(QP^{-0.23})$. There are $O(R^2 H^2)$ tuples. Restoring the outer factor in Cauchy–Schwarz and the normalization gives
$$
 \ll P^{1+o(1)}H P^{-0.115}\ll P^{0.985+\xi+o(1)}.
$$
Summing the dyadic blocks and letting the majorant excess tend to zero proves (1).

For $P^{1-\tau}<q\le P$ a fixed larger block constant suffices. The first argument of section 6 of the height note applies on $P^{0.999}\le X\le P$ also for $K\in[5/3,2]$. In fact with $d,H\le P^{0.001}$ the lengths satisfy $Z\gg P^{0.49}$ and the phase heights are between $P^{0.16}$ and $P^2$ for large $P$, using $5/3-0.001-1.5>0.16$ in the off-diagonal. The second derivative test for $T<Z$ and Heath-Brown's Theorem 3 at fixed order 20 otherwise give a fixed power saving. One may use a sieve level $D^2=P^{\sigma/2}$ with $\sigma$ smaller than both that saving and $0.001$. Thus each top dyadic block costs $O(P/L)$ with absolute implied constant independent of $\tau$.

Summing (1), bounding the terminal part by $O(\tau P)+o(P)$, and letting $\tau\downarrow0$ gives, for each fixed $0<w\le0.001$,
$$
 \sum_{P^{1-w}<q\le P}(\log q)n(q)\le (20w+o(1))P . \tag{2}
$$
A single dyadic boundary at the lower endpoint can be covered by Brun–Titchmarsh. The same top-block argument over $P/L<q\le P$ shows only $O(P\log L/L^2)$ such prime bases occur. Adding the primes up to $P/L$ still gives $o(P/L)$ bases. Each nondeficient index must privately own a distinct base. Under the stated support hypothesis the nondeficient indices therefore account for $o(P)$ total log mass.

## Consequences for deficient indices

The total log mass is $(K+o(1))P$. Proper powers beyond the first exponent cost $o(P)$ uniformly. For powers up to $P$ use dominated convergence with bound $2\log q/q^j$ after division by $P$ and $j\ge2$. For powers above $P$, all such powers for a given base can concern just one row. Their log mass is bounded by the number of occurring bases times $\log N$. Thus we may count the base primes once each.

For the first conclusion the factorable shift proof through $t=3/4$ gives a log mass above $P^{3/4}$ of at least
$$
 \left(\frac76-\frac87\log\frac{25}{18}
  -\frac{14}{5}\log\frac{14-5/3-6}{14-5/3-7.5}-o(1)\right)P
 >0.0343P.
$$
The least margin is at $K=5/3$ by the derivative bound in that proof. After (2) with $w=0.001$ and removal of the nondeficient rows, more than $0.014P$ remains. Primes with $m(q)<0.002P^{0.001}$ in this range contribute at most $(0.002+o(1))P$ by the prime number theorem. Each remaining prime contributes at most $9P^{1/4}$ since Brun–Titchmarsh gives $n(q)\le 2P/((q-1)\log(P/q))$ for $q\nmid N$. The denominator is increasing for $q\le P^{0.999}$ once $P$ is sufficiently large. When $q\mid N$, at most one index is possible. Thus at least $0.001P^{3/4}$ primes remain.

For the second conclusion, the log mass at $q\le P^{0.501}$ is at most
$$
 \left(\frac12+2\log\frac{0.5}{0.499}+o(1)\right)P
$$
by Bombieri–Vinogradov up to $\sqrt P/L^B$ with sufficiently large $B$, then Brun–Titchmarsh and Mertens. Apply (2) with $w=0.0001$. Outside $E$ in the middle interval the contribution from deficient rows is at most $(2.32\cdot0.4989+o(1))P$ by Mertens. Since
$$
 \frac76-2\log(500/499)-0.002-2.32\cdot0.4989>0.003,
$$
the contribution from $E$ is at least $0.003P$ for large $P$. On $E$ the bound $m(q)\le 21000P/(qL)$ follows from Brun–Titchmarsh. This proves the second assertion.

The numerical inequalities follow from $\log x\le 2\sum_{j=0}^9 z^{2j+1}/(2j+1)+2z^{21}/(21(1-z^2))$, $z=(x-1)/(x+1)$, for each displayed ratio $1<x<2$.

## Remaining gap

This forces a large set of common prime divisors and a substantial excess of prime indices in the single residue $N$ on a second set. The argument does not show that these conditions are incompatible. In particular, upper bounds on ordinary prime residue classes alone at the stated levels do not give the required contradiction.

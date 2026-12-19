# Prime products with a large prime divisor of every complement

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Necessary condition for independent review. Exclusion at one height remains open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md), the prime number theorem, the divisor bound and the elementary upper sieve recalled below.
- **Checks** [Constants and finite counting identities](../../scripts/semiprime_rectangles_20261219.py)

## Statement

Let $L=\log P$, $M=P/L$, $N$ even and $5/3\le\log_P N\le2$. Assume the estimate of at least $.30M$ coprime-to-$N$ squarefree indices $1<i\le P$ with $P^-(i)>P^{.1}$, $\Omega(i)\le2$ and $P^+(N-i)>P$. Suppose also that $N-j$ is $P$-smooth for every odd prime $j\le P$. Then all the indicated indices are products $pr$ of two distinct primes.

For sufficiently large $P$ there are more than $.006L$ rectangles of primes, each with
$$
       k=\lfloor L/40000\rfloor\quad\text{rows and}\quad
       m=\lceil P^{.00017}\rceil\quad\text{columns}.
$$
The row primes $p$ in one rectangle lie in $(Y,2Y]$ with $P^{.1}\le Y<\sqrt P$, and the scales $Y$ are distinct members of $P^{.1}2^{\mathbb Z_{\ge0}}$. The column primes $r$ exceed $\sqrt P$. For every cell
$$
     pr\le P,\qquad N-pr=b_{p,r}q_{p,r},\qquad
     P^{.0003}< b_{p,r}<P,\qquad q_{p,r}>P\text{ prime}.
$$
All row and column labels are distinct throughout the collection, as are all the $q_{p,r}$ and all the $b_{p,r}$. In fact every pair of different indices $x,y$ among the labels $p,r$ and cells $pr$ has
$$
                    \gcd(N-x,N-y)\le P^{.0003}.                       \tag{1}
$$
Thus all the single prime indices have smooth complements, while none of the product indices do. The argument below only uses the smoothness assumption to discard prime witnesses.

## 1. Small cofactors

Write $c=.0003$, $Z=P^{.1}$. A witness with $b\le P^c$ has $(b,N)=1$. For each such $b$ sieve the integer variable $q$ in $[(N-P)/b,N/b)$, omitting the roots of $q(N-bq)$ modulo the primes below $Z$. There are $\nu(p)=1$ roots for $p\mid bN$ and two otherwise. In particular $\nu(2)=1$. The count is at most
$$
 \frac{P}{bG_b}+O(Z^2(1+L)^5),\qquad
 G_b=\sum_{d<Z}\mu^2(d)\prod_{p\mid d}\frac{\nu(p)}{p-\nu(p)} .
$$
Indeed this is the Selberg square of [height §6](chatgpt-2026-12-19-height.md) with $g(p)=\nu(p)/p$ and $h(p)=g(p)/(1-g(p))$. The minimizing coefficients have modulus at most one. The interval error on expanding the square is bounded by $\sum_{d<Z^2}6^{\omega(d)}\ll Z^2(1+L)^5$.

Grouping $uv$ by its radical gives
$$
 G_b\ge\sum_{uv<Z,\ (v,bN)=1}\frac1{uv}
 \ge \frac{\varphi(bN)}{bN}\sum_{uv<Z}\frac1{uv}
 =\frac{\varphi(bN)}{bN}(.005+o(1))L^2.
$$
For $p\mid bN$ the unrestricted local sum over positive exponents is $1/(p-1)$, and for the other primes it is $(2p-1)/(p-1)^2\le2/(p-2)$. The second inequality extracts the part of $v$ supported on primes dividing $bN$.

For $B=P^c$, inclusion-exclusion gives
$$
 \sum_{u\le B,\ (u,N)=1}\frac1u
  =\frac{\varphi(N)}N\left(\log B+\gamma+
   \sum_{p\mid N}\frac{\log p}{p-1}\right)+O(\tau(N)(1+L)/B).
$$
This follows by extending the divisor sum to all $d\mid N$ after replacing harmonic sums by $\log(B/d)+\gamma$. The prime sum is $o(L)$ by splitting at $\sqrt L$. Expanding $b/\varphi(b)$ over squarefree divisors and using $2\mid N$ now gives
$$
 \sum_{b\le B,\ (b,N)=1}\frac1{\varphi(b)}
 \le \prod_{p>2}\left(1+\frac1{p(p-1)}\right)
          \sum_{u\le B,\ (u,N)=1}\frac1u
 \le e^{1/2}\frac{\varphi(N)}N(c+o(1))L .
$$
The remainders cost $o(M)$, so fewer than $.1M$ witnesses have $b\le B$ since $200ce^{1/2}<.1$.

## 2. Dense bipartite graphs

Write $p<r$. Pairs with $r\le\sqrt P$ cost $O(P/L^2)$. Thus more than $.20M$ edges remain for large $P$, with a strict margin from §1. Group by the scales $Y$ above. For each group use all primes coprime to $N$ in
$$
 (Y,\min(2Y,\sqrt P)]\quad\text{and}\quad (\sqrt P,P/Y]
$$
as vertex sets. Their product of sizes is at most $12P/L^2$ by the prime number theorem since $1/(t(1-t))\le100/9$ for $.1\le t=\log_P Y\le.5$. There are fewer than $.58L$ groups. Hence more than $.006L$ groups each carry at least $.2P/L^2$ edges. Otherwise the total would be at most $(.58\cdot .2+.006\cdot12)M<.20M$.

In any such group the density is at least $1/60$, and the two sizes $U,V$ satisfy $U\gg Y/L$, $V\gg (P/Y)/L$ by the separate prime number upper bounds.

## 3. Selecting globally compatible rectangles

Set $a=.00017$. At any stage there are at most $P^{a+o(1)}$ previously recorded complements. For any fixed positive integer $A\le P^2$ and multiplier $h$ coprime to $N$, the number of $x\le 2X$ satisfying
$$
                        (A,N-hx)>P^c
$$
is $\ll X P^{-c+o(1)}$ for $X\ge P^{.1}$. Indeed any divisor $d\mid A$ giving this inequality must be coprime to $h$ if $d\mid N-hx$, and imposes one residue class. Use $\tau(A)=P^{o(1)}$.

Process the dense groups successively. In each choose $k$ independent uniform row vertices with replacement. The expected number of common neighbors is at least $V(1/60)^k$ by convexity. For a fixed candidate column $r$, reject it if $N-r$ conflicts with a previous complement in (1). This costs at most $V P^{a-c+o(1)}$ columns by the preceding bound with $X=P/Y$. Next expose the rows one by one. Each fresh $p$ gives $N-p,N-pr$. Conflicts with previous rectangles, $N-r$, or already exposed entries in this column have probability at most $P^{a-c+o(1)}$ using $X=Y$ and $h=1,r$. A conflict between $N-p$ and $N-pr$ itself forces a common divisor of $N-p$ and $r-1$ above $P^c$, since $(N,p)=1$. The same bound applies. Repeated labels automatically fail the gcd test. The probability estimate includes all $k$ steps by absorbing logarithmic factors.

Since $\log(60)/40000<.000104<c-a$, there is a tuple of rows giving at least $V P^{-.000104}/2$ common neighbors passing all tests. Keep these rows. On choosing a column, remove any remaining column whose $N-r$ or $N-pr$ conflicts with one of the $k+1$ complements just chosen. The divisor estimate with $X=P/Y$ and multipliers $1,p$ removes at most $V P^{-c+o(1)}$ candidates per step, including the chosen column. Since $a+.000104<c$, one can select $m$ columns. This proves (1) throughout the collection.

Different cells have distinct products by unique factorization. A common $q>P$ cannot divide their nonzero difference, and equality of their cofactors would violate (1). The lower bound on the cofactors comes from §1 and the upper bound follows from $N\le P^2$ and $q>P$.

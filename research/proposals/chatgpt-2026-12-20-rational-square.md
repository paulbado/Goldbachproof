# Pointwise exclusions near a square and two rational multiples of it

**Wall II · 20 December 2026 · proposed proof for independent review**

The families below have $N$ of order $P^2$. For a result at the lower endpoint and throughout the fixed residual band see [intervals at every rank](chatgpt-2026-12-20-first-rank-intervals.md).

[Earlier-rank implication](../../Goldbach/WilliamsonMurIIBridge.lean) · [One cofactor jump](chatgpt-2026-12-19-rank-jump.md) · [Successive cofactor exclusions](chatgpt-2026-12-20-cofactor-exclusion.md)

Let $P$ be a sufficiently large prime and $p$ its immediate predecessor. At a first failure at $P$, every smaller odd prime rank $s$ succeeds at this same even height $N>2P$. Thus
$$
  N=i+mr,\qquad 3\le i\le s\le r,\qquad i,r\text{ prime},\quad m>0\text{ odd}.
$$
This also covers a prime complement, taking $m=1$. Failure would require $r<P$. All exclusions below are deterministic. They require neither a discrepancy estimate nor an exceptional-set hypothesis.

## 1. A bound on entire intervals of heights

Suppose an odd prime $s$ belongs to
$$
             [p-\sqrt p/2,\ p-3\sqrt p/8].
$$
Take either $(d,u)=(1,1)$ or $d=3$ with the unique $u\in\{1,2\}$ satisfying $up\equiv1\pmod 3$. Let $b$ be any positive odd integer satisfying
$$
              -p^{1/4}\le c:=db-up\le\sqrt p/2 .
$$
Then no even integer in the entire interval
$$
             bp+p-\sqrt p/16\le N\le bp+p                                      \tag{1}
$$
can be a first failure at $P$. As usual intersect with the desired height band. Write $j=N-bp$. The argument includes prime $j$, which is required by the preceding-rank condition. It does not need primality of $j$.

Indeed take a prime $s\le r\le p$ and write $\delta=p-r$. Put $e$ equal to the residue of $u\delta/2$ in $[0,d-1]$. For $d=3$ the value 2 is impossible since it would give $u(p-r)\equiv1\equiv up\pmod 3$ and then $3\mid r$. Consequently
$$
 N=\left(b+2\left\lfloor\frac{u\delta}{2d}\right\rfloor\right)r + J_r,
 \qquad J_r=j+\frac{u\delta^2+c\delta}{d}+\frac{2e}d r.                        \tag{2}
$$
This is an integer identity, and the coefficient of $r$ is odd. If $c\ge0$ then $J_r\ge j>s$. For $c<0$, completing the square gives
$$
              J_r\ge j-\frac{c^2}{4ud}\ge p-5\sqrt p/16>s.
$$
On the other hand $u\delta^2+c\delta\le (u+1)p/4$. When $d=1$ this gives $J_r\le3p/2<2s$. When $d=3$ it gives $J_r\le p+p/4+2p/3=23p/12<2s$. Hence $0<J_r-i<2r$, contradicting $2r\mid J_r-i$. The rank-$s$ witness must therefore have $r\ge P$, as claimed.

Two quantitative versions use the same calculation.

* If $|c|\le p^{1/4}$, the argument extends to **all primes** $s\le r\le p+\sqrt p/2$, since the lower estimate by completing the square holds for either sign of $\delta$, and the upper bound for $d=3$ gains at most $\sqrt p/3$. Thus if $P-p\le\sqrt p/4$, success at rank $s$ implies a prime factor $r>P+\sqrt p/4$ of $N-i$ for some odd prime $i\le s$.
* If $g=P-p\le\sqrt p/4$, $0\le c\le\sqrt p/(8g)$, the argument extends to $r=P$. For this added prime the lower bound is $J_P\ge j-cg/d\ge p-3\sqrt p/16>s$ and the upper estimate is unchanged up to $O(\sqrt p)$. The witness then has $r>P$.

These strict witnesses imply $W_1(N,P)>\log P/P$ under success at rank $s$. This is a positive witness for the indicated heights only. No fixed lower bound for the mass is asserted.

## 2. A family near half of a square

With the same $s$, suppose $2N=AC$ with $A$ odd and $C$ divisible by 4, where
$$
 p-p^{1/4}/4\le A\le p,\qquad p+3\le C\le p+\sqrt p/8,
 \qquad (p-A)(C-A)\le\sqrt p/4 .
$$
If either $A-2$ or $C-A+2$ is composite, there can be no first failure at $P$. Indeed for any rank-$s$ witness with $r\le p$,
$$
                i\equiv\frac{A-r}{2}(C-r)\pmod r .
$$
If $r\ge A$, the right side lies in $[-\sqrt p/8,0]$. Since $i>0$ this gives $i\ge r-\sqrt p/8\ge A-\sqrt p/8>s$. If $r<A$, the product is positive and at most $(\sqrt p/2)(5\sqrt p/8)/2=5p/32<r$, so $i$ equals it. As $C-r\ge3$, primality forces $r=A-2$ and $i=C-A+2$, a contradiction.

For instance take $A=p$ and any multiple of four $C\in[p+3,p+\sqrt p/8]$ with $3\mid C-p+2$. There are $\gg\sqrt p$ choices, each with $j=p$ and $b=C/2-1$ in $N=bp+j$. The earlier single jump inequality $(b+2)(p-s')\ge p+3$ at $s'=\operatorname{prev}(p)$ permits every such choice since $p-s'\ge2$.

## 3. Frequency of the hypotheses

For all but $o(X/\log X)$ primes $p\in[X,2X]$ there is a prime $s$ as above and $P-p\le\sqrt p/4$. In fact there are also $\gg \sqrt X/\log X$ primes $j$ in $(p-\sqrt p/16,p]$. One proof uses [Koukoulopoulos, *Primes in short arithmetic progressions*, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3) at $x=2X$, $Q=1$, $h=\lfloor\sqrt X/64\rfloor$, logarithmic saving 4 and fixed $\epsilon=1/10$. Use the two starting points $\lfloor p-\sqrt p/2\rfloor$ and $\lfloor p-\sqrt p/16\rfloor$. Each starting point is attained at most twice since the respective derivatives before rounding exceed $1/2$. Both intervals of length $h$ are contained in the required windows. Sum consecutive gaps to discard $O(\sqrt X)$ more primes.

In particular for each such $p$, the $d=3$ part of (1) excludes $\gg X/\log X$ distinct heights satisfying the preceding-rank condition, since $0\le 3b-up\le\sqrt p/2$ permits $\gg\sqrt X$ odd $b$. All have $N=(u/3)p^2+O(p^{3/2})$. Their exponents tend to 2, so this subfamily concerns the **upper edge**, outside a fixed upper cutoff $P^{2-\epsilon}$ as $P$ tends to infinity. The deterministic exclusion of §1 itself holds without invoking the theorem on short intervals.

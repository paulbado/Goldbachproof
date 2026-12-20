# Excluding several successive odd cofactors at a first failing rank

**Wall II · 20 December 2026 · argument for review**

[Earlier jump bound](chatgpt-2026-12-19-rank-jump.md) · [Earlier-rank success](../../Goldbach/WilliamsonMurIIBridge.lean)

## 1. A pointwise exclusion

Let $P$ be an odd prime with preceding odd prime $p$, and let $N=bp+j>2P$ be even, where $j\le p$ is an odd prime and $b$ is positive and odd. In the asymptotic band the size condition is automatic. The representation follows from success at the preceding rank and failure at $P$. Indeed an earlier prime complement already contradicts failure at $P$, and any factor in $[p,P)$ must equal $p$. Choose an odd prime $s<j$. Assume success at rank $s$ at this same height. This assumption is automatic under the proposed first failure. In the notation of the project, it gives
$$
 N=i+mr,\qquad 3\le i\le s\le r,\quad i,r\text{ prime},\quad m\text{ positive and odd}.
$$
Indeed $N-i>P$ so even when the complement itself is prime the conclusion holds.

Suppose an integer $H\ge1$ satisfies
$$
 (b+2H+2)s>N-3.
$$
For every $1\le h\le H$ put $m_h=b+2h$ and $g_h=\gcd(N,m_h)$. Require that each $g_h$ be composite, or that it be prime with $m_h\nmid N-g_h$.

Then $r\ge P$, so such a first failure is impossible. In fact if $r<P$ then $r\le p$ and $mr=N-i>bp$. Hence $m>b$ and $m=m_h$ for some $1\le h\le H$ by the upper cutoff. But $g_h\mid i$, impossible when $g_h$ is composite. If $g_h$ is prime, $i=g_h$ requires precisely the divisibility excluded in the hypothesis.

If $0<j-b(P-p)<P$ is composite, $r=P$ is also impossible since $i$ must then be this residue. Consequently under earlier-rank success the positive mass satisfies
$$
                 W_1(N,P)\ge \log r/P>\log P/P .
$$
This is a strict positive witness for these heights. It gives no fixed positive lower bound as $P$ grows.

For example take
$$
 P=1000037,\quad p=1000033,\quad j=999233,\quad s=999221,\quad
 b=10039,\quad N=10040330520,\quad H=4.
$$
Here $P^{5/3}\le N\le P^{1.667}$, $(b+2)j\le N-3$ and $(b+8)s\le N-3<(b+10)s$. The four gcds are $3,11,5,3$, and the four remainders of $N-g_h$ modulo $m_h$ are $3264,1947,1440,1725$. Also $N-bP=959077=7^2\cdot23^2\cdot37$. Two explicit witnesses are $N-3=21\cdot478110977$ and $N-13=23\cdot436536109$. Both large factors are prime. The [integer checks](../../scripts/check_direct_dilation.py) verify these assertions by trial division and exact powers.

## 2. A family within $3P$ of the lower boundary

Fix $1/15<\beta\le1/3$. With $X$ tending to infinity write
$$
 L=\log X,\quad T=\log\log\log X,\quad H=\lfloor T^{2/5}\rfloor,
 \qquad Z=L^{1/(5H)},\qquad \Delta=\lfloor X^\beta/10\rfloor .
$$
For all but $o(X/\log X)$ primes $p\in[X,2X]$, at the next prime $P$ there are
$$
              \gg_\beta X^\beta/(\log X)^2
$$
distinct even heights $P^{2-\beta}<N<P^{2-\beta}+3P$ satisfying the pointwise exclusion of §1, including the composite residue modulo $P$. They have $(b+2)j\le N-3$ and $(b+2H)s\le N-3$. Thus the one-jump test at the prime immediately before $j$ permits them and the argument above excludes them from a first failure. Taking $\beta=1/3$ gives the claimed lower boundary. The unconditional assertion here concerns the construction of heights and their exclusion as first failures. Success at the smaller rank is still required for the statement about $W_1$ at an individual height.

### Choice of the cofactor

Set $b$ equal to the least odd integer at least $p^{1-\beta}$. For all but $o(X/\log X)$ such primes $p$, each $b+2h$, $1\le h\le H$, has two distinct prime divisors in $(2H,Z]$. Indeed take the uniform distribution on odd integers $b$ up to $B=\lceil3 X^{1-\beta}\rceil$. For fixed $h$ the number of primes in this interval dividing $b+2h$ has mean
$$
       \sum_{2H<d\le Z,\ d\text{ prime}}1/d+O(Z/B)\sim T
$$
by Mertens, and variance $O(T+Z^2/B)$. In detail, $\log\log Z=T-\log(5H)$ and $\log\log(2H)=o(T)$. To see the variance bound, each single divisibility has probability $1/d+O(1/B)$ and each joint divisibility for distinct primes has probability $1/(dd')+O(1/B)$. Chebyshev's inequality and a union over $H$ values of $h$ lose only $O(H/T)=o(1)$ of these odd integers. Also almost all $b$ have at least 16 primes $a\in(L^{1/5},2L^{1/5}]$ not dividing $b$. The expected number dividing $b$ is bounded, whereas the number available tends to infinity. Each exceptional $b$ corresponds to an interval of $p$ of length $O_\beta(X^\beta)$ by differentiation. The Brun–Titchmarsh inequality therefore bounds its prime count by $O_\beta(X^\beta/L)$. Summing the losses gives $o(X/L)$ exceptional primes.

One can further require $P-p\le L^3$ by summing the consecutive gaps. At most 15 primes above $L^{1/5}$ divide this gap. Fix an available $a$ dividing neither $b$ nor $P-p$. Choose a product $d_h$ of two of the indicated prime divisors of $b+2h$ for each $h$. These products are pairwise coprime since any common prime would divide $2(h-h')$ while exceeding $2H$. Put $W=\prod_{h=1}^H d_h\le Z^{2H}=L^{2/5}$. In particular $a$ is coprime to $W$ for large $X$.

### Choice of the two prime indices

Use [Koukoulopoulos, *Primes in short arithmetic progressions*, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3) at $x=2X$, length $\Delta$, modulus limit $Q=\lfloor L\rfloor$, and logarithmic saving exponent $5$. Its size condition holds with any fixed $0<\epsilon<\beta-1/15$. Apart from $O(X/L^4)$ integer starting points up to $2X$, every reduced residue class for every modulus up to $Q$ contains $\gg_\beta\Delta/(\varphi(q)L)$ primes in the following interval of length $\Delta$. This follows by discarding each starting point occurring in even one exceptional pair, then dividing the theorem's logarithmic lower bound by $\log(3X)$.

Take $y=\lfloor p-2Hp^\beta\rfloor$. Both $y$ and $y+\Delta$ can be used for all but $O(X/L^4)$ further primes $p$, since the function before taking the floor has derivative greater than $1/2$ and at most two integer arguments give each floor value. Choose $s$ prime in $(y,y+\Delta]$. Choose $j$ prime in $(y+\Delta,y+2\Delta]$ with
$$
   j\equiv 2hp\pmod{d_h}\quad(1\le h\le H),\qquad
   j\equiv b(P-p)\pmod a .
$$
These give one reduced class modulo $aW\le 2L^{3/5}\le Q$. Thus there are $\gg_\beta\Delta/L^2$ choices for $j$ and hence distinct heights $N=bp+j$. The first congruences imply $d_h\mid\gcd(N,b+2h)$, while $N-bP=j-b(P-p)\sim p$ lies in $(0,P)$ and is divisible by $a$, so is composite.

Finally $b(p-s)=2Hp+O(.1p)+o(p)$, more precisely it lies between $(2H-.1)p-o(p)$ and $2Hp+o(p)$, using $b=p^{1-\beta}+O(1)$ and $\Delta\le p^\beta/10$. Also $2Hs-j=(2H-1)p+o(p)$ and $(2H+2)s-j=(2H+1)p+o(p)$. These prove $(b+2H)s\le N-3<(b+2H+2)s$. Likewise $b(p-j)\ge(2H-.2)p-o(p)$ implies $(b+2)j\le N-3$. Since $P^{2-\beta}-p^{2-\beta}=O_\beta(X^{1-\beta}L^3)=o(p)$, $j\sim p$ and $0\le b-p^{1-\beta}<2$, the stated height bounds follow.

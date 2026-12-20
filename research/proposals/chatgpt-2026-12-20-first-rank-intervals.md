# Intervals excluded at every sufficiently large prime rank

**Wall II · 20 December 2026 · proposed proof for independent review**

[Rank chain](../../Goldbach/WilliamsonMurIIBridge.lean) · [Single jump](chatgpt-2026-12-19-rank-jump.md) · [Cofactor gcd exclusions](chatgpt-2026-12-20-cofactor-exclusion.md) · [Integer tests](../../scripts/check_first_rank_intervals.py)

## 1. Scope

Write $P$ for the rank, $p$ for the prime immediately before it, and $P_0=P,P_1,P_2,\ldots$ for the consecutive primes starting at $P$. At a fixed even height $N>2P$, success at an odd prime rank $a\le P$ means there are odd primes $i\le a\le r$ with $r\mid N-i$. This agrees with the repository definition because if $N-i$ itself is prime, it exceeds $P$. A **first failure** at $P$ requires success at every smaller rank at this same height. This necessary condition also follows from the stronger global minimality used in Lean.

Here is an unconditional exclusion of first failures, in the sense just defined. It is uniform in the prime rank. For every sufficiently large prime $P$ and every real
$$
               P^{5/3}\le X\le P^2-4P^{5/4}
$$
there is an interval inside $[X,X+4P^{5/4}]$ containing at least
$$
          \frac{P^2}{4X}+k
          \quad\text{consecutive even heights},\qquad
 k=\left\lfloor\frac16\sqrt{\frac{\log P}{\log\log P}}\right\rfloor ,
$$
none of which can be a first failure at $P$. In particular this works at $X=P^{5/3}$. The interval includes at least $k$ consecutive **prime** choices of the preceding-rank index that pass the earlier single-jump requirement. At each of these choices, and on a block of $k$ consecutive even heights in the interval, success at one specified smaller rank forces $r\ge P_k\ge P+2k$.

The construction uses no mean over even heights, no assumption about the actual gaps preceding a chosen rank and no numerical cutoff for $P$. Section 4 gives a version in shorter windows, §5 gives the frequency of the exclusions, and §6 handles a wider strip with a remainder. It excludes some intervals in each window, leaving other heights untreated. In particular it does not imply success for all $N$ or the uniform lower bound $W_1>.00023$.

## 2. The arithmetic argument

Take an odd integer $b\ge3$ and put
$$
 C_b=\frac{bp+p-3}{b+2}=p-\frac{p+3}{b+2}.
$$
Let $s_0$ be the largest prime at most $C_b$, $s_{-1}$ its successor (possibly $p$), and $s_h$ the $h$-th prime before $s_0$, up to $s_k\ge3$. We work at even heights
$$
                 bp+s_k<N\le bp+p,\qquad j=N-bp.                 \tag{1}
$$
For fixed $b$ use two finite lists
$$
 \begin{aligned}
 \mathcal J &= \{s_{-1},s_0,\ldots,s_{k-1}\}
        \ \cup\ \{s_0+2h: |h|<k,\ s_k<s_0+2h\le p\},\\
 \mathcal R &=\{s_0,\ldots,s_k\}\ \cup\ \{P_0,\ldots,P_{k-1}\}.
 \end{aligned}
$$
For each $j\in\mathcal J$ and $r\in\mathcal R$ take the positive residue
$$
        R_{j,r}(b)=1+\big((b(p-r)+j-1)\bmod r\big).              \tag{2}
$$
The convention gives $r$ itself when the ordinary remainder vanishes.

Suppose all these residues are nonprime. Then the following conclusions hold.

* For $j\in\mathcal J$, success at $s_k$ forces a prime $r\ge P_k$ dividing $N-i$ for some odd prime $i\le s_k$. Indeed write $N=i+mr$ for a witness at that rank. If $r<P$, then $r\le p$. From $i\le s_k<j$ we get $mr>bp$, so $m>b$. As $m$ is odd, $m\ge b+2$, whence $r\le (bp+p-3)/(b+2)=C_b$. Thus any possible $r<P_k$ lies in $\mathcal R$. But $1\le i\le s_k\le r$ forces $i=R_{j,r}(b)$, contradicting primality.
* For $j>s_{-1}$, success at $s_{-1}$ forces $r\ge P$. The same argument for $r<P$ would give $s_{-1}\le r\le C_b<s_{-1}$.
* Every remaining $j$ is composite. Success at $p$ gives $r\ge P$, because the only smaller possibility is $r=p$, which would require the prime $i=j$.

These assertions exclude every first failure in (1). Only the first bullet gives the strict conclusion $r>P$ in general. The block $j=s_0-2h$ for $0\le h<k$ lies in $\mathcal J$ by the spacing of odd primes. With $W_1=P^{-1}\sum_{i\le P}\sum_{q>P,\ q\mid N-i}\log q$ over odd primes $i,q$, the bound for that block gives $W_1(N,P)\ge \log(P_k)/P$ under the stated success hypothesis. It need not give a fixed positive constant as $P$ tends to infinity.

## 3. Forcing the nonprime residues at every rank

Let $L=\log P$. Start with the least odd $b_0\ge X/p$ and use $M=\lfloor P^{1/4}\rfloor$ consecutive odd values starting there. All heights (1) are in the asserted window since $b_0p<X+2p$, and $b_0\ge P^{2/3}$. The derivative of $C_b$ is $(p+3)/(b+2)^2\ll P^{-1/3}$. Its variation is $o(1)$, so at most two consecutive choices of the lists occur. Use a subinterval of at least $M/2$ values with the lists fixed.

We use [Baker, Harman and Pintz, *The difference between consecutive primes II*, Theorem 1](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=1). The bound for a consecutive gap near $P$ is $O(P^{.525})$. Since $p-C_b=O(P^{1/3})$, walking back and forward over $O(k+1)$ consecutive primes gives
$$
           r\asymp P,\qquad 0<|p-r|\ll(k+1)P^{.525}
                      \qquad (r\in\mathcal R).
$$
All these numbers stay in $[P/2,2P]$ by induction. The prime $p$ is not on the list. The same upper estimate on distance holds for the listed indices $j$. For each pair $(j,r)$ the argument of the remainder in (2) varies by at most $2M|p-r|=o(r)$, monotonically. The floor changes at most once. With $D=|\mathcal J||\mathcal R|\le(3k+1)(2k+1)$, there is a block of at least $M/(2(D+1))$ consecutive odd values on which all residues are affine. In local coordinates $b=b_*+2n$ the slopes are the **nonzero** integers $2(p-r)$.

Assign a different prime $a_{j,r}\in[2L,10L]$ to each pair so that $a_{j,r}\nmid 2(p-r)$. By the prime number theorem this interval contains $(8+o(1))L/\log L$ primes, and at most $(1+o(1))L/\log L$ of them divide any one slope, by their product. Since $D\le(1/6+o(1))L/\log L$, the greedy assignment succeeds.

The Chinese remainder theorem now gives a class of $n$ on which each $R_{j,r}(b)$ vanishes modulo its assigned prime. Its modulus is at most
$$
                 (10L)^D\le P^{1/6+o(1)}.
$$
There are at least $P^{1/12-o(1)}$ representatives in the block. Delete the at most $D$ points where some residue is the assigned prime itself. Each equality removes at most one point because the slope is nonzero. Every remaining representative gives composite residues simultaneously, proving the needed hypothesis in §2.

For the size of the interval, use
$$
 \frac{p-s_k}{2}\ge k+\frac{p+3}{2(b+2)}.
$$
Here $p/P\to1$ and $b\sim X/p$ uniformly, so the second term exceeds $P^2/(4X)$ for large $P$. Each $j=s_0,\ldots,s_{k-1}$ is a prime and gives $N=bp+j$ as required at the previous rank. If $s'$ immediately precedes $j$, then $s'\le s_0-2$, so
$$
 (b+2)s'\le bp+p-3-2(b+2)\le bp+j-3=N-3
$$
because $p-j\ll(k+1)P^{.525}=o(b)$. Thus these $k$ prime choices all pass the earlier single-jump test. This completes the proof of §1.

## 4. Shorter windows

In §3 any integer $M\to\infty$ with $M\le P^{1/4}$ works, provided the CRT step leaves more than $D$ representatives. The window is then $[X,X+4PM]$. In particular take $\lambda=\log\log P$.

* With $M=\lfloor\exp(\lambda^2)\rfloor$ and $k=\lfloor\sqrt\lambda/3\rfloor$ we have $D\le(2/3+o(1))\lambda$. The modulus is at most $\exp((2/3+o(1))\lambda^2)$. This gives a growing number of prime choices passing the single jump in a window of length $P^{1+o(1)}$.
* With $k=1$ the two lists have sizes 2 and 3. Take $M=\lfloor L^7\rfloor$. The modulus is at most $(10L)^6$, so there are $\gg L$ disjoint intervals even after the deletions. At $X=P^{5/3}$ each contains at least $P^{1/3}/4$ consecutive even heights, with $j=s_0$ passing the single jump and forcing a strict witness under success at $s_1$.

For comparison, the single jump alone rules out all but possibly one height with $C_b<j\le p$. The additional content here is the exclusion of that possible prime choice $s_{-1}$, the extension **below** the cutoff through $s_0,\ldots,s_{k-1}$, and the strict lower bound on the factor in §2.

## 5. Frequency for fixed rank

Another argument shows how often the entire interval in §2 is excluded. For each pair on each of the at most two lists, split at its possible wrap only. Each of the resulting progressions of positive residues has step of absolute value $d=2|p-r|$. If the progression is not reduced, it contains at most one prime. For a reduced progression of length $n\ge\sqrt M$, the [Brun–Titchmarsh bound of Montgomery and Vaughan, *The large sieve*](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) gives
$$
    O\left(1+\frac{nd}{\varphi(d)\log n}\right)
$$
prime values. Indeed one can remove the least term and apply the bound to the segment starting there, of length $nd$. We use $d/\varphi(d)\ll\log\log P$ by Mertens' theorem, splitting the prime factors at $\log P$. Counting shorter pieces trivially, the number of odd $b$ to discard is
$$
              O\left(D\sqrt M+\frac{DM\log\log P}{\log M}\right),
$$
where $D$ can be replaced by its common upper bound. Thus for $M=\lfloor P^{1/4}\rfloor$ and $k=\lfloor\sqrt L/\lambda\rfloor$, all but $O(M/\lambda)$ of the $M$ choices work. For $M=\lfloor\exp(\lambda^2)\rfloor$ and $k=\lfloor\lambda^{1/3}\rfloor$, all but $O(M/\lambda^{1/3})$ work. The intervals for different odd $b$ are disjoint. This frequency counts the selected intervals, not all the heights separating them.

## 6. Exclusion across several successive cofactors at the same rank

Here is a separate enlargement at the **same** chosen $b$. Fix $0<\epsilon<1/3$, take $P^{5/3}\le X\le P^{2-\epsilon}$ and define
$$
 \tau=\log\log\log P,\qquad H=\left\lfloor\frac{\tau}{5\log\tau}\right\rfloor,
 \qquad M=\lfloor\exp(2\sqrt L)\rfloor .
$$
All statements are for sufficiently large $P$. There is an odd $b$ among the $M$ successive odd integers starting at the same $b_0$ as in §3 such that, writing $Y=p/b\sim P^2/X$, in the interval
$$
                   bp+p-2HY\le N\le bp+p                         \tag{3}
$$
at most
$$
                     O_\epsilon\left(\frac{Y}{H^2\log P}\right)    \tag{4}
$$
even heights can be a first failure. This is an absolute upper bound on the remaining candidates. It uses no lower bound on primes in a particular interval of length $2HY$. We can simultaneously insist on the complete exclusion in §2 at this $b$ with $k=\lfloor\sqrt\lambda/3\rfloor$. The intervals can overlap and neither is required to contain the other. In particular the number in (4) is $o(P^{1/3}/\log P)$ at the lower boundary, over a strip of length $(2+o(1))HP^{1/3}$.

### Choosing the divisors

Take primes $a$ in $(2H,\sqrt L]$. By Mertens' theorem their reciprocal sum is $(1+o(1))\tau$. Separate them into $H$ disjoint sets $E_h$, each with reciprocal sum at least $4\log\tau$. This is possible by filling each set up to that sum with overshoot at most $1/(2H)$. Let
$$
              W_h=\prod_{a\in E_h}a,\qquad W=\prod_{h=1}^H W_h .
$$
Impose
$$
                       b\equiv-2h\pmod{W_h}\qquad(1\le h\le H).
$$
These are compatible, and $W\le\exp((1+o(1))\sqrt L)$ by the prime number theorem. Use the same block of affine residues as in §3 before imposing any congruence. The new conditions on $b=b_*+2n$ specify one class modulo $W$ since it is odd. The primes in §3 are all larger than $\sqrt L$, so the combined modulus is at most
$$
            W(10L)^D\le\exp((1+o(1))\sqrt L)
$$
since $D=O(\lambda)$. There are again more than $D$ representatives on the block. This gives the claimed simultaneous construction.

### Counting what can survive

Write $j=N-bp$. At a first failure, success at $p$ forces $j$ to be prime. Discard as a possible exception the smallest prime in $[p-2HY,p]$. For every other prime $j$ in that interval its prime predecessor $s$ belongs to the interval as well. A rank-$s$ witness at a first failure must have $r\le p$ and $m\ge b+2$ by §2. In the other direction,
$$
 (b+2H+2)(p-2HY)-(bp+p)
              =p\left(1-\frac{4H(H+1)}{b}\right)>0 .
$$
It follows that $m=b+2h$ for some $1\le h\le H$. Hence
$$
                    i\equiv j-2hp\pmod{W_h}.                       \tag{5}
$$
If $a\in E_h$ divides $j-2hp$, primality forces $i=a$. This requires $j\equiv2hp+a\pmod{b+2h}$. Since $2HY<b$, each such $a$ accounts for at most one $j$, and all these cases together cost at most $\sqrt L$. This explicitly includes the possibility that a small prime divisor is the entire index.

Otherwise $j$ is prime and coprime to $W_h$, and $j-2hp$ is also coprime to $W_h$. Since $a>2H$ and $a<p$, the classes $0,2hp\bmod a$ are distinct for every $a\in E_h$. There are exactly $\prod_{a\in E_h}(a-2)$ permissible reduced classes. Apply Brun–Titchmarsh in each class on an interval of length $2HY+2$. Indeed $Y\gg P^\epsilon$ and $W_h=P^{o(1)}$, so $\log((2HY+2)/W_h)\gg_\epsilon L$. For this $h$ the number of possible primes $j$ is
$$
 \ll_\epsilon\frac{HY}{L}
      \prod_{a\in E_h}\frac{a-2}{a-1}
 \le \frac{O_\epsilon(HY)}{L}\exp\left(-\sum_{a\in E_h}\frac1a\right)
 \ll_\epsilon \frac{HY}{L\tau^4}.
$$
Summing over $h$ gives $O_\epsilon(H^2Y/(L\tau^4))$. Since $H\le\tau$, this is $O_\epsilon(Y/(LH^2))$. Adding $1+\sqrt L$ proves (4).

## 7. Finite checks and remaining heights

For $P=1034867$, $p=1034863$, $b=10255$, $k=3$ the lists have $s_3=1034659$, $s_0=1034731$, $s_{-1}=1034767$, $P_3=1034941$. All $7\cdot 7$ residues in (2) are nonprime. The interval consists of the 102 even heights from $10613554726$ to $10613554928$ inclusive, inside $[P^{5/3},P^{1.667}]$. The three prime choices $1034707,1034729,1034731$ pass the single jump. The [script](../../scripts/check_first_rank_intervals.py) also finds a prime complement at each of these 102 heights by direct division, independently of minimality.

On small ranks the same script tests 2775 passing blocks, including 19172 even heights counted with multiplicity. Its separate two-cofactor check finds 41 instances of the possibility $i=a$ in (5) among 55712 witnesses. These checks concern finite implications, not the asymptotic density estimates.

For contrast, take $N=bp+3$ with $2P^{2/3}\le b\le3P^{2/3}$ odd. These heights lie inside every fixed residual band for large $P$. The single pair $i=3,r=p$ works at every smaller odd prime rank, while all prime factors of $N-3=bp$ are strictly below $P$. Thus the existence of earlier-rank witnesses can be satisfied entirely by this one row. This is not a counterexample to success at $P$. The [fixed-index calculation](chatgpt-2026-12-20-fixed-index.md) proves positive mass from the other rows for a positive proportion of these cofactors, leaving the individual exceptional heights open.

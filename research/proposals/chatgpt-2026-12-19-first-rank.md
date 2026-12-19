# A uniform exception bound in the rank variable

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 4668344725ef03131055ee1bc441953a4673188b on the review branch
- **Task ID** Issue #1, Wall II, collective deficits and first failure
- **Status** Sparse set of possible first failures at a fixed height. Individual exceptions remain. Proposed for independent review.
- **Dependencies** [Collisions](chatgpt-2026-12-19-collisions.md), [height](chatgpt-2026-12-19-height.md) including [Heath-Brown, Theorem 3](https://arxiv.org/pdf/1601.04493), [completion and signed dispersion](chatgpt-2026-12-19-dispersion.md), [rank chain](../../Goldbach/WilliamsonMurIIBridge.lean) and [rational checker](../../scripts/first_rank_20261219.py).

Let $Y$ tend to infinity, let $P$ be a prime in $[Y,2Y)$ and let $N$ be even. Call $P$ a first failure at $N$ if the family is bad there and every smaller odd prime rank succeeds at that same height. Let $p$ denote the prime immediately preceding $P$.

For every fixed $A\ge10$, the number of **triples** $(p,k,j)$ arising from such first failures with $P^{5/3}\le N\le P^A$, written as
$$
             N=kp+j,\qquad k\text{ odd},\quad j\le p\text{ an odd prime},
$$
is $O_A(Y^{0.85})$. This bounds separately the counts of exceptional first ranks, predecessor primes, owners $j$, and quotients $k$. In particular the proportion of ranks admitting such a first failure is $O_A(Y^{-0.15}\log Y)$. The same bound holds for the proportion of primes $j\le2Y$ whose progressions contain any such first failure for any predecessor in this dyadic range.

The bound on distinct **heights** in this statement holds even under restricted support alone, without rank minimality. For $P^{5/3}\le N\le P^2$ the exponent can be replaced by $0.822$ without the signed dispersion proposal, or by $0.8012$ with that proposal and the factorable sieve of Iwaniec.

The statement counts first failures at the same height. It does not count every occurrence satisfying only the previous-rank congruence. If the conditional passage via the repository's Theorem W is accepted, one may take $A=959$ for bad families. The lower cutoff $P^{5/3}$ is retained.

## 1. From a rank interval to a single cutoff

Put $x=\lfloor Y\rfloor$, $L=\log x$, $K=\log_x N$. Then $5/3\le K\le A+1$ for large $Y$. Define $I=\{\ell\le x:\ell\text{ odd prime}\}$, $m=|I|$, $n(q)=\#\{\ell\in I:q\mid N-\ell\}$. For any fixed $1/2<b<1$, write
$$
 V_b(N)=\frac1x\sum_{\sqrt x<q\le x^b}\log q\left|n(q)-\frac mq\right|.
$$
All $q$ in prime-counting sums are prime. By (8) of the collision note,
$$
 K\le b+V_b(N)+\frac1x\sum_{x^b<q\le x}(\log q)n(q)+o(1). \tag{1}
$$
To recall why this works even for $P$ as large as $2Y$, the distinct-base bound in §6 of the height note at cutoff $P$ shows that $o(x/\log x)$ primes above $x$ divide retained rows. Each divides at most one such row, contributing at most $\log N$ with all powers. This gives $o(x)$ total, and the same argument controls powers above $x$ of smaller bases. The remaining higher powers are negligible by Brun–Titchmarsh and dominated convergence. Bombieri–Vinogradov gives the contribution through exponent $1/2$.

We prove $V_b(N)>0.0001$ with $b=0.925$ on the full interval. Then (2) of the collision note applied once on the whole height interval $[1,x^{A+1}]$ gives $O(x^{2b-1})=O(Y^{0.85})$ distinct heights. This use of that estimate requires the bound to be independent of the interval length except through its logarithm. An ordinary mean square with an additional term $x^{A+1}/x$ would not suffice.

A first failure at $N$ fixes $P$ uniquely. Success at $p$ and failure at $P$ force $p\mid N-j$ for some odd prime $j\le p$, since any prime factors of all the complements are below $P$, and all the complements are composite. The owner $j$ is unique in $[1,p]$, including $j=p$ when $p\mid N$. Hence the triple $(p,k,j)$ is determined by $N$, proving the projection assertions once the height bound is known. The rank $P$ is determined by $p$, and $N$ by the triple.

## 2. The dyadic remainder

Use the Selberg upper square and Fourier separation of §3 in the collision note with local variables at cutoff $x$. Write $Q=x^t$, $b\le t\le1-\tau$ for fixed small $\tau>0$, $\lambda=1-t+d$ with $d>0$. The divisors of the square are below $x^{\lambda/2}$. With $n=N/2$, the nonzero Fourier modes on an expanded divisor block $a\asymp R\le x^\lambda$ reduce, up to factors $x^{o(1)}$, to
$$
 \frac{x}{RQ}\sum_{q\sim Q}\beta_q
 \sum_{a\asymp R,(a,q)=1}\gamma_a
 \sum_{0<|h|\le H}\nu_h e(hn\bar a/q),
 \qquad H=10RQx^{-1+\xi}\ll x^{d+\xi}.
$$
Here $\xi$ is arbitrarily small after the other parameters. All coefficients have size $x^{o(1)}$ and $\beta_q$ is initially supported on primes. Blocks with $H<1$ are discarded by rapid decay. Cauchy–Schwarz on $q$ permits extension to integers. Upon expansion write $a_1=gu,a_2=gv$, $(u,v)=1$, $M=guv$, $k'=h_1v-h_2u$. The zero determinant contributes $\ll x^{\xi/2+o(1)}\sqrt{xQ}$, saving a power. For $k'\ne0$, the inner sum is
$$
 C(k')=\sum_{(q,M)=1} w(q/Q)e(nk'\bar M/q)
$$
over integers, with a fixed smooth nonnegative majorant $w$ supported inside $(0,\infty)$ inserted before expansion. Put
$$
 Z=Q/M\gg x^{3t-2-2d},\qquad
 T=\frac{n|k'|}{MQ}\ll x^{K-1+\xi}.
$$
Indeed $M\asymp R^2/g$ and $|k'|\ll HR/g$. An upper bound $|C(k')|/Q\ll x^{-2d-\epsilon}$ with a fixed positive margin suffices for all the nonzero determinants. There are $O(R^2H^2)$ terms, so this part of the normalized remainder is $\ll x^{1+o(1)}H x^{-d-\epsilon/2}$. The sieve conclusion is
$$
 \sum_{Q<q\le2Q}(\log q)n(q)
 \le\left(\frac{2}{\lambda}+o(1)\right)\frac{x\log 2}{L}
$$
at every limiting level established by approaching from below. Throughout, the final range $1-\tau<t\le1$ costs $O(\tau x)+o(x)$ uniformly by the top blocks of the height and collision notes. First take $x\to\infty$ and then $\tau\downarrow0$.

## 3. Completion for the lower heights

For $5/3\le K\le2.4$ take $b=0.925$. For $5/3\le K\le2.0001$ we may alternatively take $b=0.911$. The limiting level is
$$
                     \lambda_*=(5-K-2t)/6 .
$$
Take $\lambda=\lambda_*-\eta$ for a sufficiently small positive fixed $\eta$. Then $d=\lambda+t-1>0$ and $T\gg x^{K-t-2\lambda}\gg x^{0.1}$ since $K-t-2\lambda_*=(4K-t-5)/3$. The latter expression is at least $2/9$ in this range.

For completeness the pre-differencing bound on $C$ in §1 of the dispersion note gives
$$
       |C(k')|\ll x^{o(1)}\sqrt{MT}
       \ll x^{(K-1)/2+\lambda+O(\xi)+o(1)}. \tag{2}
$$
Indeed reciprocity followed by Poisson summation gives dual frequencies $j$ of scale $J=n|k'|/Q^2$. One can take $k'>0$ by conjugation. Away from $j>0$, $j\asymp J$ the total is negligible by nonstationary phase since $T\gg x^{0.1}$. On this range the integral is $O(T^{-1/2})$ by the ordinary second derivative bound, and the complete Kloosterman sum is $O(x^{o(1)}\sqrt{M(j,M)})$ by Weil–Estermann. If any frequency occurs then $J\gg1$ and $\sum_{j\asymp J}(j,M)^{1/2}\ll J\tau(M)$ by expanding divisors. Multiplying by $Q/M$ proves (2), using $J=MT/Q$. Thus the exponent before small losses after multiplying $|C|/Q$ by $x^{2d}$ is
$$
       2d+(K-1)/2+\lambda-t=-3\eta.
$$

The total cost on the right of (1), omitting $V_b(N)$ and the error, is consequently bounded by
$$
               b+6\log\left(1+\frac{2(1-b)}{3-K}\right).
$$
Subtracting $K$ gives a convex function on the indicated intervals. Its endpoint values are below $-0.001$ by the rational checker. In particular the alternative $b=0.911$ proves the exponent $2b-1=0.822$ for the band through $K=2.0001$.

## 4. Reciprocal sums for larger heights

For $2.4\le K\le A+1$, $b=0.925$, one has $T/Z=n|k'|/Q^2\gg x^{0.4}$, hence $T\ge Z$. Split the sum over $q$ into classes modulo $M$ after reciprocity. In a class $q=My+\rho$, $0\le\rho<M$, the only varying phase is $nk'/(M^2(y+\rho/M))$. Its derivatives of order $i$ have constant sign and magnitude comparable to $T/Z^i$ for each fixed $i$. By partial summation and splitting into a bounded number of intervals it suffices to bound the unweighted sum on any subinterval of $y\asymp Z$. Summing over classes costs no further factor since $MZ=Q$.

The following two estimates, normalized by $Z$, apply to that sum:
$$
     \ll T^{1/6} Z^{-1/2}+ Z^{-1/4},
     \qquad
     \ll T^{1/14}Z^{-2/7}+ Z^{-1/8}. \tag{3}
$$
Here is a derivation. For the first estimate, the range $Z\le T\le Z^{3/2}$ is covered by the second derivative test $O(\sqrt T/Z+1/\sqrt T)$. At $T\ge Z^3$ the first term of (3) already dominates one. In the remaining range apply van der Corput differencing with $1\le h\le H_1\asymp Z T^{-1/3}$. The second derivative of the difference has magnitude comparable to $Th/Z^3$ by integration of the third derivative. The normalized square is therefore
$$
 \ll H_1^{-1}+(TH_1/Z^3)^{1/2}+(Z/(TH_1))^{1/2}.
$$
Taking the square root gives $O(T^{1/6}Z^{-1/2}+T^{-1/6})$. This last two-term estimate holds also for $1\le T\le Z^{3/2}$ by the second derivative test. The proof applies to phases with these same derivative bounds through order three.

For the second estimate in (3), use the first estimate up to $T=Z^{9/4}$ and the trivial bound for $T\ge Z^4$. Between those values difference with shifts $1\le h\le H_2\asymp (Z^4/T)^{1/7}$. On the shifted intervals the difference satisfies the preceding derivative hypotheses with height $Th/Z$, by integration of derivatives through order four. Applying the two-term estimate with the $T^{-1/6}$ term and averaging the shifts gives after taking the square root
$$
 \ll H_2^{-1/2}+(TH_2/Z)^{1/12}Z^{-1/4}
                         +(TH_2/Z)^{-1/12}
 \ll T^{1/14}Z^{-2/7}+T^{-1/14}Z^{1/28}.
$$
The last term is at most $Z^{-1/8}$ for $T\ge Z^{9/4}$. This proves (3).

Use the rows of the table, describing a bound $O_\epsilon(x^\epsilon T^p Z^{-a})$ with, in the first two rows only, the extra term $O(Z^{-c})$.
    
| Range of $K$ | Source | $p$ | $a$ | $c$ |
|---|---|---|---|---|
| $[2.4,3]$ | (3) | $1/6$ | $1/2$ | $1/4$ |
| $[3,3.7]$ | (3) | $1/14$ | $2/7$ | $1/8$ |
| $[3.7,4.3]$ | Heath-Brown order 4 | $2/((j-1)^2(j+2))$ | $p+(3j-2)/(j(j-1)(j+2))$ | none |
| $[4.3,5.5]$ | Heath-Brown order 5 | same with $j=5$ | same | none |
| $[5.5,10]$ | Heath-Brown order 9 | same with $j=9$ | same | none |

Heath-Brown's Theorem 3 is used in the form in the height note §1. Put
$$
 d_*(t,K)=\frac{a(3t-2)-p(K-1)}{2+2a},\qquad
 m_*=\frac{3a}{2+2a},\qquad h_*=d_*(1,K).
$$
Take $d=d_*(t,K)-\eta$ for a sufficiently small fixed $\eta>0$. At the limiting values $d_*>0.0005$ and $z_*=3t-2-2d_*>1/2$ on every rectangle, and $2d_*\le c z_*$ when the extra term occurs. These are affine checks at corners. The positive $\eta$ gives a strict power margin for both terms. Take $\xi$ and the derivative-test losses small after $\eta,\tau$. Hence the block estimate in §2 holds. Integration gives
$$
 b+2\int_b^1\frac{dt}{1-t+d_*(t,K)}
 =b+\frac{2}{1-m_*}\log\left(1+\frac{(1-m_*)(1-b)}{h_*}\right).
$$
After subtracting $K$ this is convex on each height interval. The checker verifies endpoint values below $-0.01$. 
For $10\le K\le A+1$ use the same derivative estimate at $j=\lceil 2K\rceil$, in a fixed finite set. Here $a=(3j-3+2/j)/((j-1)^2(j+2))<0.01$ since $(j-1)^2(j+2)=j^3-3j+2$ and $j\ge20$. Also $3t-2\ge0.775$ and $2K\le j$, so
$$
 a(3t-2)-p(K-1)
 \ge \frac{1.325j-0.325}{j^3}\ge\frac{1.3}{j^2}.
$$
It follows that $d_*\ge0.64/j^2>0.14/K^2$ since $j\le 2.1K$. Use $d=0.14/K^2$, leaving a fixed positive margin depending on $A$. The resulting bound $0.925+2\log(1+0.075K^2/0.14)$ is below $K-0.1$ at 10 and its derivative is less than $4/K$. This finishes the uniform $0.85$ bound by (1), without using the high-dispersion height exclusion.

## 5. Optional improvement in the band up to exponent two

Through $K\le1.8$, use the signed dispersion estimate of §4 of the dispersion note with $b=0.9006$. For $1.8\le K\le2.0001$ the ordinary factorable sieve argument extends to this whole interval. Specifically, take the limiting level $\lambda_*=(6-K-3t)/6$, set $\lambda=\lambda_*-\eta$ and $d=\lambda+t-1$. Use Iwaniec's factorable sieve as in the dispersion note §0 and Cauchy–Schwarz in $(q,s)$ there, with global lengths $S_*=x^{1-t-\eta}$ and $R_*=x^{d+\eta}$.

With $R,S$ now local lengths, $M\asymp R^2 S/g$ and $H\ll RSQx^{-1+\xi}$, the upper bound on $T$ is unchanged and $T\gg x^{K-t-2\lambda}$ since $M\ll (RS)^2\le x^{2\lambda}$. At $\lambda_*$ this latter exponent equals $(4K-6)/3\ge0.4$. The zero determinant contribution is $\ll x^{O(\xi)+o(1)}\sqrt{xQS}$, which saves a power for small $\xi$. The completion bound (2) gives the exponent $(K-1)/2+(1-t)/2+d+\eta/2-t$ for $|C|/Q$ up to the small Fourier losses, by $M\ll R_*^2 S_*$. Adding $2d$ gives $-5\eta/2$. The total including $b$ is bounded by $b+4\log(1+3(1-b)/(3-K))$ up to $o(1)$. At $b=0.9006$ this is smaller than $K-0.001$ on $[1.8,2.0001]$ by convexity and the checker. This supplies the exponent $0.8012$ over the full interval $5/3\le\log_P N\le2$ after passing to $x$ at the start.

## Scope of the bound

The count $O(Y^{0.85})$ is for the union over all heights and ranks in a dyadic rank interval, and the tuple count uses uniqueness of the first failing rank at a height. These estimates permit individual exceptional progressions $N=kp+j$. They provide no contradiction at a prescribed first failure.

## 6. Why the progression and the whole chain alone cannot remove exceptions

Fix $0<\epsilon<1/3$. Among the even heights $X\le N\le2X$, a subset of relative density
$$
                    \log\frac{3(2-\epsilon)}5+o(1)>0
$$
satisfies the previous-rank conditions and succeeds at every smaller rank for a single choice of $P$ in the residual band. Indeed require a prime
$$
               (2X)^{1/(2-\epsilon)}\le p\le X^{3/5}/2
            \quad\text{dividing } N-3.
$$
There is at most one such prime since $p>\sqrt{2X}$. Each contributes $X/(2p)+O(1)$ even heights, so summing gives the displayed density by Mertens. For $P=\operatorname{next}(p)$ Bertrand's postulate gives $P<2p\le X^{3/5}$, and $P^{5/3}\le N\le P^{2-\epsilon}$. Write $N=kp+3$. The quotient $k$ is odd and exceeds 3 for large $X$. At every smaller odd prime rank $s<P$, the prime divisor $p\ge s$ of the row indexed by 3 witnesses success. It is also private at $P$, since two distinct odd indices congruent modulo $p$ would differ by at least $2p>P$. The jump argument for $j>3$ does not apply. Thus even the whole chain at the fixed height leaves a positive-density family before imposing the failure at $P$. This says nothing about success at smaller ranks at every other height and does not construct a bad family.

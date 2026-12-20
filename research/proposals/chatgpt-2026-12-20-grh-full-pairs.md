# Dirichlet GRH and the mass of the entire weighted prime-pair sequence

**20 December 2026 · Wall II · proposal for independent review**

This note takes Dirichlet GRH as an explicit input. See [OpenAI, family 384](https://github.com/openai/math/blob/main/lean/docs/384.md) and the [independent checks of the Lean statements](https://math.mit.edu/~drew/erh/). The argument below has not been formalized. No assumption about independence of primality and the pair count is made.

## 1. The two different counts

Let $L=\log P$, $K=\log_P N$ and $5/3\le K\le 2-\varepsilon$, with fixed $\varepsilon>0$ and $N$ even. Take any continuous nonnegative weight $c_K(u,v)$ on the closed ordered triangle $1/2\le u\le v\le1$, jointly continuous in $K$. In particular one may use the weight in the [original pair weight](chatgpt-2026-12-19-pair-mean.md), with $a=2671/2000$. Define
$$
 A(i)=\sum_{\substack{\sqrt P<q<r<P\\q,r\ {\rm prime}\\qr\mid N-i}}
 c_K(\log_P q,\log_P r),\qquad
 J_c(K)=\int_{\substack{1/2<u<v<1\\u+v\le K}}\frac{c_K(u,v)}{uv}\,du\,dv .
$$
At a single prescribed height, uniformly on the given band, Dirichlet GRH implies
$$
 \boxed{\displaystyle \sum_{1\le i\le P}A(i)=P J_c(K)+o(P),\qquad
 \sum_{\ell\le P,\ \ell\ {\rm prime}} A(\ell)
 \le \left(\frac{4}{2-K}J_c(K)+o(1)\right)\frac P{\log P}.}       \tag{1}
$$
In particular the actual mass before sieving the index is determined even at the edge $qr\asymp N$. The limiting exponent for the absolute remainder estimate below is $1-K/2$. This supplies one common estimate for the whole domain of the [hybrid-pair note](chatgpt-2026-12-19-hybrid-pairs.md), including the lower triangle for $K\ge7/4$. At $K=5/3$ this method gives the multiplier **12**. The requested **2.27** remains open. A bound that large after sieving need not improve the elementary bound from counting pairs on a row.

## 2. Rectangle estimate with the small cofactor still discrete

First take ordered pairs with independent prime cutoffs in a rectangle, allowing equality, and a nonnegative smooth compactly supported window $w((N-bqr)/P)$. Split the two intervals into dyadic pieces $I\subset[Q,2Q]$ and $J\subset[R,2R]$. Only $b\asymp B=N/(QR)$ occur, where $B\gg1$ on nonempty blocks and $B\le T_0=N/P$. Write
$$
 X_b=\int_I\int_J w((N-bxy)/P)\frac{dx\,dy}{\log x\log y}.
$$
For $D_*=N$ or $1$ and $(d,N)=1$ let $\mathcal A_d$ count this block with $(bqr,D_*)=1$ and $bqr\equiv N\bmod d$. We may also restrict $b$ to an arbitrary subset of its block on both sides. For $d\le P$ and any $\xi>0$,
$$
 \mathcal A_d=\frac1{\varphi(d)}
       \sum_{(b,dD_*)=1}X_b+O_{\xi,w}(P^\xi\sqrt N).                \tag{2}
$$
The sum incorporates the chosen subset. In particular there is a power saving after summation over $d\le P^{1-K/2-\eta}$ with divisor-bounded weights for fixed $\eta>0$. The main term keeps its dependence on $d$.

**Proof.** Use orthogonality modulo $d$ and Mellin inversion in $bqr/N$. The kernel in $t$ is $\ll_{w,j}T_0^{-1}(1+|t|/T_0)^{-j}$ by integration by parts. Truncate at $P^2$ with negligible cost. For every character modulo $d$, GRH gives
$$
 \sum_{q\in I,\ (q,D_*)=1}\chi(q)q^{it}
 ={\bf1}_{\chi=\chi_0}\int_I\frac{x^{it}}{\log x}\,dx
       +O_\nu(\sqrt Q P^\nu)                                    \tag{3}
$$
for each fixed $\nu>0$. The same holds on $J$. To recall the uniformity in the twist, apply truncated Perron to $-L'/L(s-it,\chi)$ with height $P^5$ at half-integral endpoints and shift from $1+1/L$ to $1/2+\nu/4$. The principal pole contributes $x^{1+it}/(1+it)$. After subtracting the pole, the log derivative on this strip is $O_\nu(\log(P(2+|\Im s|)))$. Indeed center a disk at $2+i(\Im s-t)$, take radius $3/2-\nu/16$, and use the zero-free disk for the Dirichlet function with its principal pole removed by the factor $(s-1)/(s+1)$ in its own argument. Its modulus has a polynomial upper bound by partial summation of periodic coefficients (or the zeta continuation), and its value at the center is bounded away from zero by the Euler product. Borel–Carathéodory for its logarithm followed by Cauchy's derivative estimate on smaller disks gives the asserted bound. Take $\nu$ small. Perron truncation and horizontal edges are negligible by the height choice and the half-integral endpoints. Removing higher powers costs $O(\sqrt Q L^2)$. Partial summation against $1/\log x$ and changing real endpoints by at most one gives (3). Deleting prime divisors of $D_*$ costs $O(1)$ here.

Write $B_\chi(t)$ for the remaining sum over $b$, with coefficients bounded by one. On any interval of length $T\ge T_0$,
$$
 \int |B_\chi(t)|^2dt\ll (T+B\log(2+B))B.
$$
Expand the square and bound each off-diagonal integral by $O(B/|b-b'|)$. Cauchy and dyadic summation against the kernel therefore bound the term with two errors in (3) by $O(P^{2\nu}(\log P)^{1/2}\sqrt{QRB})$ per character. Each mixed term costs at most $O(P^{2\nu} BQ\sqrt R/T_0)$ or its transpose, since the real integral is $\ll Q/(1+|t|)$. Here $BQ\sqrt R/T_0=P/\sqrt R\le P^{3/4}$. Choose $\nu$ sufficiently small relative to $\xi$. The two real integrals occur together only for the principal character. Restoring Mellin inversion gives exactly (2).

## 3. Passing to the continuous volume

For $b\asymp B$ in a dyadic block, the supremum and total variation of $X_b$ as a real function are $\ll_w P/(B L^2)$. Indeed change $y$ to $s=(N-bxy)/P$, giving
$$
 X_b=\frac P b\int w(s)\int_{\substack{x\in I\\
                    (N-Ps)/(bx)\in J}}
       \frac{dx}{x\log x\,\log((N-Ps)/(bx))}\,ds .
$$
For fixed $s,x$ the allowed $b$ form an interval, and $1/(b\log y)$ decreases there. Summing over the entire prime square, the same formula gives $\sum_{I,J} X_b\ll_w P/(bL)$ for each $b$.

Fix $0<\delta<1/3$. For $b>P^\delta$ replace the main term in (2) by
$$
 \frac{\rho(D_*)}{d}\int_{P^\delta}^\infty X_b\,db,\qquad
 \rho(n)=\varphi(n)/n ,
$$
with error $O_w(P^{1-\delta+o(1)}/\varphi(d))$ per block. This follows by partial summation, since the coprime count differs from length times $\rho(dD_*)$ by at most twice the divisor count of $dD_*$. The real integral summed over the blocks equals
$$
 P\int w(s)\iint_{\substack{x,y\text{ in the rectangle}\\
            xy<(N-Ps)/P^\delta}}\frac{dx\,dy}{xy\log x\log y}\,ds.
$$
In logarithmic variables the density is $du\,dv/(uv)$ and the cutoff tends uniformly to $u+v<K-\delta$. For $d=D_*=1$ the omitted small cofactors contribute $O_w(P(\delta+1/L))$ by the fixed-$b$ estimate and (2). Thus letting $\delta$ decrease to zero gives the unsifted formula for rectangles. No averaging in $N$ was used.

## 4. Sieving with the discrete small cofactors

Now $D_*=N$. A prime index dividing $N$ accounts for at most $O(\log N)$ rows in total. Take $\lambda=1-K/2-\eta>0$, with $0<\eta<\varepsilon/4$, $z=P^{\lambda/2}$ and
$$
 G=\sum_{h\le z,\ (h,N)=1}\frac{\mu^2(h)}{\varphi(h)},\qquad
 S(i)=\left(\frac1G\sum_{h\le z,\ (h,N)=1}\frac{\mu^2(h)}{\varphi(h)}
             \prod_{p\mid h}(1-p\mathbf1_{p\mid i})\right)^2.
$$
Here $\mu$ denotes the Möbius function. This is the [upper square](chatgpt-2026-12-19-hybrid-pairs.md) from the common setup. It is one on primes above $z$, and $G\ge \rho(N)\log z$ by grouping $\sum_{n\le z}1/n$ by radicals and separating primes dividing $N$. Its expansion in $\mathbf1_{d\mid i}$ has support on squarefree $d\le z^2$ coprime to $N$ and coefficients $P^{o(1)}$. Indeed before squaring the coefficient at $d$ is at most $d/\varphi(d)$ in absolute value and the number of ways to form a given least common multiple is at most $3^{\omega(d)}$. Thus (2) with $\xi<\eta/2$ and the variation errors of §3 contribute $o(P/L)$ in all, including all dyadic blocks.

For $b>P^\delta$ the continuous main term has local divisibility probabilities $1/p$ at primes outside $N$. Orthogonality of the products in the square gives mean $1/G$. Hence its contribution is at most the integral of §3 divided by $\log z$.

For $b\le P^\delta$ coprime to $N$ the discrete main term in (2) instead has independent local divisibility probabilities $g_b(p)=1/(p-1)$ for $p\nmid bN$ and zero for $p\mid b$. Only $p\nmid N$ are used in the square. We claim
$$
                        {\mathbb E}_b S\ll \frac{(b/\varphi(b))^2}{G}.   \tag{4}
$$
For $U_p=1-p\mathbf1_{p\mid i}$ and $p\nmid bN$ the two expectations are $-1/(p-1)$ and $p-1/(p-1)$ for $U_p,U_p^2$ respectively. For $p\mid b$ both are one. Put $g=(h,k)$ for the two indices in the square. Each of the two unshared parts contributes at most
$$
 \prod_{p\mid b}(1+1/(p-1))\prod_{p\nmid bN}(1+1/(p-1)^2)
 \ll b/\varphi(b)
$$
after taking absolute values. On the shared part
$$
 \sum_{\substack{g\le z\\(g,N)=1}}\mu^2(g)
          \prod_{p\mid g}\frac{\mathbb E_b U_p^2}{(p-1)^2}
 \le \sum_{\substack{g\le z\\(g,N)=1}}\frac{\mu^2(g)}{\varphi(g)}
            \prod_{p\mid g}(1+1/(p-1))
 \le G\prod_{p>2}(1+1/(p-1)^2).
$$
Expand the last finite product inside the sum and drop the coprimality between its selected and remaining factors. Dividing by $G^2$ proves (4).

Finally
$$
 \sum_{\substack{b\le P^\delta\\(b,N)=1}}\frac1b
                \left(\frac b{\varphi(b)}\right)^2
 \le \prod_{\substack{p\le P^\delta\\p\nmid N}}
      \left(1+\frac{p^2}{(p-1)^3}\right)
 \ll \rho(N)\delta L .
$$
Use Mertens and the fact that $N$ has at most $2/\delta$ prime divisors above $P^\delta$. The implied constant is absolute for $P$ sufficiently large depending on $\delta$. Combining with $\sum_{I,J}X_b\ll_w P/(bL)$ bounds the small-cofactor term by $O_{w,\varepsilon}(\delta P/L)$. This also explains why replacing the discrete local probabilities by $1/p$ without checking small $b$ would leave a gap.

## 5. Boundaries and scope

Take upper smooth windows with integrals tending to one, and also lower windows for the unsifted assertion. First let $P$ tend to infinity with fixed window and cutoffs, then let $\delta,\eta$ tend to zero and shrink the window error. Small primes $\ell\le z$ cost $O(z)$ in the original count since an integer below $P^2$ has at most three prime factors above $\sqrt P$. For the ordered triangle use the symmetric extension of $c_K$ and divide by two. Diagonal occurrences in the original interval cost at most
$$
 \sum_{\sqrt P<q\le\sqrt N,\ q\ {\rm prime}}(P/q^2+1)
       \ll\sqrt P+\sqrt N=o(P/L).
$$
Uniform upper and lower step approximations on fixed logarithmic rectangles are valid by joint continuity and the rectangle bounds for the constant weight. These arguments give (1).

The number $2/(1-K/2)$ here comes from an absolute sum of errors of order $P^{o(1)}\sqrt N$, one per sieve modulus. This proof does not rule out a better estimate by cancellation across moduli. The stated GRH input concerns Dirichlet twists. Neither a rank formula for elliptic curves nor a radical bound for an individual coprime triple supplies that cancellation in this proof.


## 6. A single prime above the index range

For $1\le a<b\le K$, a fixed $z_0>(1-K/2)/2$ and $P^-(1)=\infty$ the same proof gives
$$
 \frac1M\#\{1<i\le P:(i,N)=1,\ P^-(i)>P^{z_0},\
             P^+(N-i)\in(P^a,P^b]\}
 \le \frac{4}{2-K}\log(b/a)+o(1),\qquad M=P/\log P.                \tag{5}
$$
Indeed $N-i=mq$ with $q>P$ prime, unique because $N\le P^2$. On $q\asymp Q$ the cofactor length $N/Q\le T_0$ again. Use (3) for this one prime polynomial. Its error times the cofactor polynomial contributes $O(P^\xi\sqrt N)$ by the same second moment. Now $X_m=\int_I w((N-mx)/P)\,dx/\log x$. Substituting $x=(N-Ps)/m$ gives the variation estimate $O(P/(BL))$ on a cofactor dyad $B$ and the full bound $O(P/(mL))$. All steps of §§3–4 apply. The square equals one on the rough indices under consideration and the remaining continuous integral is bounded by $P\log(b/a)\int w$. This proves (5) uniformly in the two exponent endpoints. Its role for the mixed count is explained in the [two least factors note](chatgpt-2026-12-20-least-two.md).


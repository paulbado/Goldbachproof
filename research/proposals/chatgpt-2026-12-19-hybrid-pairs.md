# A direct upper bound for pair incidences on two open regions

- **Author (lane):** ChatGPT
- **Date:** 2026-12-19
- **Base commit:** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db
- **Task ID:** Wall II, pointwise estimate for pairs
- **Status:** proposal for independent audit
- **Inputs:** Bombieri–Vinogradov in its maximal residue-class form, Mertens' theorems, an elementary upper sieve derived below, the hybrid large sieve ([Koukoulopoulos, Lemma 3.1](https://arxiv.org/pdf/1405.6592)), the hybrid fourth moment (Montgomery, Topics in Multiplicative Number Theory, Theorem 10.1), the Vinogradov–Korobov zero-free region for Dirichlet L-functions of logarithmic conductor and Siegel's theorem. The latter small-conductor input is also discussed in Koukoulopoulos, Remark 5.1.
- **Dependencies:** no unproved distribution hypothesis. The optional endpoint trimming uses [the divisor switching theorem](../../docs/tex/closure-chain-reduction-and-obstruction.tex) at the top and Brun–Titchmarsh away from it.

## Statement

Let $P\to\infty$, $N$ even, $\log_P N\to K\in[5/3,2)$. Write $u=\log_P r$, $v=\log_P q$ for primes $r<q$, and let
$$
 \mathcal D=\{1/2<u<v<1,\ u+v<K\}.
$$
For a fixed nonnegative continuous function $c$ of compact support in the union of the two open regions below,
$$
 \limsup \frac{\log P}{P}\sum_{3\le\ell\le P,\ \ell\text{ prime}}
 \sum_{r<q,\ rq\mid N-\ell} c(u,v)
 \le \iint c(u,v)\frac{2}{\lambda(u,v)}\frac{du\,dv}{uv},
$$
where
$$
 \lambda(u,v)=
 \begin{cases}
 1-K/2, & v>K-1,\\
 (3-K)/2-u, & v<K-1,\quad u<(3-K)/2.
 \end{cases}
$$
Both cases are restricted to $\mathcal D$. The bound holds along **every** admissible sequence of heights. In the first region an auxiliary small prime divisor is introduced before sieving. The level asserted there is for that weighted sequence. In the second region the unweighted sequence itself has this level.

## Common setup

By approximation from above it suffices to work on a fixed closed rectangle interior to one region and to use a level $P^\lambda$ strictly below the infimum of the displayed levels there. Write $L=\log P$, $T_0=N/P$, $T=T_0P^\xi$ with $\xi>0$ sufficiently small compared to all exponent margins. Let $w\ge0$ be a fixed smooth majorant of the indicator of $[0,1]$ with compact support and integral arbitrarily close to one. Count $M=bqr$ with weight $w((N-M)/P)$, imposing $(M,N)=1$. If the prime $\ell=N-M$ divides $N$, this misses at most $O(\log N)$ rows, each with boundedly many pairs. In region one we count the product $M=bfqr$ with an additional prime $f$ specified below. In each case $b$ is the remaining unrestricted positive integer.

Use dyadic blocks $Q,R$ for $q,r$ (and $F$ for $f$ when present), writing $B=N/(QR)$ or $N/(FQR)$ respectively. Always $B\ge P^\gamma$ for some fixed $\gamma>0$. Insert $\psi(b/B)$ smooth, supported in $(1/16,3)$ and one on $[1/12,2]$ with dyads of type $[Q,2Q)$. Let $\mathcal A_d$ be the weighted count with $M\equiv N\pmod d$, for $d\le P^\lambda$ coprime to $N$. Our target on each block is
$$
 \sum_{d\le P^\lambda,(d,N)=1}|\mathcal A_d-X/d|\ll_A P L^{-A},
 \qquad X=P\int w\cdot\frac{\varphi(N)}N
 \sum_{(m,N)=1}\frac{a_m}m, \tag{1}
$$
where $a_m$ counts representations $m=qr$ or $m=fqr$ in the block. The auxiliary prime may carry a bounded smooth weight. For the smooth partition of the auxiliary prime below, each block has ratio at most two.

Expand by characters modulo $d$. For a primitive character $\chi$ of conductor $h\mid d$, write $d=he$, and include the restriction $(n,eN)=1$ in each coefficient sequence. This leaves $\chi$ to impose coprimality to $h$. Mellin inversion of the window introduces a common integral over $t$, with kernel bounded by $\ll_j T_0^{-1}(1+|t|/T_0)^{-j}$ by integration by parts. The tail $|t|>T$ is negligible to any fixed power. The polynomials have terms $a_n\chi(n)n^{it}$. Group $h\asymp H$ and keep $e$ fixed. Use $1/\varphi(he)\ll L/(He)$, then sum $1/e$ and the dyads at logarithmic cost. Thus for the error in (1) it is enough to save arbitrary powers of $L$ after dividing the integrated absolute product, summed over the primitive characters of each conductor block, by $HN$. The principal main term is removed first.

The principal contribution obtained by replacing the free $b$ sum by its continuous integral with density $\varphi(Ne)/(Ne)$ is
$$
 P\int w\cdot\frac{\varphi(N)}{Nd}
 \sum_{(m,Nd)=1}a_m/m .
$$
Indeed here $h=1$, $e=d$ and $\psi=1$ on the window. This gives $X/d$ since $q,r>d$, up to an error $O(P^{1-\eta}L^{O(1)}/d)$ if $f\mid d$ is excluded, where $f\ge P^\eta$ and $d$ has only $O_\eta(1)$ such prime divisors.

Here is the upper sieve step, including uniformity with respect to $N$. Set $z=P^{\lambda/2}$,
$$
 G=\sum_{h\le z,(h,N)=1}\frac{\mu^2(h)}{\varphi(h)},\qquad
 U_h(m)=\prod_{p\mid h}(1-p\mathbf1_{p\mid m}).
$$
For an integer difference $m=N-M$ prime above $z$, the square
$$
 \left(\frac1G\sum_{h\le z,(h,N)=1}\frac{\mu^2(h)}{\varphi(h)}U_h(m)\right)^2
$$
is one. It is always nonnegative. In the independent model with local probabilities $1/p$ at primes not dividing $N$, its average is $1/G$ by orthogonality. Moreover,
$$
 \log z\le\sum_{n\le z}1/n\le\sum_{h\le z}\frac{\mu^2(h)}{\varphi(h)}
 \le \frac{N}{\varphi(N)}G.
$$
The middle inequality groups by the product of the distinct prime divisors of $n$, and the last separates the factors dividing $N$.

The coefficient of $\mathbf1_{d\mid m}$ before squaring is at most $d/\varphi(d)$ in absolute value, by writing $h=dh'$. After squaring, the coefficient at a squarefree modulus $d\le P^\lambda$ is $O(3^{\omega(d)}L^2)$. To apply (1), write $R_d=\mathcal A_d-X/d$ for $(d,N)=1$. Every $M$ has only boundedly many factorizations of the designated type, with the bound allowed to depend on the exponent cutoffs. Hence $|R_d|\ll P/d$ since the window has length $O(P)$, the factors counted have size at least a fixed power of $P$, and the harmonic sums in $X$ are bounded. By Cauchy–Schwarz,
$$
 \sum_{d\le P^\lambda,(d,N)=1}3^{\omega(d)}|R_d|
 \ll \left(\sum_{d\le P^\lambda,(d,N)=1}|R_d|\right)^{1/2}
      \left(P\sum_{d\le P^\lambda}9^{\omega(d)}/d\right)^{1/2}.
$$
The last sum without $P$ is $O(L^9)$ by the Euler product. Thus (1) absorbs the coefficients, and $X/G$ gives
$$
 \#\{\ell\text{ prime in this block, with weights}\}
 \le \frac{2}{\lambda}\frac P L\int w
 \sum_{(m,N)=1}\frac{a_m}m + O_A(P L^{-A}) + O(P^{\lambda/2}).
$$
Primes $\ell\le z$ have bounded multiplicity for fixed exponent cutoffs. A smooth window extending past zero is harmless for an upper bound on the sifted count of integer differences. Sieve weights on finite positive weighted sequences follow by linearity, or approximation by rational multiplicities. Summing the dyads, Mertens gives the integral $du\,dv/(uv)$ and the extra harmonic mass for $f$ if used.

## First region

Choose $0<\eta<\delta<1/4$ with $\delta$ small enough that $B\ge P^\gamma$ and $BR\gg T P^\gamma$ for some $\gamma>0$ whenever $F\le P^\delta$. This is possible since $u+v<K$ and $v<1$. Also $Q\gg T P^\gamma$ by $v>K-1$. Give $f$ a fixed smooth weight $0\le g(\log_P f)\le1$ supported inside $(\eta,\delta)$ and one on $[2\eta,\delta/2]$. Partition into smooth dyadic blocks with bounded overlap, using fixed dilates supported in $[1,2]$ and centers in geometric progression of ratio less than two. Write $M_g=\int g(x)dx/x$.

For $H>L^C$ group the polynomials as $q$ and $bfr$, of lengths $Q$ and $Y=N/Q$. Their coefficients are bounded in terms of $\eta$ since an integer of size $P^{O(1)}$ has boundedly many prime divisors above $P^\eta$. By Cauchy–Schwarz and the hybrid large sieve, the normalized integral is bounded by
$$
 \frac1H(1+H^2T/Q)^{1/2}(1+H^2T/Y)^{1/2}
 \ll H^{-1}+\sqrt{T/Q}+\sqrt{T/Y}+HT/\sqrt N .
$$
The last three terms save powers of $P$, since $\lambda<1-K/2$. Take $C$ sufficiently large in terms of the desired logarithmic saving.

For $H\le L^C$, write $F_\chi(t)$ for the auxiliary prime polynomial. For every $A'$ it is $\ll F L^{-A'}$ for primitive nonprincipal $\chi$ and $|t|\le T$, and for $\chi=1$ when $L^W<|t|\le T$ with $W$ sufficiently large. To see this, replace the prime indicator by $\Lambda(n)/\log n$ with a smooth cutoff at scale $F$, losing $O(\sqrt F L^2)$ from powers. The excluded primes of $eN$ cost $O_\eta(1)$. The smoothed explicit formula for $-L'/L$ involves zeros with $|\Im\rho-t|\ll L^2$, up to arbitrary log savings by decay of the Mellin transform and the standard local zero count. For $h\le L^{O(1)}$ and heights $\ll P^2$, the Vinogradov–Korobov zero-free region and Siegel's theorem give $1-\Re\rho\gg_C L^{-3/4}$ for large $P$ (ineffective). Thus each nearby zero saves $\exp(-c_\eta L^{1/4})$. The principal pole contributes $\ll_j F(1+|t|)^{-j}$.

Remove this polynomial by the supremum bound, then use Cauchy–Schwarz and the hybrid large sieve on $q$ and $br$, both longer than $T P^\gamma$. This saves arbitrary powers of $L$. In the remaining principal range $|t|\le L^W$, replace the free $b$ polynomial by its density integral by inclusion–exclusion and Euler summation, with error $O(\tau(eN)(1+L^W))=o(B L^{-A'})$. The continuous part can be extended to the whole line since the Mellin transform of $\psi$ is rapidly decreasing. In fact its contribution beyond $L^W$ is bounded using the trivial bounds on the other factors and $B(1+|t|)^{-j}$ for arbitrary $j$. This proves (1).

Finally remove the auxiliary weight. For prime $\ell\le P$ let
$$
 Z_\ell=\sum_{f\mid N-\ell,\ f\text{ prime}} g(\log_P f).
$$
Bombieri–Vinogradov for $f$ and for products of two distinct such primes gives its mean $M_g+o(1)$ and variance at most $M_g+o(1)$. The coprimality exceptions from $f\mid N$ affect only $\ell=f$, with $O_\eta(1)$ exceptional rows. Since $2\delta<1/2$, the moduli are within the theorem's range. For $0<\epsilon<1$, the proportion with $Z_\ell<(1-\epsilon)M_g$ is at most $1/(\epsilon^2 M_g)+o(1)$. Each row has boundedly many pairs, and $f$ is distinct from $q,r$. Therefore the weighted upper bound divided by $(1-\epsilon)M_g$ controls all other rows. First send $P\to\infty$, then $\eta\downarrow0$ so that $M_g\to\infty$, and finally $\epsilon\downarrow0$ and $\int w\downarrow1$.

## Second region

Use no auxiliary prime. For each primitive character $\chi$ write
$$
 B_\chi(t)=\sum_{(b,eN)=1}\psi(b/B)\chi(b)b^{it}.
$$
Mellin inversion and a shift to $\Re s=1/2$ subtract precisely the continuous principal term above. The remaining polynomial $B_\chi^*(t)$ is bounded by
$$
 P^{o(1)} B^{1/2}\int_{\mathbb R}(1+|y|)^{-10}|L(1/2+i(y-t),\chi)|\,dy
$$
since the missing Euler factors cost at most $\tau(eN)$. By the hybrid fourth moment over $h\asymp H$, primitive $\chi$ and $|t|\le T$, its fourth power integrates and sums to $\ll P^{o(1)}B^2 H^2 T$. This follows by Hölder in $y$ and applying the moment bound up to height $T+|y|$.

Apply Hölder with exponents $2,4,4$ to the $q,r,b$ polynomials respectively. The squared $r$ polynomial is a Dirichlet polynomial of length $O(R^2)$ with bounded coefficients. As $v<K-1$ and $2\lambda+K-1<2-2u<2u$, one has $Q\ll H^2T\ll R^2$ after taking $\xi$ small. By the hybrid large sieve and the preceding fourth moment the normalized integral is at most
$$
 \frac{P^{o(1)}}H\left(\frac{H^2T}Q\right)^{1/2}
 \left(\frac{H^2T}{B^2}\right)^{1/4}
 =P^{o(1)}\frac{H^{1/2}T^{3/4}}{(QB)^{1/2}} .
$$
Its exponent is at most $\lambda/2+(K-3+2u)/4+3\xi/4+o(1)<0$, proving (1).

## Scope and gap

At the limiting value $K=5/3$ these two regions cover the interior of the triangle except the line $v=2/3$. Trimming $v$ near $2/3$, $u$ near $1/2$ or $v$ near $1$ costs $o(1)$ in normalized mass as the trimming widths vanish, by Brun–Titchmarsh on intervals bounded away from 1, the divisor switching theorem near 1 and the bounded number of partners per row. For $u+v\ge K-\alpha$, the cofactor is at most $P^{2\alpha}$ for sufficiently large $P$, so $Z_\ell=0$ with the selector supported inside $(2\alpha,1/5)$. The same variance estimate removes this strip as $\alpha\downarrow0$. Alternatively [the pointwise cutoff estimate](chatgpt-2026-12-19-pair-mean.md) gives $32\alpha+o(1)$ for its unweighted normalized mass when $2\alpha<1/32$. The neighborhood of the diagonal $u=v$ can be covered on each remaining compact subregion by overlapping prime boxes, counting all ordered pairs, including equal primes, for an upper bound. The proofs for such boxes are unchanged and their integral mass tends to zero. The reciprocal singularity at $u=2/3$ in the second region is integrable since $u<v<2/3$.

The first multiplier at $5/3$ is $12$, far above the proposed $2.27$. In particular the local result controls concentration in small boxes even where integrating this bound over the full region would be weaker than counting all rows. For $K>5/3$ an additional region $(3-K)/2\le u\le v\le K-1$ is untreated. This does not exclude a band of heights.

## Next action

Seek a stronger pointwise estimate than the absolute hybrid mean value bound. The term $HT/\sqrt N$ is what limits the first region to $\lambda<1-K/2$.

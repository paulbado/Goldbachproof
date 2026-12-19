# A stronger pointwise lower bound below the square-root cofactor cutoff

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Necessary conditions proposed for independent review. The upper estimate excluding the band remains open.
- **Checks** [Exact upper sums and endpoint margins](../../scripts/short_hybrid_20261219.py)

Use the notation of [the truncated score](chatgpt-2026-12-19-truncated-a4.md). Let $P^{5/3}\le N=P^K\le P^{1.70}$ be even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$. Suppose that every prime factor of each $N-i$ for odd prime $i\le P$ is at most $P$. Use the final set $C$ of [paired rows](chatgpt-2026-12-19-paired-rows.md) or all odd prime indices $I$. Set $y=.499$ and $H=8\rho L^2$. Count
$$
 A_4^{\le y}(U)=\frac1M
 \sum_{P^{.00001}\le d\le P^y,\ (d,N)=1}
 \sum_{0<h<H,\ 2\mid h}(1-h/H)
 \#\{m:m,m+h\in\mathcal B,\ N-dm,N-d(m+h)\in U\}
$$
where $\mathcal B$ consists of the products of two distinct primes from $(\sqrt P,P]$.

The table gives strict lower bounds for $A_4^{\le y}(C)$ and hence $A_4^{\le y}(I)$ for sufficiently large $P$. Each line starts at $5/3$.

| Upper endpoint | Ordinary F and original hybrid levels | Ordinary F and §2 | Signed profile and §2 |
|---|---:|---:|---:|
| $1.67$ | .400 | .470 | .488 |
| $1.675$ | .370 | .450 | .466 |
| $1.68$ | .342 | .432 | .443 |
| $1.69$ | .270 | .375 | .389 |
| $1.70$ | .190 | .315 | .325 |

The first column uses the ordinary factorable estimate and the two regions already in [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md). Section 2 gives a new proof of an improved level on the excluded triangle by taking a sixth moment of a *dual Dirichlet polynomial*. It does not assume a sixth moment estimate for Dirichlet $L$-functions. Only the final column uses signed differencing of the determinant in [dispersion](chatgpt-2026-12-19-dispersion.md).

## 1. Ordinary estimate with the original pair input

Set $a=.925$, $R=K-a$, $z=K-y$, $c=(3-K)/2$. For the ordinary column put
$$
 G_K(t)=\frac{12}{6-K-3t},\qquad \lambda(u,v)=c-u .
$$
Write
$$
 \begin{aligned}
 V(K)&=\int_a^1 (1-a/t)G_K(t)\,dt,\\
 E(K)&=\int_{1/2}^{z/2}\int_u^{z-u}
 \frac{u+v-2a/3}{uv\lambda(u,v)}\,dv\,du,\\
 B(K)&=K-1/2-a-V(K)-E(K)-.000135.
 \end{aligned} \tag{1}
$$

For precision the ordinary single-prime bound uses the proof of [first rank](chatgpt-2026-12-19-first-rank.md) §5 at $5/3\le K\le1.70$, $a\le t\le1-\tau$, with fixed $\tau>0$. The margins remain positive as follows. Use the factorable upper linear sieve and separated remainders of [dispersion](chatgpt-2026-12-19-dispersion.md) §§0 and 2. At limiting level $\lambda_*=(6-K-3t)/6$, work at $\lambda'=\lambda_*-\eta$ with small fixed $\eta>0$. Choose lengths $S_*=P^{1-t-\eta}$, $R_*=P^{\lambda'+t-1+\eta}$, and $Q=P^t$. The zero determinant costs at most $P^{o(1)+O(\xi)}\sqrt{PQS_*}$ with frequency slack $\xi$ sufficiently small. In the notation of §2 there, the local modulus $M_0=guvs$ satisfies $M_0\le O(R_*^2 S_*)$ and $N/(M_0 Q)\gg P^{K-t-2\lambda_*}=P^{(4K-6)/3}\ge P^{2/9}$. Thus the absolute completion estimate for a nonzero determinant $k$ is $P^{o(1)}\sqrt{N|k|/Q}$ by the Poisson and Weil calculation preceding the differencing step of §1 there. With local lengths $R_0,S_0$ the frequencies are $\ll H_0=P^\xi R_0S_0 Q/P$, so $|k|\ll H_0R_0$. In the square divided by $P^2$ this costs
$$
 P^{o(1)+O(\xi)} H_0^2\sqrt{N H_0R_0/Q}/Q
 \le P^{-5\eta/2+o(1)+O(\xi)} .
$$
The last exponent follows by using $R_*,S_*$ and $6\lambda_*=6-K-3t$. Taking $\xi$ sufficiently small and then $\eta\downarrow0$ gives the multiplier $2/\lambda_*=G_K(t)$. The terminal strip costs $O(\tau)+o(1)$ in normalized log mass as in [collisions](chatgpt-2026-12-19-collisions.md) §3. Consequently the tail charge $(t-a)_+$ on prime factors above $P^a$ costs at most $V(K)+o(1)$ in units $M$.

For each row, write $A$ for its distinct prime factors above $\sqrt P$, $t_q=\log_P q$, and use the score
$$
                         \sum_{q\in A}\min(t_q,a)-a.
$$
The distinct-large-prime log mass of the deficient rows is at least $K-1/2-o(1)$ in units $ML$ by the inputs of the paired-row note. Thus the normalized sum of scores is at least $K-1/2-a-V(K)-o(1)$. A row with at most one large factor has nonpositive score. Passing to the final $C$ loses at most $.000085+o(1)$ by the deletion counts in §3 of that note, since each score is at most $K-a$. At $d<P^{.00001}$ a double row has small part $d$, so the total further loss is below $.000041+o(1)$ by [small parts](chatgpt-2026-12-19-cofactor-cdf.md) (1).

For each remaining double row with $d\le P^y$ the score is at most $R-\log_P d$. Its cofactor is coprime to $N$ by the repetition property in $C$. For excluded doubles and triples use the pair charge
$$
                           p(u,v)=\frac{u+v}{2}-\frac a3.
$$
An excluded double with $d>P^y$ has $u+v\le z$ and $p(u,v)\ge u+v-a$ since $z\le1.201<4a/3$. On a triple every pair satisfies $u+v<K-1/2<z$ and the three charges sum to the sum of the three exponents minus $a$. This is exactly the needed score since all three exponents are below $K-1<a$.

On the triangle $1/2<u<v$, $u+v<z$, we have $u<.601<c$. The original hybrid bound therefore gives the multiplier $2/(c-u)$ if $v<K-1$. When $v>K-1$ the first hybrid level $1-K/2$ is at least $c-u$. Thus the excluded charge costs at most $E(K)+o(1)$. Boundary trimming is as in the truncated-score note. In detail the edges at $u=1/2$ and $v=K-1$ cost arbitrarily little by Brun–Titchmarsh with boundedly many partners per row. At the diagonal one can use ordered overlapping boxes and bound their total area by a quantity tending to zero. The hypotenuse can be enlarged by a fixed arbitrarily small amount on each compact set. These arguments apply along converging subsequences of $K$, so they give uniform upper bounds. We have shown
$$
 \frac1M\sum_{d} B_d(R-\log_P d)\ge B(K)-o(1), \tag{2}
$$
where the cofactor range is exactly that of $A_4^{\le y}$ and $B_d$ counts $m\in\mathcal B$ with $N-dm\in C$.

Use the integer inequality of [tuple moments](chatgpt-2026-12-19-tuple-moments.md) §2. For $b\ge0$ write $\Psi(b)=\sum_{j\ge0}(b-j)_+$. Then $\binom n2\ge bn-\Psi(b)$ for every integer $n\ge0$. Integrate at fixed $d$ over sliding intervals of length $H$, with $b=g(R-\log_P d)$ for a fixed $g>0$ and $n$ the number of products in the interval. The support lies in an interval of length at most $P/d+H$, and a pair contributes its overlap $(H-h)_+$. Unit errors are $O_g(P^y/M)=o(1)$. By the coprime harmonic estimate used in [short gaps](chatgpt-2026-12-19-short-gaps.md), enlarging the cost integral to $[0,y]$ gives
$$
 A_4^{\le y}(C)\ge g B(K)-
 \sum_{j\ge0}\frac{(gR-j)_+^2-(g(R-y)-j)_+^2}{16g}-o(1). \tag{3}
$$
Here the subtracted term equals $\int_0^y\Psi(g(R-x))\,dx/8$.

## 2. A better level from the dual polynomial

For the second and third columns replace $\lambda$ on the triangle in (1) by
$$
 \lambda(u,v)=\min(\lambda_1,\lambda_2),\qquad
 \lambda_1=\frac{5-2K-2u}{4},\qquad
 \lambda_2=\frac{7-K-5u-3v}{5}. \tag{4}
$$
Both are positive and bounded away from zero since $u+v\le1.201$ and $u\le .6005$. Also $\lambda\le1-K/2$, so the case $v>K-1$ still follows from the first hybrid region. We prove the improvement for $v<K-1$. A direct extension above this boundary on this particular triangle is recorded below.

Use the setup, principal term and sieve of [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md). In a compact interior box let $r,q$ be primes of respective dyadic lengths $R_0=P^u$, $Q=P^v$, and let $B=N/(Q R_0)$ be the free cofactor length. Here $B$ is a length distinct from $B(K)$ in (1). Use a level $P^\ell$ strictly below the minimum of (4) on the box and let $T=P^{K-1+\xi}$ for small fixed $\xi>0$. Write the sieve modulus as $he$, with $\chi$ primitive of conductor $h\asymp H_0$, $H_0=P^s$, $0\le s\le\ell$. The coprimality restriction on the coefficients is $(n,eN)=1$. Denote the sum over this family and integration over $|t|\le T$ by $\int_*$. Set $U=H_0^2 T$, $D=H_0 T/B$.

For a smooth compactly supported weight $\psi$ on $(0,\infty)$ write
$$
 B_\chi(t)=\sum_{(b,eN)=1}\psi(b/B)\chi(b)b^{it}.
$$
Subtract the continuous principal contribution when $h=1$, as in the hybrid note, calling the remainder $B_\chi^*(t)$. We claim
$$
                   \int_* |B_\chi^*(t)|^6
                  \ll P^{o(1)} B^3(U+D^3). \tag{5}
$$
For clarity we allow an arbitrarily small $P^\epsilon$ loss in $P^{o(1)}$.

Expand coprimality over $l\mid eN$. Up to coefficients of modulus at most one, each term is the unrestricted polynomial at $B'=B/l$ for the primitive character. The corresponding pole terms add to the principal contribution with density $\varphi(eN)/(eN)$. The number of divisors is $P^{o(1)}$. By Mellin inversion the unrestricted polynomial has integrand $\widehat\psi(z)(B')^z L(z-it,\chi)$, where $\widehat\psi(z)=\int_0^\infty\psi(x)x^{z-1}dx$. Move to $\Re z=-A$ with $A$ a sufficiently large fixed number, extracting that pole. By the primitive functional equation the remaining integrand is
$$
 \widehat\psi(z)(B')^z\varepsilon_\chi
  (h/\pi)^{1/2-z+it}
  \frac{\Gamma((1-z+it+\kappa)/2)}{\Gamma((z-it+\kappa)/2)}
   L(1-z+it,\overline\chi),
$$
where $|\varepsilon_\chi|=1$ and $\kappa$ is the parity. This includes the zeta case. The moves use polynomial growth in vertical strips and rapid decay of the test transform.

Expand the last factor absolutely and truncate at $P^\delta H_0 T/B'=P^\delta lD$ for any fixed small $\delta>0$. The omitted integral is $O_A((H_0T)^{1/2}P^{-A\delta})$ by the gamma ratio estimate from Stirling, since the tail on the line $-A$ is $\ll_A(P^\delta H_0T/B')^{-A}$ even if the cutoff is less than one. Take $A$ large after $\delta$. For the retained finite polynomial move the contour back to $\Re z=1/2$. The gamma ratio has no poles in this strip and has modulus one on the final line. Each dyadic block $m\asymp X$ then costs at most
$$
 (B')^{1/2}\int_{\mathbb R}|\widehat\psi(1/2+iw)|
 \left|\sum_{m\asymp X}\frac{\overline\chi(m)m^{iw-it}}{\sqrt m}\right|dw
$$
up to an absolute constant, with the last block truncated.

For fixed $w$, cube the inner polynomial. Its length is $O(X^3)$ and its coefficient square sum is $P^{o(1)}$ by the divisor bound, uniformly in $w$. The hybrid large sieve for primitive characters (the same Lemma 3.1 of [Koukoulopoulos](https://arxiv.org/pdf/1405.6592) as in the hybrid note) therefore bounds the integrated sixth power by $P^{o(1)}(U+X^3)$. Hölder for the rapid weight and summation over the dyads give a bound
$$
 P^{o(1)}(B/l)^3\big(U+P^{3\delta}(lD)^3\big)
 \le P^{3\delta+o(1)} B^3(U+D^3).
$$
This cancellation of the powers of $l$ is important for unrestricted $eN$. Summation over divisors and the arbitrary choice of $\delta$ prove (5).

Now use Hölder with the exponents $2,3,6$ for $q,r,b$ respectively. The $q$ polynomial has normalized $L^2$ norm $\ll P^{o(1)}(U/Q)^{1/2}$ since $v<K-1$. The $r$ polynomial has normalized $L^2$ norm $\ll P^{o(1)}(U/R_0)^{1/2}$ and normalized $L^4$ norm $\ll P^{o(1)}$ by applying the hybrid large sieve to its square. Indeed $U\ll R_0^2$ since $\ell<1-K/2$ and $2u>1$. Its normalized $L^3$ norm is thus $\ll P^{o(1)}(U/R_0)^{1/6}$ by interpolation. Normalization divides each polynomial by its length.

After division by $H_0 N$, as required in the hybrid proof, the absolute error integral is bounded by
$$
 \frac{P^{o(1)}}{H_0}
      \left(\frac UQ\right)^{1/2}
      \left(\frac U{R_0}\right)^{1/6}
      \frac{(U+D^3)^{1/6}}{B^{1/2}}.
$$
The two exponents of $P$ from $U$ and $D^3$ in the last factor are respectively
$$
                \frac{4s+2K-5+2u}{6},\qquad
                \frac{5s+K-7+5u+3v}{6},
$$
up to $O(\xi)+o(1)$. Both are negative with fixed margin by (4), after choosing $\xi$ small enough. This establishes the required distribution estimate (1) of the hybrid note. The upper square there now gives the multiplier $2/\lambda$ on taking the limit of levels. The argument applies also to ordered overlapping boxes near the diagonal since only bounded prime coefficients and divisor bounds were used. On the small corner $v\ge K-1$, one can instead keep this argument with the $q$ factor $(1+U/Q)^{1/2}$. When $Q>U$ we have $s\le.0005+o(1)$ since $v\le K-.999$. The additional loss is at most $P^{.0005+o(1)}$, absorbed by the fixed margins in both exponents at such $s$. Indeed $5-2K-2u\ge.399$ and $7-K-5u-3v\ge.496$ on the triangle. This completes the new hybrid input.

For the last column only, use in addition $G_K(t)=36/(18-4K-7t)$ in (1), the improved single-prime profile from [dispersion](chatgpt-2026-12-19-dispersion.md) §§1–4. Its range condition holds on every compact part of $[a,1)$ since $a>\max(7/8,K/2)$. The terminal bound is unchanged.

## 3. Uniformity and exact numerical verification

For a fixed choice of $g>0$ the explicit right side of (3) before the error is concave in $K$ on this band. The penalty is a positive integral of convex functions of $K$, and the same is clear for $V(K)$. For $E(K)$ keep $u$ fixed and integrate in $v$ from $u$ to $K-y-u$, interpreting an empty integral as zero. On the nonempty range the integrand is
$$
                 \frac{1+(u-2a/3)/v}{u\lambda(u,v)} .
$$
It is nonnegative, increasing in $v$ since $u\le .6005<2a/3$, and nondecreasing and convex in $K$ since the reciprocal level is a maximum of positive reciprocal affine functions. The moving upper limit preserves convexity here. Indeed the derivative is the sum of the boundary value and the integral of the partial derivative in $K$, both nondecreasing, with an upward jump at first contact. Equivalently use right derivatives at the breakpoints. Integrate in $u$ over the fixed range $[.5,.6005]$. It therefore suffices to check both endpoints of each claimed interval. Values of $g$ used in table order are
$$
 \begin{array}{c|ccc}
 K_{\max} & \text{original} & \text{sixth moment} & \text{sixth and signed}\\ \hline
 1.67  & 7 &7.6&7.7\\
 1.675 &6.75&7.4&7.45\\
 1.68  &6.35&7.1&7.2\\
 1.69  &5.6&6.6&6.7\\
 1.70  &4.6&5.9&6
 \end{array}
$$

The rational checker uses mesh $1/60000$ and upward rounding for each contribution in units $10^{-16}$. It uses right endpoints for $V$ since the integrand is increasing. For $E$, let $u_0,u_1$ be the left and right endpoints of a mesh cell, put $v_*=z-u_0$ and $b=2a/3$. The base integral in $v$, using $u_1$ in the numerator, is bounded from above by
$$
 (v_*-u_0)+(u_1-b)\log(v_*/u_0).
$$
The logarithm has negative coefficient and is bounded from below by 21 terms of the positive odd-power series in $(x-1)/(x+1)$, with downward rounding. In the denominator use $u_0$ and the base level at $u_1$, either $c-u_1$ or $\lambda_1(u_1)$. For (4) add a correction using $1+(u-b)/v\le1$. At $u_1$, $\lambda_1-\lambda_2=3(v-v_0)/5$ for $v_0=(3+6K-10u_1)/12$. Thus the additional integral in $v$ is bounded by
$$
 \frac{3(v_*-v_0)_+^2}{10 u_0\lambda_1(u_1)\lambda_2(u_1,v_*)}.
$$
The second level also decreases with $u$, so these upper sums cover the cell. All assertions use integer or rational arithmetic.

The estimated quantity is a necessary lower bound at one height. No claim is made that the corresponding upper estimate is known. In particular the sixth moment in §2 controls a free cofactor in one incidence problem. It does not estimate the joint two-product short-shift statistic from above.

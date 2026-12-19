# Discounting repeated witnesses in the cofactor sieve

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II
- **Status** Proposed analytic argument for review. The criterion can still fail at an individual height.
- **Inputs** [All moduli](chatgpt-2026-12-19-all-moduli.md) and the harmonic singular-factor mean in [owner progression](chatgpt-2026-12-19-owner-progression.md) §6.
- **Checks** [Rational integral bounds and finite sieve identities](../../scripts/shifted_sieve_20261219.py)

## 1. Improved criterion

Use the notation in §5 of the all-moduli note. Fix $0<\epsilon<1/3$ and take
$$
 a=.26,\qquad g=1-a,\qquad \delta_0=a\epsilon,\qquad
 \theta_0=1-\delta_0,\qquad D_0=p^{\theta_0} .
$$
For $P^{5/3}\le N=pb+u\le P^{2-\epsilon}$, even, $p$ the prime preceding $P$, assume (1) of that note at $A=20$ with this $D_0$. Then the number $V(N)$ of odd prime indices $i\le p$ with a prime factor $r\ge P$ dividing $N-i$ satisfies
$$
 V(N)>.003\,p/\log p.
$$
In the band through $P^{1.68}$, take $\epsilon=.32$. Then there are at most $p^{.5968+o(1)}$ exceptions for each prescribed $p,u$ by the all-moduli estimate. In the full band the exception bound on each dyad $B\le b<2B$ is $Bp^{-.26\epsilon+o(1)}$. This proof uses neither of the proposed single-prime upper profiles.

## 2. Reusing a square at another cofactor

Write $K'=\log_p N$, $I$ for the odd prime indices through $p$, $m_I=|I|$, and $L=\log p$. Set
$$
 e=\max(\epsilon,2-K'),\qquad \delta=ae,\qquad \theta=1-\delta,\qquad D=p^\theta.
$$
We have $\epsilon\le e\le1/3$ and $K'=2-e+O(1/L)$ by Bertrand. Since $D\le D_0$, the assumed discrepancy estimate holds through $D$. For a genuine prime $D<q\le p$ dividing $N-i$, set $k=(N-i)/q$, discarding the negligible indices $i\mid N$. Then $(k,N)=1$ and
$$
 A_0=(N-p)/p\le k\le N/D,\qquad
 t=\log_p k=K'-1+e x,\qquad
 C(x)=K'-t=1-e x.
$$
The range of $x$ is $[-o(1),a]$. The short strip $x<0$ is retained with the unmodified sieve weight. Write $\lambda_{k,d}$ for the Selberg coefficients of (6) in the all-moduli note, with the slightly shortened cutoff $z_k=p^{e(g-x)/2}/L^2\le\sqrt{D/k}$ for sufficiently large $p$, using $K'=2-e+O(1/L)$. Put
$$
 Z_k(i)=\left(\sum_{d\le z_k,\ kd\mid N-i}\lambda_{k,d}\right)^2.
$$
On the genuine occurrence $Z_k(i)=1$. Also, if $\ell\mid k$ is prime and $k'=k/\ell\ge N/p$, then $Z_{k'}(i)=(1+\lambda_{k',\ell})^2$, interpreting an absent coefficient as zero. Indeed $(N-i)/k'=\ell q$ and $q>D>z_{k'}$.

For $x\ge0$ select primes $\ell\mid k$ with $\eta\le v=\log_p\ell/e\le x$, where $0<\eta<a$ is fixed for now. Asymptotically uniformly on this range,
$$
 (1+\lambda_{k',\ell})^2=\psi(x,v)+o(1),\qquad
 \psi(x,v)=\frac{4v^2}{(g-x+v)^2}.                              \tag{1}
$$
All weighted remainder estimates in the all-moduli note remain valid with the shorter cutoff. We have $\ell<z_{k'}$ since $v\le a<1-2a$. By the inversion formula there,
$$
  -\lambda_{k',\ell}=(1+w_{k'}(\ell))
      \frac{\sum_{j\le z_{k'}/\ell,\ (j,\ell N)=1}\mu^2(j)w_{k'}(j)}
           {G_{k'}(z_{k'})}
     =\frac{\log(z_{k'}/\ell)}{\log z_{k'}}+o(1).
$$
Indeed $w_{k'}(\ell)\ll p^{-e\eta}$ and excluding multiples of $\ell$ costs at most $w_{k'}(\ell)G_{k'}(z_{k'})$ in the numerator. Both logarithms are $\gg_e L$. This proves (1).

Set $P_{k,\ell}=(1+\lambda_{k/\ell,\ell})^2$. In increasing order of $k$, for $(k,N)=1$ in the indicated cofactor range, define
$$
       W(k)=\left(C(x)-\sum_{\ell} P_{k,\ell} W(k/\ell)\right)_+,
$$
summing only over the selected primes, with the sum empty for $x<0$. Then $0\le W(k)\le C(x)$, and for every retained index
$$
       \sum_{D<q\le p,\ q\mid N-i,\ q\ {\rm prime}} \log_p q
                         \le \sum_k W(k)Z_k(i).                      \tag{2}
$$
There is at most one top prime on the row since $2\theta>K'$ for all sufficiently large $p$. The cofactor $k$ and the distinct $k/\ell$ contribute at least $C(x)\ge\log_p q$ if such a prime occurs.

## 3. A lower bound for the discount

Write $\Delta(k)=C(x)-W(k)$. Put $H_{k,\ell}=P_{k,\ell}C(x-v)$ for each selected $\ell$. These are in $[0,C(x)]$ for large $p$, by (1) with $\psi\le(2a/g)^2$ and $C(x)\ge1-a/3$. Use
$$
 \min(1,\sum b_j)\ge1-\prod(1-b_j)
              \ge \sum b_j-\sum_{i<j} b_i b_j,\qquad 0\le b_j\le1 .
$$
Applying this with $b_j=H_{k,\ell}/C(x)$ and paying the full error of replacing $W(k/\ell)$ by $C(x-v)$ gives
$$
 \Delta(k)\ge
       \sum_\ell H_{k,\ell}
      -\frac1{C(x)}\sum_{\ell<r}H_{k,\ell}H_{k,r}
      -\sum_\ell P_{k,\ell}\sum_{r}H_{k/\ell,r}.                       \tag{3}
$$
Here the inner $r$ in the last term is selected at $k/\ell$ and can equal $\ell$ when $\ell^2\mid k$. We used $\Delta(k/\ell)\le\sum_r H_{k/\ell,r}$.

By (6)–(7) of the all-moduli note with the shorter cutoff, the upper bound from (2), summed over all prime indices and divided by $m_I$, is at most
$$
      \sum_{(k,N)=1}\frac{\mathfrak S(Nk)}{k}
                   \frac{2(C(x)-\Delta(k))}{e(g-x)L}+o(1).    \tag{4}
$$
The argument permits $W(k)$ to depend on $N$ and all the selected primes, since the remainder is bounded in absolute value with a fixed bounded weight.

For the mean in (4), a continuous function of $x$ has measure $e L\,dx$ before normalization. Adding the summation over a selected prime $\ell$ in (3) contributes the measure $dv/v$ in the limit. A distinct ordered pair contributes $dv/v\,dw/w$, where $w=\log_p r/e$. Here are details. Write $k=hm$ with $h$ the product of the one or two specified primes. For $(k,N)=1$ one has $\mathfrak S(Nhm)=\mathfrak S(Nm)(1+O(p^{-e\eta}))$, using the local factors and including the case where a specified prime already divides $m$. The lower endpoint for $m$ is $\gg p^{2/3-2a/3}$, above $p^{.49}$, so the harmonic mean in §6 of the fixed-owner note works verbatim with the same divisor truncation $p^{.1}$. The factor $1/h$ gives the displayed measures by Mertens. Omitting primes dividing $N$ is negligible since they are above $p^{e\eta}$. Repeated specified primes cost $o(1)$ after normalization by $\sum_{\ell\ge p^{e\eta}}\ell^{-2}=o(1)$. The same bound removes the excluded diagonal for distinct pairs. First take finite boxes, then use that the boundary hyperplanes have limiting measure zero. All replacements by (1) cost $o(1)$ at fixed $\eta$, since at most $O_{\eta,e}(1)$ selected primes divide $k$.

For $E=1/3$ define
$$
 A(x)=\int_0^x \psi(x,v)\frac{dv}{v}
       =4\left(\log\frac g{g-x}-\frac xg\right),\qquad
 A_E(x)=\int_0^x \psi(x,v)(1-E(x-v))\frac{dv}{v}
       =A(x)-4E\left((2g-x)\log\frac g{g-x}-2x\right).
$$
Sending $\eta$ to zero after the limit is justified by absolute integrability. In the positive term of (3) use $C(x-v)\ge1-E(x-v)$. In the negative terms use $C\le1$ and $1/C(x)\le1/(1-Ex)$. The double integral in the last term is bounded by
$$
 \int_0^x\psi(x,v)A(x-v)\frac{dv}{v}
 \le\frac{2x^4}{3g(g-x)^3},
$$
since $A(y)\le2y^2/(g(g-y))$ by the logarithm series. Thus the subtraction due to $\Delta$ in (4) is at least
$$
   G_E=2\int_0^a\left(A_E(x)-\frac{A(x)^2}{2(1-Ex)}
                         -\frac{2x^4}{3g(g-x)^3}\right)\frac{dx}{g-x}
                                                                    \tag{5}
$$
up to vanishing terms.

## 4. Constants and pointwise implication

The reference term for $C$ in (4) is $2\int_0^a (1-e x)/(g-x)\,dx$. Subtract this and the small-prime upper bound $\theta+o(1)$ from the total log mass $K'+o(1)$, restoring (5). This gives
$$
    \frac{V(N)}{p/L}\ge
      \frac{K'-1-e a-2(1-e g)\log(g/(g-a))+G_E}{K'}-o(1). \tag{6}
$$
In fact the numerator in (6) is, up to $o(1)$,
$$
       1-e(1+a)-2(1-eg)\log(g/(g-a))+G_E .
$$
This is decreasing in $e$, by $2g\log(g/(g-a))<1+a$. Its value at $e=1/3$ is greater than $.0062$ as checked by the rational sums in the linked script. Since $K'\le2$ this proves the announced fraction. One may first pass to a subsequence where $e$ converges, for the box approximations of §3. The bounds are uniform since $\epsilon>0$ is fixed and the numerical lower bound is strict.

At a purported bad height the discrepancy estimate must fail even with cutoff $D=p^{1-.26e}$. The same substitution of $W(k)$ for the initial cofactor weight, with the shorter sieve cutoffs, can be used in the two-halves argument of [balanced rows](chatgpt-2026-12-19-balanced-rows.md) §4. The resulting common weighted signed discrepancy exceeds $.006$ times the size of each half. Indeed both halves share the counts up to $D$, the expanded squares have the same coefficients on both halves, their absolute values after grouping are bounded as before since $W(k)\le 1+o(1)$, and the gain (5) applies to the reference terms. This simultaneous obstruction leaves open the case of a single exceptional quotient.

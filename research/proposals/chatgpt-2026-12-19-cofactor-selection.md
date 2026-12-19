# Sifting the prime index after an arbitrary selection of cofactors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytic proposal for independent review. The final individual-height exclusion is open.
- **Checks** [Rational bounds and margins](../../scripts/cofactor_selection_20261219.py)
- **Inputs** [Prime fourth moment](chatgpt-2026-12-19-prime-fourth.md), [hybrid large sieve](https://arxiv.org/pdf/1405.6592) Lemma 3.1, [Huxley](https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf#page=3) Lemma 1, [Wolke](https://www.impan.pl/shop/en/publication/transaction/download/product/82228#page=3) (2.2.6), the [small-part sieve](chatgpt-2026-12-19-cofactor-cdf.md) and the terminal estimate in [fixed progressions](chatgpt-2026-12-19-fixed-progression.md).

## 1. A bound on the sum of the positive excesses

Use the [consecutive lists](chatgpt-2026-12-19-adjacent-gaps.md) at even $N=P^K$, $5/3\le K\le 1.68$. Write $L=\log P$, $M=P/L$, $\tau=K-1$, $T_0=N/P$ and
$$
 P^{.00001}\le b\le P^{.499},\quad (b,N)=1,\quad x_b=\log_P b.
$$
For fixed nonnegative continuous $c$ on the closed exponent triangle, put
$$
 B_b(c)=\sum_{\substack{\sqrt P<r<q\le P\\ r,q\ {\rm prime}\\
                        N-brq\ {\rm odd\ prime\ in}\ [1,P]}}
                 c(\log_P r,\log_P q).
$$
Use the local factor of the small-part note
$$
 \mathfrak S(n)=2\prod_{p>2}(1-(p-1)^{-2})\prod_{p\mid n,\ p>2}\frac{p-1}{p-2}
 \qquad(2\mid n).
$$
With $s=K-x$ put
$$
 \Lambda(K,x)=\max\left(1-\frac{13K}{24}-\frac x8,
          \min\left(1-\frac K2-\frac{s}{16},\frac32-\frac K2-x-\frac{s}{8}\right)\right).
$$
The proposed limiting levels and density are
$$
 \lambda(v,x)=
 \begin{cases}
  1-K/2 & v>K-1,\\
  \Lambda(K,x) & v\le K-1 ,
 \end{cases}
 \qquad
 D_c(K,x)=\int_{\max(1/2,s-1)}^{s/2}
        \frac{2c(u,s-u)}{\lambda(s-u,x)}\frac{du}{u(s-u)},
 \quad s=K-x .
$$
Then uniformly over the indicated heights,
$$
 \boxed{\displaystyle
 \frac1M\sum_b\left(B_b(c)
    -\frac{P\,\mathfrak S(Nb)}{b L^2}D_c(K,x_b)\right)_+=o(1).}       \tag{1}
$$
This controls arbitrary subcollections of the lists, including ones chosen from their actual occupancies or gaps. An individual list may exceed the displayed main term. The error is in units of the total number of prime indices.

For $x<2-K$ the longer prime has exponent above $\tau$ apart from endpoints. Thus for $c=1$ the density there is
$$
 D_1(K,x)=\frac{2}{1-K/2}g(K-x),\qquad
 g(s)=
 \begin{cases}
 \log(2s-1)/s & s\le 3/2,\\
 -\log(s-1)/s & s\ge 3/2 .
 \end{cases}                                                       \tag{2}
$$
The singular masses $\nu_b=\mathfrak S(Nb)/(b L)$ have limiting measure $dx$ on the exponent interval by (4) of the small-part note. Sections 2–5 prove (1). Section 6 uses (2) to remove the small cofactors, then (1) to handle selected sets on the full range.

## 2. A level of distribution uniform in the cofactor coefficients

Let $0\le\alpha_b\le1$ be arbitrary, supported on the indicated cofactors. We keep these coefficients throughout. On a smooth dyadic block write $R=P^u$, $Q=P^v$, $B=N/(RQ)=P^x$ for the lengths of $r,q,b$. These exponents are those of the block scales and may differ from the individual exponents by $O(1/L)$. We may restrict $b\asymp B$. Use fixed nonnegative smooth weights $U(r/R),V(q/Q)$ supported on dyads, and a fixed nonnegative smooth compactly supported majorant $w$ of $\mathbf1_{[0,1]}$ with integral arbitrarily close to one. Work in a compact part of either region $v>\tau$ or $v<\tau$, away from $v=1$, allowing overlapping prime blocks near the diagonal. Take $0<\theta<\lambda(v,x)$ with fixed slack, using the infimum over each small exponent rectangle.

Let $\mathcal A_j$ count the triples with $(brq,N)=1$ and $brq\equiv N\bmod j$, with weight $\alpha_b U(r/R)V(q/Q)w((N-brq)/P)$. Define
$$
 X_j=\frac1{\varphi(j)}\sum_{(b,j)=1}\alpha_b
 \iint U(r/R)V(q/Q)w((N-brq)/P)\frac{dr\,dq}{\log r\log q}.
$$
We claim for each fixed $A>0$
$$
 \sum_{\substack{j\le P^\theta\\(j,N)=1}}|\mathcal A_j-X_j|
                     \ll_A P L^{-A}.                                \tag{3}
$$

As in [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), expand in characters of conductor $h\mid j$, writing $j=he$. Keep $e$ fixed and $h\asymp H$. All three sequences include the restriction $(n,eN)=1$. Write $F_R,F_Q,F_B$ for their polynomials with terms $\chi(n)n^{it}$ divided by the respective lengths, for the inducing primitive character $\chi$. In particular the coefficients apart from the character are common to the conductor block. The product of lengths is $N$.

The Mellin kernel is $\ll_j T_0^{-1}(1+|t|/T_0)^{-j}$ for each fixed derivative order $j$. Truncate at $T_0P^\xi$ with $0<\xi<.001$ arbitrarily small, at negligible cost. Use a central interval and successive dyadic rings, bounding each by the integral through its outer endpoint $T$, $T_0\le T\le T_0 P^\xi$. Write $Z=T/T_0$. Let $\int_*$ denote integration on $|t|\le T$ summed over the primitive characters in this block, omitting $\chi=1,\ |t|\le L$. It suffices to prove
$$
             H^{-1}\int_* |F_R F_Q F_B|\ll_A Z^{O(1)} L^{-A}.       \tag{4}
$$
Indeed $1/\varphi(he)\ll L/(He)$, and the kernel absorbs fixed powers of $Z$ by taking the derivative order large. The sums over dyads and over $1/e$ cost powers of $L$.

In the omitted principal interval replace both prime sums by their integrals using the prime number theorem with partial summation, saving arbitrary logarithms there. Discarding primes dividing $eN$ costs $O(1/R+1/Q)$ in the normalized product since their number in the blocks is bounded. Extend the continuous integrals to the full Mellin line by rapid decay of the smooth prime weights. Mellin inversion gives precisely $X_j$. The $b$ sum stays discrete even in this main term.

## 3. Polynomial estimates

Put $D=H^2 T$. For a single block $Y$ and fixed positive integer $k$ the hybrid large sieve gives
$$
        \int_* |F_Y|^{2k}\ll L^{O_k(1)}(1+D/Y^k).                   \tag{5}
$$
This follows by applying the mean square to the $k$th power, since its coefficients before normalization are bounded by a fixed multiple of $\tau_k(n)$. Their squares sum to $O_k(Y^k L^{O_k(1)})$. The same reasoning applies to products of blocks.

For $H\le L^C$ with any fixed $C$, the prime blocks satisfy for all $A$
$$
 \sup_* |F_Y|+\int_* |F_Y|^4\ll_{A,C} L^{-A}
               \qquad (Y=Q,R) .                                    \tag{6}
$$
This is the prime fourth moment note, including its supremum estimate. The range here is within $P^{.69}$. We also use
$$
                  \int_*|F_Q|^2\ll_{A,C}L^{-A}
                     \qquad(v\ge .82,\ H\le L^C).                   \tag{7}
$$
For completeness use the smoothed explicit formula of §1 there. Prime powers cost $O(TL^2/Q)$ per character in this square integral. The pole outside the omitted principal interval is negligible by smooth decay. Cauchy with weights $(1+|\gamma+t|)^{-3}$ and the unit interval zero count bound the integrated zero contribution up to logarithms by
$$
               \sum_{\rho=\beta+i\gamma,\ |\gamma|\le2T}
                               Q^{-2(1-\beta)} .
$$
The tail is negligible by smooth decay. Zeros with $\beta<1/2$ cost $O(TL/Q)$. For the others use the density bound (2.2.6) of Wolke, with exponent $2.401(1-\beta)$ on the conductor times height. On grouping by $j=\lfloor(1-\beta)L\rfloor$ the resulting sum is bounded up to logarithms by $\sum_j\exp(-.004j)$ since $2.401\cdot.681<1.64-.004$. By the zero-free input of the prime fourth moment note, including Siegel's theorem, $j\ge E\log L-1$ for every fixed $E$ when $P$ is large enough. This proves (7).

We need one large-values estimate only for $P^{.17}\le Y\le T_0$ up to fixed factors, with $Y/H^2\gg P^{.10}$. If a joint level set of measure $\mu$ in the measure of $\int_*$ has $|F_Y|\asymp V$ with lower endpoint $V$, then
$$
        \mu\ll L^{O(1)}(V^{-2}+D Y^{-2} V^{-6}).                    \tag{8}
$$
Indeed for $V^4\le C_0L^8/Y$ this follows from (5). Otherwise split the ordinates into intervals of length $T'=V^4Y^2/(4H^2 L^8)$. Use this parameter even if the last interval is shorter. Apply Huxley's (2.15) with conductor bound $2H$, common divisor one, and $D'=4H^2 T'$ larger than the dyadic length, taking $C_0$ sufficiently large. Here $T'\gg Y/H^2\gg1$. For $J$ values separated by at least one per character in such an interval the estimate gives
$$
         JVY\ll \sqrt{J}\,Y\log\log D'+J\sqrt Y\,(D')^{1/4}\log D'.
$$
The last term is absorbed for large $P$. Thus $J\ll L^2 V^{-2}$. Integrating over shifted unit grids and summing $O(1+T/T')$ intervals gives (8). Fixed multiples of the block length are harmless, or one may subdivide into dyads first.

## 4. Proof of the integral estimate

In arguments by level sets, discard values below $P^{-5}$ of any one factor at negligible cost, since all factors are bounded and the total measure is $O(D)$. There are $O(L^3)$ joint dyadic bins. Say the first or second term in (8) is larger according to the two expressions on its right.

We record an estimate for the two shorter blocks when $u\le\tau$, $x<\tau/2$ and $v<.82$. Here $x\ge1-v>.18$. For $H\le L^C$ we have on each bin
$$
 \mu V_R^2 V_B^2\ll_{A,C} Z L^{-A}.                     \tag{9}
$$
If the first term in (8) is larger for $R$, the estimate up to logarithms is $V_B^2$. At logarithmic conductors, this suffices for $V_B\le L^{-E}$ with $E$ large. For $V_B>L^{-E}$, (5) with a sufficiently large fixed power of $F_B$ gives $\mu\ll L^{O_E(1)}$, and the prime supremum in (6) supplies arbitrary savings. If the second term is larger for $R$, combine (8) for $R$, (5) with $k=1$ for $R$, and (5) with $k=2$ for $B$, with weights $1/4,1/4,1/2$. This gives
$$
 \mu V_R^2 V_B^2\ll L^{O(1)}
        \frac{D}{R^{3/4}B}=L^{O(1)} Z H^2 P^{v+u/4-1}.
$$
Here $v+u/4\le .99$. This proves (9), also with the roles of the two primes interchanged when the omitted prime has exponent at most $\tau$.

### The range $v>\tau$

For $H>L^C$, use Cauchy between $Q$ and $RB$ and apply (5). The left side of (4) is at most a fixed logarithmic factor times
$$
                  H^{-1}+\sqrt{T/Q}+\sqrt{T/(RB)}+HT/\sqrt N .
$$
The two middle terms save a power up to factors of $Z$ since $\tau<v<1$ with slack. The last saves a power up to $Z$ by $\theta<1-K/2$. Choose $C$ large enough for the first term.

For smaller conductors the following cases suffice.

- If $u\ge\tau$, choose a fixed $k$ so large that $B^k\ge P$ and use Hölder with exponents $p,p,2k$, $2/p+1/(2k)=1$. The $2k$ moment of $B$ is bounded by a logarithmic power. For each prime the second moment is $O(Z L^{O(1)})$, and interpolation with the supremum in (6) saves any logarithm in the $p$ moment.
- If $v\ge .82$, combine (7) with the second moment of $RB$, using $K-v\ge\tau$.
- In the remaining case $u<\tau$ and $v<.82$, use the second moment of $Q$. For the other two factors use their fourth moments when $x\ge\tau/2$, with arbitrary savings from (6). When $x<\tau/2$ use (9) and sum over the bins.

### The range $v\le\tau$

Here $x\ge2-K\ge .32$ and all lengths are at most $T_0$ up to fixed factors. The first level inside the maximum is at most $.056$ by $x\ge 2-K$. The second is at most $.105$ since $s\ge1$. Thus $H\le P^{.105}$ and $Y/H^2\gg P^{.11}$ on all three factors. If the second terms in (8) are the larger ones for all three factors, use (8) to the power $1/6$ for $B$. For each prime use (8) to the power $1/24$ and (5) with $k=1$ to the power $3/8$. These five powers add to one and give exponent one for each inverse value. This puts the largest share of the length savings on the two primes. The resulting estimate is
$$
            H^{-1}\mu V_Q V_R V_B
              \ll L^{O(1)}D/(H(RQ)^{11/24} B^{1/3})
              =L^{O(1)} Z H P^{13K/24+x/8-1} .
$$
This suffices up to the first level inside the maximum.

There is a second option in the same case. Use (5) at $k=1$ to power $1/2$ for $Q$, (8) and (5) at $k=1$ each to power $1/8$ for $R$, and (5) at $k=2$ to power $1/4$ for $B$. This gives up to logarithms
$$
 \frac{D^{3/4}(1+D/B^2)^{1/4}}{H Q^{1/2}R^{3/8}}
 \ll Z\left(H^{1/2}P^{3\tau/4-v/2-3u/8}
             + H P^{K/2-1+u/8}\right).
$$
The corresponding level is $\min(3/2-K/2-x-u/4,1-K/2-u/8)$. Use $u\le s/2$ up to dyadic errors. Taking the better option gives $\Lambda(K,x)$ with fixed slack as required.

Otherwise one factor has $\mu^{1/2} V_Y\ll L^{O(1)}$. For $H>L^C$ the product of the two remaining blocks has length at least a constant times $P$ since every individual length is at most $T_0$. Also $D\ll P^{.891}$. Its second moment is therefore bounded up to logarithms by (5), and division by $H$ suffices. For $H\le L^C$ we need logarithmic savings on the other two factors. If they include $B$ with $x<\tau/2$, use (9). Otherwise use both fourth moments. There is at least one prime, giving arbitrary savings by (6), and $B^2\gg T_0$ if the cofactor is among these two. This proves (4). The logarithmic losses in the large-conductor estimates are independent of $C$.

The arguments tolerate fixed factors in the length inequalities. In a dyad straddling $u=\tau$ or $x=\tau/2$ one can use the case with the larger length up to such factors. This completes (3).

## 5. The common sieve square

Choose $z=P^{\theta/2}$. Sift $i=N-brq$ by the primes not dividing $N$, with the common Selberg square for the local model of independent divisibility events of probabilities $1/(p-1)$. Use the square of §1 of the small-part note with its parameter $d=1$. It is nonnegative, equals one on primes above $z$ and has model expectation
$$
       G(z)^{-1},\qquad G(z)=
       \sum_{j<z,\ (j,N)=1}\mu^2(j)\prod_{p\mid j}\frac1{p-2}
          \ge (1-o(1))\frac{\log z}{\mathfrak S(N)} .
$$
Here the lower bound is (3) of that note. Each small prime index and each index dividing $N$ costs boundedly many representations across the original lists, so they cost $o(M)$ altogether.

For each $b$, the density in $X_j$ for a squarefree modulus is $\mathbf1_{(b,j)=1}/\varphi(j)$. This is exactly the independent model conditioned on avoiding all sieving primes dividing $b$. By nonnegativity the conditional expectation of the square is at most
$$
          G(z)^{-1}\prod_{p\mid b}\frac{p-1}{p-2}
             \le (1+o(1))\,\frac{\mathfrak S(Nb)}{\log z}.
$$
The coefficient at modulus $j$ after expansion is at most $\tau_3(j)$ in absolute value. The cost of this weight in (3) is absorbed by Cauchy, since $\mathcal A_j+X_j\ll L^{O(1)}P/j$. For $\mathcal A_j$ count integers in the window in one residue class, using bounded multiplicity of the two large prime factors. For $X_j$ integrate one variable in the window and use $j/\varphi(j)\ll L$.

It remains to evaluate the continuous main terms. For fixed $b$ change the $q$ variable to $i=N-brq$, then put $r=P^u$. The resulting measure is
$$
     \frac{P}{bL}\left(\int w+o(1)\right)\frac{du}{u(K-x_b-u)}
$$
with the prime cutoffs evaluated at $r=P^u$, $q=N/(br)$, uniformly after summing the smooth partition. Indeed the relative change in $q$ is $O(P/N)$ in the window. Multiplying by the bound on the square gives the density in (1) at level $\theta$ with the window majorant.

To pass to the domain in (1), take upper step approximations to $c$ on fixed small rectangles and cover by smooth dyadic partitions. In the interior the diagonal costs a strip of arbitrarily small limiting area by the same estimate on overlapping blocks, allowing both orders there. The layers near $u=1/2$ and $v=\tau$ cost $O(\delta)M+o(M)$ for thickness $\delta$ by Brun–Titchmarsh in the indicated prime modulus and the bounded number of partners. Primes dividing $N$ give only exceptional indices. At $v=1$ use the terminal estimate for single primes, with a bounded number of partners. These bounds hold before restriction by $\alpha_b$. Boundary costs in the integral tend to zero by the harmonic estimate for $\nu_b$. One may first take any convergent subsequence of $K$ to work with fixed interior rectangles and then exhaust the two regions. Let $\theta$ approach the appropriate limiting level and $\int w$ decrease to one. The lower level is at least $.027$, so the limiting densities stay bounded.

The conclusion is the upper estimate after summation against every $\alpha_b\in[0,1]$, uniformly in that choice. Taking the indicator of positivity of the summand inside (1) proves the assertion.

## 6. A common shift with many disjoint realizations

Assume restricted support, meaning that for every odd prime $i\le P$ all prime divisors of $N-i$ are at most $P$. Let $C$ be the [internally deficient family](chatgpt-2026-12-19-paired-rows.md) used in the consecutive test. Write $\rho=\varphi(N)/N$. We claim that, for all sufficiently large $P$, there is **one even integer**
$$
             0<h<36\rho L^2
$$
and more than $P^{.067}$ distinct cofactors $P^{.0671}<b\le P^{.499}$ such that for **each** of these $b$ there are more than $P^{.432}$ starts $m$ with
$$
 \begin{aligned}
          m&=rq, & m+h&=r'q',\\
          i&=N-bm\in C, & i'&=N-b(m+h)\in C .
 \end{aligned}                                                     \tag{10}
$$
All six primes per realization can be made distinct across the entire selection. The products are consecutive in their respective $C$ lists. Each pair of rows has gcd exactly $b$. The prime-index gap is $bh$, so only the quotient gap is common.

### A. Removing the first part of the cofactor interval

Write $a=.954$, $y=.499$, $R_0=K-a$, $v_b=R_0-x_b$, $J(t)=R_0t-t^2/2$, and $t=.0671$. Use the signed calculation for (2) of [medium charge](chatgpt-2026-12-19-medium-charge.md) with its triple remainder alone and loss $.000135$. Denote the resulting lower bound on the retained first moment, before subtracting the span penalty and before vanishing errors, by $B_0(K)$. The proof actually bounds below the sum of the **capped** scores
$$
       c_0(u,v)=\min(u,a)+\min(v,a)-a
$$
on listed rows in $C$, in units $M$. Indeed the upper replacement by $K-a-x_b$ is made only after bounding the excluded rows. On a listed row $u+v=K-x_b+o(1)$ and $u<a$, so $c_0$ equals $v_b-(v-a)_++o(1)$.

For $x\le t$, $s=K-x>1.5$ and the full segment $a\le v\le1$ is admissible in the integral. On this segment $v(s-v)\le s-a$. By (1) with $c=c_0$, the capped score on the small cofactors divided by $M$ is at most
$$
 U(K,t)+o(1),\quad
 U(K,t)=\int_{.00001}^t\frac{2}{1-K/2}
     \left[(K-a-x)g(K-x)-\frac{(1-a)^2}{2(K-a-x)}\right]dx .
$$
Use $v_b$ as an upper bound on the remaining capped scores. The span of the list at $b$ is at most $P/b$, so the argument of §2 of consecutive gaps now costs the span penalty only on $x_b>t$. Thus
$$
 G_{36}^{x_b>t}(C)\ge B_0(K)-J(y)/36+J(t)/36-U(K,t)-o(1)
                        >.00035 .                                   \tag{11}
$$
This is a strict exclusion of concentration on the smaller cofactors.

The checker uses the chord lower bound for $B_0(K)-J(y)/\sigma$ from the concavity in [triple charge](chatgpt-2026-12-19-triple-charge.md). It subdivides $K$ into intervals of width $1/12000$ and $x$ into intervals of width $1/10000$. It enlarges the positive integral to start at zero, bounding $K-a-x$ and the reciprocal level from above, and $g$ at the smallest argument on each cell. For the subtracted integral it uses the smallest reciprocal level and largest $s-a$ on each height interval and length $t-.00001$.

For another consequence let $m_\sigma$ count all positive consecutive edges in the $C$ lists. Charging their starts, (1) gives for $0<z\le t$
$$
 G_\sigma(C)\le (R_0-z)m_\sigma/M+
       \int_{.00001}^z (z-x)\frac{2g(K-x)}{1-K/2}\,dx+o(1).
$$
With $z=.057$ at $\sigma=8$ and $z=.066$ at $\sigma=36$, alternating edges on each path gives matchings of sizes greater than $.0925M$ and $.1099M$, respectively, by the same checker.

### B. How much cofactor mass is necessary?

For any set of cofactors $E$ put $\nu(E)=\sum_{b\in E}\nu_b$. By (1) and positivity, the contribution from $E$ to $G_{36}(C)$ is bounded by
$$
           \sum_{b\in E}\nu_b f_K(x_b)+o(1),\qquad
           f_K(x)=(K-a-x)D_1(K,x).
$$
Uniformly on the band,
$$
    f_K(x)<4.262,\qquad
    \int_{.00001}^{.499}(f_K(x)-3.45)_+\,dx<.01214.                \tag{12}
$$
For $x\le .32$ use (2) and the maximum of $(s-a)g(s)$ at $s=1.5$. Below that point both factors in $(1-a/s)\log(2s-1)$ increase. Above it use $a[-\log(s-1)]< s(s-a)/(s-1)$ for the derivative. For $.32<x\le .499$ we have $s<1.5$ and the reciprocal prime measure of the part $v\le K-1$ is $s^{-1}(\log((K-1)/(1-x)))_+$. Therefore
$$
 f_K(x)=\frac{s-a}{s}\left[
       \frac{2\log(2s-1)}{1-K/2}
       +\left(\frac2{\Lambda(K,x)}-\frac2{1-K/2}\right)
          \left(\log\frac{K-1}{1-x}\right)_+\right].
$$
For an upper bound use $K=1.68$ everywhere. The coefficient difference increases on the active pieces because the absolute slopes of the shorter levels in $K$ are at least $1/2$, and their values are smaller than $1-K/2$. This remains true on $.32\le x\le .499$ throughout the band, including when the positive part vanishes. The checker uses cells of width $1/10000$, upper bounds for both logarithms and lower bounds for the shorter level using the largest $x$ and largest $s$ in the cell separately.

In particular the set of cofactors carrying a positive consecutive edge in $C$ must have $\nu$-mass greater than $.04024$, since the sum is at most $3.45\nu(E)+.01214+o(1)$ while the necessary lower bound exceeds $.151$. The harmonic mean estimate applies to the excess function since it is continuous in $x,K$ with the boundary value taken from either side.

### C. Selecting one shift and making every prime distinct

Discard edges touching an index at most $P^{.999998}$. Each index meets at most two consecutive edges and occurs in at most one list, so this costs $o(1)$ in (11). The remaining index primes exceed every quotient prime in $C$ by its construction.

On $x_b>t$ retain the cofactors for which the remaining contribution to $G_{36}$ is at least $.0001\nu_b$. Since $\sum_b\nu_b\le .499+o(1)$, (11) and (12) imply that the retained set has $\nu$-mass greater than $.00007$. Each such $b$ has $\gg \nu_b M\gg P/(bL^2)$ positive edges, using the absolute lower bound on the singular factor. The gaps are even, and $\rho\le1/2$, so there are at most $9L^2$ possibilities. Choose a most frequent gap at each retained $b$. One common gap $h$ is chosen on a set of $\nu$-mass greater than $.000007/L^2$, with $\gg P/(bL^4)$ starts at every cofactor in that set.

By $\mathfrak S(Nb)\ll1+\log L$ and $b>P^{.0671}$ this gives more than $\lceil P^{.067}\rceil+1$ cofactors for large $P$. Keep $\lfloor P^{.067}\rfloor+1$ of them. At each one select $\lfloor P^{.432}\rfloor+1$ starts successively. Within one realization the four quotient primes are distinct since a shared prime would divide $h<\sqrt P$. For a given cofactor $b$ a previously used quotient prime $p$ excludes at most
$$
               2(1+P/(bp))\ll \sqrt P/b
$$
starts, by the length of the interval for $m$ and $b\le P^{.499}$. At every stage there are $O(P^{.499})$ used primes in total. Thus at most $O(P^{.999}/b)=o(P/(bL^4))$ starts are unavailable. The greedy selection succeeds. No two chosen edges can share an index since the list and the quotient product of a listed row are unique, and reuse of that product would repeat a prime. This proves (10).

These conclusions apply to a hypothetical height satisfying restricted support. They do not rule out the simultaneous configurations (10) at an exceptional height.


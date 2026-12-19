# Cancellation in part of V at an individual height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base** 9f4985354bc16a8e86d27d9203a4abeb91b674ea on the review branch
- **Task** Issue #1, Williamson, Wall II
- **Status** Analytic proposal for independent review. The contribution of the remaining indices and larger moduli is unresolved.
- **Checks** [Power margins, integrals, CRT phases and finite identities](../../scripts/v_bilinear_20261219.py)

## 1. Results

Take $P^{5/3}\le N=P^K\le P^2$ even, $L=\log P$, $M=P/L$, $t_x=\log x/L$, $\tau=10^{-5}$. Work at this one height. For a prime interval $\mathcal J\subseteq(\sqrt P,P^{1-\tau}]$ define
$$
 E_{\mathcal J}(i)=\sum_{q\in\mathcal J}t_q
       \left(\mathbf1_{q\mid N-i}-\frac1q\right).
$$
The letters $p,q$ in sums over moduli always denote primes. As in [the fixed-height calculation](chatgpt-2026-12-19-fixed-t2-bounds.md) §3, let
$$
 \beta=\max((11-4K)/18,(46-16K)/82),\quad U=P^\beta,\quad Y=P/U,
 \qquad C_0(i)=\sum_{d\mid i,\ d\le U}\mu(d).
$$
Write $P^-(i),P^+(i)$ for the least and greatest prime factors with $P^-(1)=\infty,P^+(1)=1$, and put
$$
 V_{\mathcal J}=-\frac1M\sum_{\substack{i\le P\\P^+(i)\le Y}} C_0(i) E_{\mathcal J}(i).
$$
The full interval gives $V$. The alternative $\beta=.166$ works as well.

**Power saving on a portion of the original signed sum.** In either line of the table, uniformly over intervals $\mathcal J\subseteq(\sqrt P,P^{1/2+\sigma}]$, we obtain
$$
 \boxed{\displaystyle
 \left|\sum_{\substack{i\le P,\ P^+(i)\le Y\\P^-(i)\le P^z}}
               C_0(i)E_{\mathcal J}(i)\right|\ll P^{1-1/200000}.}       \tag{1}
$$

| Height | $\sigma$ | $z$ | Upper exponent $A$ for a short variable | Differences $k$ | Shift exponent $j$ |
|---|---:|---:|---:|---:|---:|
| $5/3\le K\le1.68$ | .001 | .00120 | .00125 | 3 | .115 |
| $5/3\le K\le2$ | .0003 | .00045 | .00050 | 4 | .08 |

In particular the term removed from $V_{\mathcal J}$ is $o(1)$. This does not remove the prime discrepancy on that modulus interval. For example, (5) below identifies the remaining discrepancy with one on composites all of whose prime factors exceed $P^z$. The proof of (1) in §§2–5 is independent of the distribution estimates in the other notes.

**The larger moduli.** Write $V_{>b}$ for $\mathcal J=(P^b,P^{1-\tau}]$, and $V_{\le b}=V-V_{>b}$. Keep the witness counts $A_1,A_2$ of the fixed-height calculation, with each factor of the index above $P^{.1}$. A witness means that $N-i$ has a prime factor above $P$, with $i$ squarefree and coprime to $N$. Let $W_1$ be the sum of $\log_P P^+(N-i)/M$ over the prime witnesses. On the analytic inputs in §6, uniformly for sufficiently large $P$,
$$
 \begin{aligned}
 V_{\le .7}&<.65150+.51(K-5/3),\\
 V_{>2/3}+W_1&>.1495+.49(K-5/3),\\
 V_{>.7}+W_1&>.015+.49(K-5/3).
 \end{aligned}                                                     \tag{2}
$$
Thus $V_{>2/3}\le .12$ would imply $125 A_1>A_2$ and $V_{>.7}\le .01$ would imply $750 A_1>A_2$. Neither upper bound is proved. The same integration gives more than $.0004M$ prime indices $i\le P$ with
$$
                     P^+(N-i)>P^{.758+.112(K-5/3)} .                \tag{3}
$$
The exponent is still below one. The comparisons (2)–(3) are separate from (1).

## 2. A bilinear estimate and the crossing argument

Use $\eta=.00005$ and $\xi=.00001$ in both lines, so $z=A-\eta$. The proof below gives, for any two sequences bounded by $P^{o(1)}$,
$$
 \sum_{P^\eta<s\le P^A}a_s\sum_{m\le P/s}b_m E_{\mathcal J}(sm)
                 \ll P^{1-\xi/2}.                                \tag{4}
$$
The primality and weight on the moduli in $E_{\mathcal J}$ matter. No condition of distribution in progressions is imposed on the two sequences.

We first show how (4) suffices. More generally for $D\le P^{.49}$, $|\gamma_d|\le P^{o(1)}$ and $Z=P^z$,
$$
 \sum_{\substack{i\le P\\P^-(i)>Z}} E_{\mathcal J}(i)
              \sum_{\substack{d\mid i\\d\le D}}\gamma_d
                     \ll P^{1-\xi/2}.                             \tag{5}
$$
Indeed retain only $d$ with $P^-(d)>Z$ and write $i=dn$. Expand $\mathbf1_{P^-(n)>Z}$ by inclusion-exclusion, stopping at $T=P^\eta$. Its exact expression is
$$
 \sum_{\substack{e\mid n\\e\le T,\ P^+(e)\le Z}}\mu(e)
   +\sum_{\substack{s\mid n,\ T<s\le TZ,\ P^+(s)\le Z\\
          s/P^-(s)\le T,\ P^-(n/s)\ge P^-(s)}}\mu(s).
$$
To see this, list the primes of a squarefree divisor in descending order. At the first partial product $s>T$, all choices among the smaller primes cancel unless there is no smaller prime in $n/s$. The weak inequality allows a repeated last prime.

The first sum costs $\ll P^{o(1)}DT P^{1/2+\sigma}$, since $de<q$ and counting one residue class for the remaining multiple has error at most one. In the second sum set $m=i/s$. The condition on $n/s$ is exactly $P^-(m)\ge P^-(s)$ since $P^-(d)>Z$. The coefficient of $m$ is now $\sum_{d\mid m,\ d\le D,\ P^-(d)>Z}\gamma_d$, bounded by $P^{o(1)}$. The comparison of least primes separates at logarithmic cost, as described below, so (4) applies. In using (4) we have slack in the exponent before absorbing logarithms.

The same elementary progression estimate works for the unrestricted sum in (5) without any roughness condition. Subtract (5) from it for $\gamma_d=\mu(d),D=U$. For $P^+(i)>Y$ write $i=pl$ with $p>Y$ and $l<U<p$. Then $C_0(i)=\mathbf1_{l=1}$, zero if $P^-(i)\le Z$. This proves (1). With $D=1,\gamma_1=1$ in (5), the prime contribution to $E_{\mathcal J}$ equals the negative of the composite contribution on $P^-(i)>Z$ up to $O(P^{1-\xi/2})$. It also equals $M V_{\mathcal J}$ up to this error, by the unrestricted estimate and the same cancellation at $p>Y$.

**Separation convention.** Any comparison $f(s)\le g(m)$ of two real-valued functions on finite integer intervals of size $P^{O(1)}$ separates as a sum of products of coefficients bounded by one, with the sum of absolute multipliers $O(\log P)$. Rank the union of values, giving ties the same rank. For $B$ ranks expand the indicator of differences in $[0,B-1]$ on the cyclic group of order $2B+1$. Its normalized Fourier coefficients have the required sum by the geometric series bound. This also handles strict inequalities, product cutoffs and variable interval endpoints.

## 3. Dispersion for a short variable

To prove (4), partition into dyads $s\asymp S$, $m\asymp X$, $q\in J\subseteq[Q,2Q]$. Use $P^{1/2}\le Q\le P^{1/2+\sigma}$ and $P^\eta\ll S\le P^A$. Blocks with $SX<P^{1-\xi}$ cost $O(P^{1-\xi+o(1)})$ in total, since $E_{\mathcal J}$ is bounded. In fact $0<N-sm\le P^2$ even on the fixed enlargements of the relevant boxes, and there are at most four prime divisors above $\sqrt P$. Mertens bounds the reciprocal sum. Separate $sm\le P$ as in §2. We need only $P^{1-\xi}\le SX\le P$. Omit $q\mid N$ at cost $O(P^{o(1)}(SX/Q+S))$ by counting multiples in $m$ for each $s$, since there are $O(1)$ such primes and $s<q$.

Set
$$
 F(i)=\sum_{q\in J,\ q\nmid N}t_q(\mathbf1_{q\mid N-i}-1/q).
$$
Cauchy in $m$ bounds the square of the block by
$$
 X P^{o(1)}\sum_m W(m/X)\left|\sum_s a_s F(sm)\right|^2 ,
$$
where $W$ is a fixed nonnegative smooth majorant of $\mathbf1_{[1,2]}$ supported inside $(1/2,3)$. Divide by $(SX)^2$ in what follows. The terms $s=t$ in the square cost $O(P^{o(1)}/S)$ by the row bound **before expanding the primes**. For $s\ne t$ expand the two prime sums. The terms with the same prime are $O(P^{o(1)}/Q)$ after normalization. Indeed $ms\equiv mt\equiv N\bmod q$ is impossible, and the single congruences each cost $O(X/q+1)$ with an extra coefficient $1/q$.

For distinct primes $q,p$ the terms with just one congruence have only the zero mode up to arbitrary power savings by Poisson summation, since $X/Q$ is large by a fixed power. The zero modes cancel in the centered product. For the simultaneous congruences the nonzero part is
$$
 \frac{X}{pq}\sum_{0<|h|\le H}\widehat W(hX/(pq))
   e\left(hN\left(\frac{\overline{sp}}q+\frac{\overline{tq}}p\right)\right)
     + O(P^{-100}),\qquad H=P^\xi Q^2/X.                         \tag{6}
$$
Here $e(x)=\exp(2\pi\mathrm i x)$, the Fourier transform uses the minus sign, and inverses are taken modulo the displayed denominator. The tail bound follows from rapid decay. In particular
$$
 H\le P^{A+2\sigma+2\xi}.
$$
Reciprocity and the Chinese remainder theorem give exactly, modulo one,
$$
 hN\left(\frac{\overline{sp}}q+\frac{\overline{tq}}p\right)
 =\frac{B_p}{q}+\frac{D_p\bar q}{s}+\frac{A_p\bar q}{p},\qquad
 B_p=\frac{hN}{sp},\quad D_p=-hN\bar p\bmod s,\quad
 A_p=hN(\bar t-\bar s)\bmod p.                                 \tag{7}
$$
In particular $A_p\ne0\bmod p$ since $s\ne t$, $p\nmid N$ and $0<|h|<p$. For $K\le K_*$ with $K_*$ the cap in the chosen table line,
$$
 |B_p|/Q\ll P^{K-1+2\xi}\le Q^{2(K_*-1)+.001}.
$$

The estimate proved next, with $g=j/2^{k+1}$, is
$$
 \sum_{p\asymp Q,\ p\nmid N}\;\;
 \sup_{J_p\subseteq[Q,2Q]}
 \left|\sum_{\substack{q\in J_p\\q\ne p}}
 (\log q)\,e\left(B_p/q+D_p\bar q/s+A_p\bar q/p\right)\right|
           \ll Q^{2-g+o(1)}.                                     \tag{8}
$$
The supremum is over intervals. The omitted $q\mid N$ in (6) can be subtracted individually. The multiplier $(Q/q)\widehat W(hX/(pq))$ has uniformly bounded supremum and total variation, so (8) applies by partial summation. Counting the $s,t$ pairs trivially, the normalized off-diagonal in the square is $\ll P^{o(1)} H Q^{-g}$. The margins in the two cases are

| $K_*$ | $g/2$ | $A+2\sigma+2\xi$ | Difference |
|---|---:|---:|---:|
| 1.68 | .00359375 | .00327 | .00032375 |
| 2 | .00125 | .00112 | .00013 |

The savings on the diagonals are at least $P^{-\eta+o(1)}$. Taking square roots, summing dyads and restoring the shorter indices proves (4) with room for logarithms.

## 4. Removing the prime condition in (8) and taking differences

For each $p$ replace the primality weight by $\Lambda(q)$, with error $O(Q^{1/2}\log^2 Q)$ from proper prime powers, and require $(q,sp)=1$. Use Vaughan's identity at $R=Q^{1/4}$. In convolution notation it is
$$
 \Lambda=\Lambda_{\le R}+\mu_{\le R}*\log
   -\mu_{\le R}*\mathbf1*\Lambda_{\le R}
   +(\delta_1-\mu_{\le R}*\mathbf1)*\Lambda_{>R}.
$$
It follows by $\mathbf1*\Lambda=\log$. The first term is absent. Decompose $q=uv$ into dyadic boxes of sizes $U_0,V_0$ with $U_0V_0\asymp Q$. In the middle terms one variable $u$ is free, possibly weighted by $\log u$. The last term has both variables above $R$. All coefficients are divisor-bounded up to logarithms. We use the following two cases, allowing fixed factors in all length conditions.

- Type I has $V_0\le Q^{1/4}$, with $u$ free and $U_0\gg Q^{3/4}$. Fix $v$ and remove any logarithm by partial summation.
- Type II includes the other middle boxes and the last term. Interchange variables as needed so $U_0=Q^r$ with $1/2\le r\le3/4$ up to $O(1/\log Q)$. Separate the interval constraint on $uv$ as in §2. Its coefficients may depend on $p$, and only their uniform bounds are used after separation.

In Type II use Cauchy in $u$, removing its coefficient. Upon expansion in $v_1,v_2$ the phase in $u$ is
$$
 \frac{B_p}{u}(1/v_1-1/v_2)
  +\frac{D_p\bar u}{s}(\bar v_1-\bar v_2)
  +\frac{A_p\bar u}{p}(\bar v_1-\bar v_2).
$$
Here inverses are again taken in their own terms. Both $v_i$ are restricted to units modulo $sp$. The Type I phase is the corresponding expression with just $v_1=v$ and no subtraction. In each case keep the mask $(u,sp)=1$ and extend the interval sum by zero.

Take $k$ ordinary van der Corput differences in $u$, each with a step $s l_i$, $1\le l_i\le J_0=\lfloor Q^j\rfloor$. For a summand of modulus at most one on an interval of length $O(U_0)$ the normalized absolute sum raised to $2^k$ is bounded, up to a constant, by
$$
 J_0^{-1}+J_0^{-k}\sum_{\mathbf l}
       U_0^{-1}\left|\sum_u \Delta_{s l_1}\cdots\Delta_{s l_k}f(u)\right|,
 \qquad \Delta_b f(u)=f(u+b)\overline{f(u)} .                    \tag{9}
$$
Indeed average translates by $s,2s,\ldots,J_0s$ and use Cauchy. Their combined support has length $O(U_0)$ since $sJ_0=o(U_0)$. Iteration using Cauchy on the prior shifts gives (9).

The term modulo $s$ disappears on the first difference. The remaining mask requires $(u,s)=1$ and excludes the shifted poles modulo $p$. The phase modulo $p$ becomes a multiple of
$$
 R_{\mathbf l}(u)=\sum_{B\subseteq\{1,\ldots,k\}}
 (-1)^{k-|B|}\left(u+s\sum_{i\in B} l_i\right)^{-1}\pmod p .
$$
Since all shifts are positive and their sum is less than $p$, the pole at zero is simple and cannot cancel. The degree is bounded and each fiber off the poles has at most $2^k$ points in the field, by clearing denominators.

In the variable $x=u/U_0$ all fixed-order derivatives, including order zero, of the residual real phase are
$$
 \ll_\nu T_0,\qquad
 T_0=1+Q^{2(K_*-1)+.001+k(j+2A-r)},                           \tag{10}
$$
using the integral form of the differences of $1/u$, $s\le Q^{2A}$ and $|1/v_1-1/v_2|\ll1/V_0$. The same estimate holds with a single $v$. The derivative bounds hold on a fixed slightly enlarged positive interval containing the dyad.

## 5. The reciprocal energy bound

**Type I.** For $r\ge3/4$, (10) is bounded. Remove the smooth phase by partial summation. The remaining sum on any interval is $O(Q^{1/2+o(1)})$ by completion modulo $p$ and the Weil bound for rational functions with simple poles. More explicitly, expand $(u,s)=1$ by Möbius inversion. On multiples of $d\mid s$ replace $u$ by $du'$, an invertible change modulo $p$. The rational function times $A_p\bar v$ still has a nonzero simple pole at zero, even after adding a linear Fourier twist. Combine repeated poles and remove the bounded number of any additional forbidden residues. The complete sums are $O_k(\sqrt p)$ by the classical bound, in the form of [Maier and Rassias, Lemma 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8FCB735178F5389D7AB6385677B7711E/S0008439519000602a.pdf/cotangent-sums-related-to-the-riemann-hypothesis-for-various-shifts-of-the-argument.pdf#page=5). The incomplete interval costs a logarithm, since it has length $O(p)$, and $s$ has $Q^{o(1)}$ divisors. Thus the normalized cost after differencing is $O(Q^{-1/4+o(1)})$. Applying (9) gives a saving $Q^{-j/2^k+o(1)}$, stronger than needed.

**Type II.** For each fixed tuple of shifts define
$$
 r_p(d)=\#\{(v_1,v_2):v_i\asymp V_0,\quad
             \bar v_1-\bar v_2=d\bmod p\}.
$$
Both variables are below $p$. We have
$$
 \sum_{p\asymp Q}\sum_{d\bmod p}r_p(d)^2
      \ll Q^{o(1)}(Q V_0^2+V_0^4)\ll Q^{1+o(1)} V_0^2.          \tag{11}
$$
For a quadruple giving unequal rational differences of reciprocals, only $O(1)$ primes of size $Q$ can divide the nonzero numerator of size $O(V_0^3)$. Equal rational differences give $O(V_0^{2+o(1)})$ quadruples. The value zero gives $O(V_0^2)$, and for any fixed nonzero reduced value $a/b=1/v-1/w$, the identity $(av-b)(aw+b)=-b^2$ gives at most $Q^{o(1)}$ representations. This proves (11), using $V_0\ll Q^{1/2}$.

We give the residual real phase its full cost. Partition the $u$ interval into $O(T_0)$ consecutive intervals $B$ of length at most $O(U_0/T_0)$, common to all pairs $v_1,v_2$. In the two cases $T_0\ll Q^{.325+o(1)}=o(U_0)$. By (10) the total variation of the exponential of the real phase on each such interval is bounded. Define
$$
 Z_p(d)=\sum_B\sup_{B'\subseteq B}
     \left|\sum_{u\in B'}^{*}e_p(A_p d R_{\mathbf l}(u))\right|,
     \qquad e_p(x)=e(x/p),
$$
where the inner supremum is over intervals and the star enforces the shifted masks from §4. All sums involving $Z_p$ retain $p\nmid N$ as in (8), so $A_p$ is a unit. The masks are independent of $v_1,v_2$ and $d$. Partial summation bounds the absolute differenced sum for a pair by $O(Z_p(\bar v_1-\bar v_2))$.

For an interval $I$ inside one block, orthogonality gives
$$
 \sum_{d\bmod p}\left|\sum_{u\in I}^{*}e_p(A_p d R_{\mathbf l}(u))\right|^2
       \ll_k p\,\#I
$$
by the fiber bound of §4 and $U_0=o(p)$. Here $\#I$ counts integers. Decompose each subinterval of $B$ into at most two dyadic pieces per scale. Cauchy over the pieces, followed by summing over all dyadic pieces of $B$, costs $O(\log^2 Q)$ in this mean square, since the pieces are disjoint on each scale. Cauchy over the blocks now gives
$$
                 \sum_{d\bmod p} Z_p(d)^2
                    \ll Q^{o(1)}T_0 p U_0 .                     \tag{12}
$$
The cost of the real phase is consequently a square root of $T_0$ in the following estimate. From (11)–(12),
$$
 \frac{\sum_{p\asymp Q}\sum_{d\bmod p}r_p(d)Z_p(d)}
      {Q V_0^2 U_0}
 \ll Q^{o(1)}\sqrt{T_0/V_0}.
$$
Put $b(r)=2(K_*-1)+.001+k(j+2A-r)$. The exponent of saving is at least $(1-r-\max(0,b(r)))/2$ before vanishing losses. Its minimum on $[1/2,3/4]$ is at an endpoint by concavity. The minima are $.125$ and $.0875$ respectively, strictly above $j=.115,.08$.

For clarity, if $S_p$ denotes a Type II box after separation, Cauchy in $u$ gives, up to $Q^{o(1)}$,
$$
 \left|\frac{S_p}{U_0V_0}\right|^2\le
 \frac1{V_0^2}\sum_{v_1,v_2}\left|\frac1{U_0}\sum_u f_{p,v_1,v_2}(u)\right|.
$$
All bounds are independent of the separated coefficients, including when the original upper endpoints vary with $p$. Raise to $2^k$ using Hölder, apply (9), then average over $p$ with denominator $Q$. For each shift tuple the preceding mean bound applies. Thus the mean of $|S_p/(U_0V_0)|^{2^{k+1}}$ is at most $Q^{-j+o(1)}$. Another application of Hölder proves (8) with $g=j/2^{k+1}$. This completes the proof of (1).

## 6. A separate upper bound up to exponent .7

For (2)–(3) use §3 of [the fixed-height calculation](chatgpt-2026-12-19-fixed-t2-bounds.md), [factorable shift](chatgpt-2026-12-19-factorable-shift.md) §1 and [combined levels](chatgpt-2026-12-19-combined-levels.md) §2. These are analytic proposals on the review branch. In particular for any of the fixed cuts $b$ under consideration, the earlier absolute estimate with the prime interval restricted before Cauchy gives
$$
 V_{\le b}=\frac1M\sum_{i\le P,\ i\ {\rm prime}} E_{(\sqrt P,P^b]}(i)+o(1),
 \qquad V+W_1\ge K-1-11\tau-o(1).
$$
The first equality for $b=.7,2/3$ also follows by elementary progression counting, since $b+\beta<1$. The second uses the small-prime calculation and the upper bound $12\tau+o(1)$ for the omitted terminal mass. With $\beta=.166$ it needs only the basic absolute level of the earlier argument.

Write $S_K(b)$ for the integral from $1/2$ to $b$ of the following upper bounds on the density of uncentered log mass over prime indices. Then
$$
 V_{\le b}\le S_K(b)-(b-1/2)+o(1).
$$
As in §2 of factorable shift, a modulus dividing $N$ has at most one prime index, negligible in total. Use the prime number theorem and partial summation for the pointwise progression bounds. For the dyadic bounds apply the estimate on complete dyads, with endpoint dyads negligible by Brun–Titchmarsh. One can trim the fixed transition points, then let the trimming widths tend to zero.

On $[.5,.6]$ take Iwaniec's $8/(6-7t)$ except for the following substitutions from [Xi and Zheng, Theorem 1.2 and Table 1](https://arxiv.org/pdf/2404.01003#page=3) for prime moduli. The second line uses only exponents above $12/23$.

| Interval | Upper bound |
|---|---:|
| $[.5,.521]$ | $8/(5-5t)$ |
| $[.522,.524]$ | $32/(32-43t)$ |
| $[.525,.533]$ | $24/(16-17t)$ |
| $[.534,.538]$ | $48/(40-49t)$ |
| $[.539,.545]$ | $16/(11-12t)$ |
| $[.546,.571]$ | $32/(28-35t)$ |

On $[.6,t_0]$, $t_0=25/39$, take $28/(14-K-10t)$ by factorable shift. On $[t_0,b]$ take
$$
 \max\left(\frac{36}{18-2K-11t},\frac{44}{22-3K-12t}\right).
$$
Indeed this last maximum is $2/(f+g_-)$ with $f,g_-$ from (3) of combined levels, and its level is at most the available one. The last entry $(K-1)/24$ in the minimum for $g_-$ is redundant since $9K+36t>33$. The second fraction dominates up to $5K/13$, then the first. All three choices $b=2/3,.7,.758+.112(K-5/3)$ are below $17K/37$. All denominators are positive.

Each of the resulting costs $S_K(b)$ is convex in $K$. For the moving endpoint substitute $t=t_0+u(b-t_0)$ in the last integral. For every $0\le u\le1$ the maximum of the resulting positive reciprocal affine functions is nondecreasing and convex in $K$. Multiplication by the positive nondecreasing affine factor $b-t_0$ preserves convexity. The other integrals have fixed endpoints and convex integrands. Thus comparisons against an affine majorant need only the two height endpoints.

The checker integrates $c/(d-et)$ by $(c/e)\log((d-ea)/(d-eb))$ on $[a,b]$, enclosing each log by the series for $2\operatorname{arctanh}((x-1)/(x+1))$ with its positive tail bounded by a geometric progression. The lower enclosures below are rounded down to twelve decimals.

| Quantity | $K=5/3$ | $K=2$ |
|---|---:|---:|
| $K-1-11\tau-S_K(2/3)+1/6$ | .149595791923 | .457266529228 |
| $K-1-11\tau-S_K(.7)+.2$ | .015060161806 | .302524449807 |
| $K-1/2-S_K(.758+.112(K-5/3))$ | .000833564860 | .003955404079 |

For $S_K(.7)-.2$ the corresponding upper bounds are $.651497$ and $.697366$. The affine comparisons prove (2). The implications for $A_1,A_2$ follow by $W_1\le K A_1/M$, $A_2\le(\log 9+o(1))M$ and $\log9<2.2$. For (3), all prime indices together have normalized complement log mass $K+o(1)$. Primes up to the square root contribute $1/2+o(1)$ and higher powers cost $o(1)$ by §2 of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md). Each row has log mass at most $K\le2$, giving more than $.0004M$ rows as claimed.

**Scope.** The first estimate (1) uses arithmetic cancellation on its indicated portion of the sum. The other estimates exploit known or proposed upper profiles. In particular the proof of (1) gives no cancellation yet on $q>P^{.7}$. The numerical tests verify the exponents, constants and finite identities. They neither certify the analytic argument in a proof assistant nor imply pointwise exclusion in Wall II.

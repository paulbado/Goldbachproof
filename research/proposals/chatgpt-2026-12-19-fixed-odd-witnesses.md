# Two disjoint alternatives to a prime witness at a prescribed height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base** 8e12107121e2d15a5cc96af97e853b77b5285637 on the review branch
- **Task** Issue #1, Williamson, Wall II
- **Status** Proposed analytic proof for review. The two sufficient bounds in §4 are open.
- **Check** [Directed integer sums and finite divisor identities](../../scripts/fixed_odd_witnesses_20261219.py)

## 1. The fixed-height alternatives

Fix $P^{5/3}\le N=P^K\le P^2$, $N$ even, $L=\log P$, $M=P/L$, $t_x=\log x/L$. We do not average over $N$. Write
$$
 f(i)=\sum_{q>P,\ q\mid N-i,\ q\ {\rm prime}} t_q .
$$
This has at most one term and lies in $[0,K]$. A witness is an index $1<i\le P$ with $f(i)>0$. Count squarefree witnesses coprime to $N$. Let $A_1,A_2$ be the counts for primes and products of two primes, respectively, with every factor above $P^{.1}$, as in [the ratio note](chatgpt-2026-12-19-prime-semiprime-ratio.md). Let $A_3$ count products of **three distinct primes** with every factor above $P^{.072}$. The cutoff for triples is different. Write $W_j$ for the sum of $f(i)/M$ on the corresponding indices.

For all sufficiently large $P$, uniformly at each such $N$,
$$
 \boxed{\quad W_1+W_3>.09,\qquad A_1+A_3>.055M.\quad} \tag{1}
$$
The earlier [combined calculation](chatgpt-2026-12-19-combined-levels.md) proposes $A_1+A_2>.339 M$. Thus, **if $A_1=0$**, the two estimates require more than $.339M$ semiprimes and more than $.055M$ triples at the same height. No single index or large prime can count towards both requirements. Indeed $q>P$ cannot divide two complements with nonzero difference below $P$. The two nonempty families alone are compatible with $A_1=0$.

We also give two sufficient tests for $80 A_1>A_2$ or $1500 A_1>A_2$, respectively. Both tests use only products $dm$ of two unrestricted integers above explicit cutoffs and a Möbius coefficient on $d$. The inner variable $m$ runs over an interval with no factor restrictions. The first test does not require (1) or the earlier mixed bound.

## 2. Forcing an odd number of factors

Use the prime number theorem, Mertens, Bombieri–Vinogradov for primes and the multiplicative large sieve, as in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §2. For $x\ge1$ set $R_1(x)=1$ and, for $j\ge2$,
$$
 R_j(x)=\int_{j-1}^{x-1}R_{j-1}(v)\frac{dv}{v}\quad(x\ge j),\qquad
 R_j(x)=0\quad(x<j).
$$
At $z=.072=9/125$ the total number of prime or triple indices with all factors above $P^z$, before imposing the witness condition, is $(m_z+o(1))M$ where $m_z=1+R_3(1/z)$. This is the [rough-count recurrence](chatgpt-2026-12-19-large-factor-indices.md) obtained by expanding $\log i$ over its factors and summing over the marked prime by the prime number theorem. The change in the prime lower cutoff costs $O(P^{.1})$. Coprimality deletes $O_z(P^{1-z})$ indices since only boundedly many prime factors of $N$ exceed $P^z$. A repeated large factor deletes $O(P^{1-z})$ indices by summing $P/p^2$.

On this union the contribution of bases $q\le\sqrt P$ to the log mass of $N-i$, normalized by $M$, is $m_z/2+o(1)$. Here are details of the extension from pairs to triples. On a product box group one prime against the other two, at respective scales $Y,Z$. The coefficients are bounded since a product of two primes has at most two orders. On prime moduli $q\asymp Q$ between $P^\delta$ and $P^{1/2-\delta}$, multiplicative orthogonality and Cauchy with the large sieve bound the total nonprincipal error by
$$
 \ll Q^{-1}\sqrt{(Q^2+Y)(Q^2+Z)YZ}
 \ll Q\sqrt{YZ}+Y\sqrt Z+Z\sqrt Y+YZ/Q.
$$
This saves a power since $Y,Z\gg P^z$ and $YZ\ll P$. Ignore $q\mid N$ after coprimality deletion, made at total cost $o(M)$ in log mass. The reference mass from these $q$ is negligible by splitting the prime sum at $L^2$ and using $\sum_{q\mid N}\log q\le2L$. In the principal term the use of $1/(q-1)$ instead of $1/q$ and deletion of $q\mid i$ cost $o(M)$, since each index has at most three factors here and $q\ge P^\delta$.

Use multiplicative boxes of ratio $1+\eta$, dividing the ordered count by six and deleting repeats. Boxes crossing $i=P$ cost $O_z(\eta M)+o_\eta(M)$ by summing over two primes and applying the prime number theorem to the third. The box argument works also with any continuous bounded weight on the logarithms of the factors by uniform approximation, since the total row mass is at most two. The omitted endpoints of the $q$ range have mass $O_z(\delta M)+o(M)$ by the elementary upper sieve on rough integers in a class modulo $q\le\sqrt P$, and the higher powers cost $o(M)$, exactly as in §2 of semiprime indices. Send $\eta,\delta$ to zero. The prime indices use Bombieri–Vinogradov as there.

The total log mass on the union is $(K m_z+o(1))M$. Bound the mass for $\sqrt P<q\le P$ by enlarging the indices to **all** $P^z$-rough integers. The absolute level of §3 of semiprime indices gives, in units of $M$, at most
$$
 B(K)+o(1),\qquad
 B(K)=\int_{1/2}^1\frac{C(D/z)}{D}\,dt,\qquad
 D=\max(1-t,(5-K-2t)/6).
$$
For clarity, the original display there stopped at argument five. Here $1<D/z<7$ and the full expression needed is
$$
 C(s)=s e^{-\gamma}F_{\rm upper}(s)=2(1+R_3(s)+R_5(s)).
$$
Indeed the [classical linear sieve, Ford, Theorem LS and equations (6.1)](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf#page=2) has $s e^{-\gamma}F_{\rm upper}(s)=2$ through 3, and its derivative thereafter is $e^{-\gamma}f_{\rm lower}(s-1)$. The analogous lower function vanishes through 2 after multiplication by $s e^{-\gamma}$ and its derivative thereafter is $e^{-\gamma}F_{\rm upper}(s-1)$. Iterating gives the formula, with no $R_7$ before 7. The proof of the absolute remainder is unchanged since it allows arbitrary bounded divisor coefficients up to the level, approached from below. One may sift to $\min(z,(D-\eta)/3)$. The terminal dyads use the separate two-variable sieve of the same section. Freeze the levels at lower corners of their ranges on compact intervals and take a limit, first keeping $t$ away from 1, then shrinking the omitted strip. This yields
$$
 W_1+W_3\ge (K-1/2)m_z-B(K)-o(1). \tag{2}
$$


The checker takes 200 cells of width $1/600$ in $K$ and 3000 cells of width $1/6000$ in $t$. In each rectangle use the level at the upper right corner, admissible throughout, with the lower endpoint of $K$ in the positive term. For the $R_j$ use the mesh $1/36000$, enclosing the two factors of the integrand separately by monotonicity. Use upward rounding for $D/z$ in $C$. The lower enclosure of $m_z$ is $3.52414921215795$. The worst lower enclosure of the right side before the vanishing error is $.09239667332432$. Each lower enclosure exceeds $.055$ times the right endpoint of its height cell. Since $f\le K$ this proves (1).

## 3. Polynomial weights selecting exactly two or exactly three factors

Put $\ell(i)=t_i$, $\lambda(i)=\Lambda(i)/L$ with $\Lambda$ the von Mangoldt function. Write $*$ for Dirichlet convolution and juxtaposition for pointwise multiplication. Two identities will be useful,
$$
 \begin{aligned}
 G_2&=\mu*\ell^2=\ell\lambda+\lambda*\lambda,\\
 G_3&=3\ell G_2-2(\mu*\ell^3)=\ell^2\lambda-2\lambda*\lambda*\lambda .
 \end{aligned} \tag{3}
$$
Indeed $\mu*\ell=\lambda$, and $\ell(a*b)=(\ell a)*b+a*(\ell b)$. Since $\mu*\mathbf 1=\delta_1$ one has $\ell\mu=-\mu*\lambda$. Thus $\mu*\ell^{j+1}=\ell(\mu*\ell^j)+\lambda*(\mu*\ell^j)$, giving both formulas. On squarefree indices their exact values are

| Index | $G_2$ | $G_3$ |
|---|---:|---:|
| prime $p$ | $t_p^2$ | $t_p^3$ |
| $pr$ | $2t_pt_r$ | 0 |
| $prs$ | 0 | $-12t_pt_rt_s$ |
| four or more prime factors | 0 | 0 |

All prime factors in each product in the table are distinct. At powers and nonsquarefree products use (3) directly.

Write $J_2=\lambda*\lambda$ and $J_3=2\lambda*\lambda*\lambda$. Both have total mass $(1+o(1))M$ on $i\le P$. To check the normalizations, for $j=2,3$, sum one von Mangoldt factor last. The remaining $j-1$ variables give reciprocal logarithmic measure $du_1\cdots du_{j-1}$ on the simplex $\sum u_i\le1$ by Mertens with log weights. Its volume is $1/(j-1)!$, cancelled by the coefficient of $\lambda^{*j}$. The prime number theorem applies uniformly after trimming a strip of fixed small width at the edge. Chebyshev's upper bound and the same reciprocal sums control the strip. This argument shows that restricting any one variable to bases $\le P^\delta$ costs $O(\delta M)+o(M)$, using another variable for the last sum. Factors that are proper prime powers contribute $O(M/L)$ by the convergent sum $\sum_{p,a\ge2}(\log p)/p^a$ with $p$ prime and $a\ge2$. After the trimming, repetitions affect $O(P^{1-\delta})$ indices, and the row weights are bounded since $\sum_{d\mid i}\lambda(d)=t_i$. Both prime terms in (3) also have mass $(1+o(1))M$.

In particular §2 with bounded continuous weights, first removing small variables and then sending $\delta$ to zero, gives
$$
 \frac1M\sum_{i\le P} J_j(i)\sum_{q\le\sqrt P} v_q(N-i)t_q
       =\tfrac12+o(1),\qquad j=2,3, \tag{4}
$$
where $q$ is prime. Higher powers of bases above $\sqrt P$ cost $o(M)$ by the integer count in §2 of semiprime indices, since all these weights are bounded. Put $Z_j=M^{-1}\sum_{i\le P}J_j(i) f(i)$. In particular
$$
 Z_3\ge b W_3-o(1),\qquad b=12z^2(1-2z)>.053.
 \tag{5}
$$
To see this, the three logarithmic sizes lie above $z$. On $i>P^{1-\delta}$ their product is at least $z^2(1-\delta-2z)$ by minimizing the product at fixed sum. Deleting the shorter initial interval and letting $\delta$ decrease to zero proves (5).

## 4. Two sufficient comparisons on composite indices

Fix $\tau=10^{-5}$ and $c=1-\tau$. Define the centered sum over primes
$$
 E(i)=\sum_{\sqrt P<q\le P^c} t_q\left({\bf1}_{q\mid N-i}-\frac1q\right).
$$
Let $\chi$ be any fixed smooth function equal to zero on $(-\infty,1]$ and one on $[2,\infty)$, with values in $[0,1]$. For $j=2,3$ use
$$
 \begin{aligned}
 T_j&=\frac1M\sum_{P^{.166}<d\le P}\mu(d)
       \sum_{m\le P/d}\chi\left(\frac{\log m}{\sqrt L}\right)
            g_j(d,m) E(dm),\\
 g_2(d,m)&=t_m^2,\qquad
 g_3(d,m)= t_m^2(3t_{dm}-2t_m).
 \end{aligned} \tag{6}
$$
In particular $d>P^{.166}$ and $m>\exp(\sqrt L)$ whenever a term survives. No prime index enters (6). The only prime summation in that expression is over the intermediate moduli $q$.

**Sufficient conditions at the same $N$.** For all sufficiently large $P$,
$$
 \boxed{\begin{aligned}
 T_2\le .12 &\implies A_1>.0276 M \implies 80 A_1>A_2,\\
 T_3\le .001 &\implies A_1>.00165 M \implies 1500 A_1>A_2 .
 \end{aligned}} \tag{7}
$$
Neither upper bound on $T_j$ is proved here. Only one would be required. The two tests have different signs on the companion products in (3).

Indeed §5 proves $T_j=M^{-1}\sum_{i\le P}G_j(i)E(i)+o(1)$. On the prime part of either weight the contribution is at least
$$
 K-1/2-W_1-12\tau-(1/2-\tau)-o(1)=K-1-W_1-11\tau-o(1).
$$
Here the factors $t_p^2,t_p^3$ can be replaced by one at cost $o(1)$ by the PNT and bounded row mass. We used §2 for small factors. For the omitted interval $c<t_q\le1$ apply the rough upper sieve of §2 at level $1/6$ to the prime indices. The cost per unit of $t_q$ is $2/(1/6)=12$ since $(1/6)/z<3$. Apply this first through $1-\eta$, then use the separate $O(\eta)+o(1)$ terminal estimate and send $\eta$ to zero.

Since $J_2\ge0$, its centered contribution is at least $-(1/2-\tau)-o(1)$, with no need for (4). Since $J_3\ge0$, its centered contribution is at most $K-1+\tau-Z_3+o(1)$ by (4), dropping its terminal prime mass. Thus
$$
 \begin{aligned}
 T_2 &\ge K-3/2-10\tau-W_1-o(1),\\
 T_3 &\ge Z_3-W_1-12\tau-o(1)
       \ge .09 b-(1+b)W_1-12\tau-o(1).
 \end{aligned} \tag{8}
$$
By $W_1\le K A_1/M$, the first test gives the lower coefficient $(K-3/2-10\tau-.12)/K>.0276$. The second gives at least $(.09b-12\tau-.001)/(2(1+b))>.00165$ before the vanishing error. Finally $A_2\le(\log 9+o(1))M$ and $\log 9<2.2$. These are the strict margins in (7). In particular, a hypothetical $A_1=0$ forces both $T_2>.1665$ and $T_3>.0046$ once $P$ is sufficiently large.


## 5. Removing both ends of the divisor sum

Expansion of (3) gives (6) without the lower bound on $d$ and without $\chi$. We prove the claimed deletions in this order.

**Small divisors.** For smooth fixed $V$ supported inside $(0,1)$ first insert $V(i/P)$. Without $\chi$, the summations with $d\le P^{.166}$ are $o(M)$ by the absolute estimate in [the free-cofactor calculation](chatgpt-2026-12-19-free-cofactor-test.md) and [the proof for all multiples](chatgpt-2026-12-19-balanced-vaughan.md) §3. Here are the exact parameters. Expand $t_m=1-t_d+L^{-1}\log(dm/P)$, leaving bounded coefficients of $d$ and fixed smooth weights in $dm/P$. For a truncated dyad of primes $q\asymp P^t$, $1/2\le t\le c$, Poisson in $m$ has zero frequency cancelled by the reciprocal term, up to an arbitrarily small power error. In the notation of the two proofs, the zero determinant costs $P^{O(\xi)+o(1)}\sqrt{P P^t}$, and the other contribution squared and divided by $P^2$ costs
$$
 P^{3(.166)+t+(K-5)/2+O(\xi)+o(1)} .
$$
The latter main exponent is at most $-.00201$, and $K-t-2(.166)>0$. Take the Fourier slack $\xi$ sufficiently small compared with $\tau$. Logarithmically many dyads do not affect the power saving. This use of the estimate depends on the absolute completion in [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3, without any factorable extension.

To justify a sharp outer cutoff after truncating the divisor sum, use a smooth weight supported inside $(0,1)$ equal to one on $[2L^{-10},1-2L^{-10}]$. The transitions of width $L^{-10}$ cost only powers of $L$ in every fixed derivative, including after multiplication by $\log^j x$, absorbed by the power saving in the Poisson proof. Then the two endpoint intervals contain at most $O(P L^{-10}/d+1)$ multiples of each $d$. Since $E,g_j$ are bounded on the sum, their total cost over $d\le P^{.166}$ is $O(PL^{-9}+P^{.166})=o(M)$.

**Small free variables.** For $j=2,3$ put
$$
 R_j^*(i)=\sum_{dm=i}\mu(d)t_m^j(1-\chi(\log m/\sqrt L)).
$$
We claim
$$
 \sum_{i\le P}|R_j^*(i)|\ll P L^{-(j+1)/2}. \tag{9}
$$
The restriction to $d>P^{.166}$ then follows because $m\le\exp(2\sqrt L)$ and the portion with $d\le P^{.166}$ has $P^{.166+o(1)}$ pairs. The factor $t_i$ in $g_3$ is bounded. Thus (9) suffices, since $|E(i)|\ll1$.

Let $u=\mathrm{rad}(i)$ be the product of the distinct primes dividing $i$ and put $y=\exp(2\sqrt L)$. Extend $x^j(1-\chi(x))$ from $x\ge0$ to a smooth compactly supported $F_j$ on the real line by keeping $x^j$ near zero. With $d=u/e$,
$$
 R_j^*(i)=\mu(u)L^{-j/2}
   \sum_{\substack{e\mid u\\ p\mid e\Rightarrow p\le y}}\mu(e)
       F_j\left(\frac{\log((i/u)e)}{\sqrt L}\right).
$$
Fourier inversion separates the phase from $i/u$ at unit modulus. The sum over $e$ is then bounded in the integral by
$$
 g_t(i)=\prod_{p\mid i,\ p\le y}|1-p^{\mathrm i t/\sqrt L}|.
$$
This function is nonnegative and strongly multiplicative with $g_t(p^a)\le2$. For such a function,
$$
 \sum_{i\le P}g_t(i)
 \ll \frac P L\sum_{m\le P}\frac{g_t(m)}m
 \le \frac{C P}L \prod_{p\le P}\left(1+\frac{g_t(p)}{p-1}\right).
$$
Indeed expand $\log i$ over exact prime powers $p^a\parallel i$, using $\sum_{p^a\le X}2a\log p\ll X$ by Chebyshev, and bound $\log(P/i)$ by $P/i$ to complete $L$. For primes above $y$ the product costs $O(L/\log y)$. Below $y$, split at $y^{1/(1+|t|)}$. The contribution to $\sum_{p\le y}g_t(p)/p$ below the split is $O(1)$ by $g_t(p)\le |t|\log p/\sqrt L$. The rest is at most $2\log(1+|t|)+O(1)$ by Mertens, also if the split lies below 2. This gives the upper bound $O(P(1+|t|)^2/\sqrt L)$ on the mean sum. Integrate against $|\widehat F_j(t)|$, which decays faster than every power, to obtain (9).

## 6. What remains

The alternative (1) allows $A_1=0$ with both companion families large. Equations (6)–(8) isolate two one-sided sums on composite products at the very same height. The signs of those sums on the remaining divisor range do not follow from the absolute estimate through $P^{.166}$. The numerical checks certify the sieve constants and the divisor identities. They do not verify either requested upper bound or an effective starting point for $P$.

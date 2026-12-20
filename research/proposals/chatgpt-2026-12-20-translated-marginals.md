# A single exceptional height in a translation-covariant real model

**Wall II · 20 December 2026 · limitation of specified tests, proposed for review**

[Finite marginals](chatgpt-2026-12-20-finite-marginals.md) · [Conditional marginals](chatgpt-2026-12-19-conditional-marginals.md) · [Square-root windows](chatgpt-2026-12-20-square-root-windows.md) · [Rational checks](../../scripts/translated_marginals_20261220.py)

## What minimality gives

The definitions of [FirstFailure](../../Goldbach/WilliamsonMurIIExtensions.lean) and [FirstHeight](../../Goldbach/WilliamsonFirstHeight.lean) exclude bad families at every smaller odd prime rank and height at least six, and at every smaller height of the same rank, respectively. These are assertions about exact bad families. They do not exclude a large analytic deficit at another height. The theorem `firstHeight_shift` gives an earlier **successful** height. Its prime index translates into a composite index or an index beyond the cutoff at the bad height.

In fact, for fixed large prime $P$, with previous prime $p$, choose
$$
 N_0=3+kp,\qquad k=\min\{n\ge1:n\text{ odd},\ 3+np\ge P^{5/3}\}.
$$
Then $P^{5/3}\le N_0<P^{5/3}+2P$ and $3\le k<P$ for large $P$. The single row $3$ witnesses success for **every** smaller odd prime rank at $N_0$, since $p\mid N_0-3$. Its complement $kp$ is composite with every prime factor below $P$. This exact arithmetic observation only concerns one row of the proposed exceptional height.

We now construct nonnegative **real** weights on all integer heights $P^{5/3}\le N\le P^2$. The same function of the complement is used at every height. This proves that the combination of translation covariance, the stated divisor estimates and the square-root exceptional set estimates allows an isolated large deficit. The model imposes neither the indicator identity $a_{iq}(N)=\mathbf1_{q\mid N-i}$ nor joint prime factorizations of the complements. It is not a bad family or a counterexample to a theorem about actual primes.

## The simultaneous properties

Put $L=\log P$, $M=P/L$, $t_q=\log_Pq$, $K_N=\log_P N$, and write $q$ for primes. Let $a_{iq}(N)=A_q(N-i)$ for integers $1\le i\le P$, with $A_q(x)=0$ when $q>x$. In every deficit replace the indicator of divisibility by $a_{iq}(N)$. Write $W_1(N)=M^{-1}\sum_{\ell\le P,\ \ell\ {\rm prime}}\sum_{q>P}t_q a_{\ell q}(N)$ and $D^*(N)=D_6(.074;N)$ in the [original notation](chatgpt-2026-12-20-residual-band.md).

1. Uniformly in the row and height,
$$
 \sum_{q>P}a_{iq}(N)<1,\qquad
 \sum_{q>\sqrt P}t_q a_{iq}(N)=K_N-\tfrac12+o(1).
$$
At $N_0$, every prime index has zero weight on $q\ge P$ and $D^*(N_0)>.5066$. The same lower bound holds for each of $D_4(J',.074)$ and $D_4(J',.080)$ of [four factors](chatgpt-2026-12-20-four-factor-deficit.md).

2. For fixed $E,\eta>0$, the following estimate holds uniformly in $N$ and $q>\sqrt P$, with the level $d_*(t)$ below.
$$
 \sum_{l\le P^{d_*(t_q)-\eta}}
 \max_{a\bmod l}\max_{I\subseteq[1,P]}
 \left|\sum_{i\in I,\ i\equiv a\bmod l}
     (qa_{iq}(N)-\mathbf1_{q\le N-i})\right|\ll_{E,\eta} PL^{-E}.
 \tag{1}
$$
Here $I$ ranges over intervals. In the ranges below $P$ the reference indicator is identically one.

3. At **every** $N\ne N_0$ in the band,
$$
 W_1(N)=K_N-1+O(\log L/L),\qquad |D^*(N)|\ll \log L/L.
$$
The latter estimate holds also for any fixed multiplicity and any fixed positive lower cutoff on the least prime exponent in a modulus interval below $P$. Thus only one height has $D^*>.0783$ for large $P$.

4. Under Dirichlet GRH, for fixed $A>0$ and any interval of $H\le P$ consecutive heights, every fixed test as in (1) of the square-root windows note satisfies
$$
 \#\{N\text{ in the interval}:|D_{=m}(N)|>L^{-A}\}
           \ll \sqrt H\, L^{C_A}.
$$
The constants can depend on the fixed test. This includes all finite unions used there. The same estimate holds for the deviation of $W_1(N)$ from its exact reference $M^{-1}\sum_{\ell\le P,\ \ell\ {\rm prime}}\sum_{P<q\le N-\ell}t_q/q$.

## Matching the signed levels

We describe a refinement of the conditional marginals construction at $K=5/3$. Use the same prime intensity $m(t)$, the same fifteen cells with left endpoints $t_j=(15+j)/30$ for $0\le j<15$, and the same triangle trades of its §3, except for two small intervals. The original bin cutoffs $D_j$ in units of $1/90$ are
$$
 (45,44,42,41,39,37,35,33,32,30,28,27,26,24,23).
$$
On the initial interval of length $1/300$ in each of cells $j=7,13$ (a tenth of each cell), raise the cutoffs from $33,24$ to $34,25$ respectively, using the replacement records of the linked checker. Put $d_*(t)$ equal to this adjusted bin cutoff divided by 90 for $1/2<t<1$, and $23/90$ for $t\ge1$. Use left-closed cells below one. The two changes matter because the improved signed level of the residual-band note exceeds the original rounded levels near $11/15$ and $14/15$. The checker verifies that $d_*$ now covers that level on $[2/3,1]$ and the level $(6-5/3-3t)/6$ on $[5/8,2/3]$. Endpoint checks suffice by monotonicity. Both required levels decrease with $K$.

The replacement records obey the same pair-sum and semiprime projection restrictions. Subtracting the required peak $m(t)-1$ from capacity leaves more than $.03335$ and $.01318$ on these two pieces, respectively. For every triangle, even adding the new records times $1/10$ to the old full-cell total preserves the cap of twenty times its reference lower mass. Consequently the nonnegativity argument and the extension $g_X(t)=-\frac32\int_{1/2}^1g_X(v)\,dv$ for $t\ge1$ still hold. The zero total and zero single-factor projections there hold through $23/90$, the minimum bin cutoff. The prime intensity is unchanged below one and vanishes at and above one. At boundary patterns choose representatives as in the finite marginals construction, preserving the strict pair-sum condition.

## A common function of the complement

For integers $1\le u\le P$ let $G_q(u)$ be the centered coefficient $q a_{uq}-1$ of the finite marginals note with these adjusted trades. Use the same completion above one for all primes $q\ge P$, including $q=P$. Set $G_q(u)=0$ outside this interval or when $q\le\sqrt P$. Define
$$
             A_q(x)=\mathbf1_{q\le x}\,\frac{1+G_q(N_0-x)}q .
$$
For $h=N-N_0$ the argument of $G_q$ at row $i$ is $i-h$. For a changed row the complement is $N_0-u=P^{5/3}+O(P)$. Truncating the original prime sum there rather than at $P^{5/3}$ changes the total by $O(P^{-2/3})$ by integer counting. At the single boundary $q=P$ the change is $O(1/P)$. On changed rows the count above $P$ is bounded by $\frac74\log(5/3)+o(1)<1$. On all other rows it is at most $\log2+o(1)$. The log-mass formula follows from the original normalization on changed rows and Mertens elsewhere.

The proof of (1) in the finite marginals note applies unchanged to the adjusted records. It uses the zero projections and the fact that two prime factors of an altered row have product exceeding $u^{d_*(t)}$. For a fixed $q$ translating $i$ to $i-h$ changes the residue class and intersects the interval with $[1,P]\cap(-\infty,N_0-q]$. The maxima already cover these choices. This proves (1) here.

At the original height, on all changed large indices there is at most one prime factor below $P^{.080}$ since $2(.080)<23/90$ with strict room. Thus for either cutoff the change on rough indices is negligible by (1), subtracting the classes divisible by a single small prime from the unrestricted sum. The small prime indices below $Pe^{-\sqrt L}$ cost $o(M)$. Only rows with up to three prime factors are altered. Therefore the limiting composite deficit for each of the indicated tests equals the integral of $m(t)-1$ over its modulus interval. The part on $J=(2/3,1-10^{-5}]$ alone exceeds $.50666$ by the checker. The extension to $J'$ adds a nonnegative term.

## Overlap at nonzero shifts

For $N\ne N_0$, apart from $O(Pe^{-\sqrt L}+P^{.01})$ small indices or translated indices, any modified term of such a test needs both $i$ and $i-h$ to have no prime factor up to $P^\delta$, with $0<\delta<\min(.01,b)$ and $b$ the index cutoff. Indeed all changed large indices have every prime factor at least $u^{1/90}>P^{.01}$. For $W_1$ use primality of $i$ after removing the small primes. If $|h|\ge P$ there is no overlap. Otherwise the upper-bound sieve for two linear forms gives
$$
 \#\{1\le i,i-h\le P:(i(i-h),\prod_{p\le P^\delta} p)=1\}
 \ll_\delta\frac{P}{L^2}\prod_{p\mid h,\ p>2}\frac{p-1}{p-2}
 \ll_\delta \frac{P\log L}{L^2}.
$$
For odd $h$ the count is zero. For even $h$, one excludes two residues per prime except at divisors of $h$, where one excludes only one. The usual dimension-two upper sieve applies with level $P^{1/3}$ since the rounding error on a squarefree divisor $l$ is at most $2^{\omega(l)}$. One may decrease $\delta$ before applying it. The last product bound follows from Mertens up to $L$ and $O(L/\log L)$ prime divisors above $L$. The total absolute alteration per row is bounded. Dividing by $M$ and using the prime number theorem and Mertens for the reference proves property 3.

## All square-root windows

For any fixed prime set $\mathcal Q\subseteq[2,P^2]$ form
$$
 G(x)=\sum_{q\in\mathcal Q} t_q(A_q(x)-\mathbf1_{q\le x}/q).
$$
It is bounded, supported in $[N_0-P,N_0-1]$, and independent of the height. Translation, reflection and interval restriction in (1) imply
$$
 \sum_{l\le P^{.20}}\max_{a\bmod l}\max_{I}
  \left|\sum_{x\in I,\ x\equiv a\bmod l}G(x)\right|\ll_E PL^{-E}
$$
for any fixed $E$, since $d_*\ge23/90$ and $\sum_{q\le P^2} t_q/q\ll1$. Here $I$ ranges over all integer intervals.

Repeat §§2–4 of the square-root windows argument, with $G$ replacing its $g_0$. Only the small-denominator estimate changes. Take $V_0=P^{.20}$. In one prime product box write the part of its Ramanujan model up to $U=\min(R,V_0)$ as
$$
 \sum_{v\le U}F_v(n)c_v(n)=
 \sum_{l\le U,\ l\mid n} B_l(n),\qquad
 B_l(n)=l\sum_{v\le U,\ l\mid v}\mu_{\rm Mob}(v/l)F_v(n).
$$
Since $\|F_v\|_{\rm BV}\ll_*1/v$, all $B_l$ have BV norm $\ll_*1$. For each height partial summation in the classes $x=N-n\equiv N\bmod l$ bounds the small-denominator contribution by $O_E(PL^{-E})$ with arbitrary logarithmic savings. Larger denominators admit exactly the same collective large-sieve bound as in that note, since $G$ has length at most $P+1$ and is bounded. Thus for $Z$ selected heights the bound is $\ll_* PH^{1/4}\sqrt Z+O_E(PL^{-E}Z)$ per box. Choose $E$ after the number of boxes is fixed and take signs at the exceptional heights. This gives property 4. For the prime test defining $W_1$ remove primes up to $P^{1/2}$ at negligible cost to apply the same box argument.

At the centre this model has a deficit on the four-factor sample above $.5066$. Applying the [shifted sample result](chatgpt-2026-12-20-propagation.md) to its bounded weights shows that the normalized deficit on that moving sample exceeds $.50$ for almost all the specified shifts, even though the ordinary shifted deficits tend uniformly to zero. The exceptional family is isolated at a fixed positive threshold. The construction gives no way to replace the real weights by arithmetic divisibility indicators. Such a replacement would have to use more than the constraints tested here.

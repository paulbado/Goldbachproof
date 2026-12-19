# A large prime divisor with a prime or semiprime index throughout Wall II

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Analytic proof proposed for independent review. The prime-only result is open.
- **Checks** [Rational integral bounds](../../scripts/semiprime_indices_20261219.py)

## 1. Result and strategy

Let $P$ tend to infinity, $L=\log P$, $M=P/L$ and $N=P^K$ be even with $5/3\le K\le2$. The letter $q$ in prime-divisor sums always denotes a prime. Write $P^-(i)$ and $P^+(i)$ for the smallest and largest prime factors and $\Omega(i)$ for the number of factors counted with multiplicity. Consider the set
$$
 \mathcal I=\{1<i\le P:\ i\text{ squarefree},\
      P^-(i)>P^{1/10},\quad \Omega(i)\le2,\quad (i,N)=1\}.
$$

**Proposition.** For every such $N$ and all sufficiently large $P$,
$$
 \boxed{\quad\#\{i\in\mathcal I:P^+(N-i)>P\}>.30M.\quad}              \tag{1}
$$
The proof with unrestricted sieve remainder coefficients gives $>.20M$. The stronger constant uses Iwaniec's bilinear remainder. The primes above $P$ are distinct across the indices, and each occurs on a single row to the first power, since $N-i<P^2$ and differences of distinct indices have absolute value less than $P$.

If all odd prime indices up to $P$ have $P$-smooth complements, **every witness in (1) must be a product of two distinct primes**. The proposition by itself allows this possibility.

Here the gain over the [four-factor argument](chatgpt-2026-12-19-large-factor-indices.md) comes from accounting for the logarithm of $N-i$ on the desired indices. Keep the restriction $\Omega(i)\le 2$ through the entire range $q\le\sqrt P$ of prime divisors of $N-i$. Only in the remaining range $\sqrt P<q\le P$ do we enlarge the index set to all integers with no small prime factor. This avoids subtracting a tail over indices with three or more prime factors.

We use the prime number theorem, Mertens, the Bombieri–Vinogradov theorem for primes with maximum over reduced classes, the multiplicative large sieve for primitive characters, the linear sieve, Poisson summation, the classical Weil–Estermann bound for Kloosterman sums and the second derivative bound for oscillatory integrals. The alternative with bilinear coefficients uses [Iwaniec, *A new form of the error term in the linear sieve*, Theorem 1, (7)–(9)](https://bibliotekanauki.pl/articles/1393119.pdf). We give the completion details to specify the whole range of levels used. No estimate for the original prime-pair incidence sum is assumed.

## 2. The part through the square root

Put $t_q=\log q/L$ for primes $q$ and $m=1+\log 9$. We have
$$
 |\mathcal I|=(m+o(1))M,\qquad
 \sum_{i\in\mathcal I}\sum_{\substack{q\le\sqrt P\\q\mid N-i}}t_q
                    = (m/2+o(1))M.                               \tag{2}
$$
Indeed the prime part of the cardinality is $(1+o(1))M$. For $i=pr$ use $P^{.1}<p<r,\ pr\le P$. The cost of $r\le p$ in summing $\pi(P/p)$ over $p\le\sqrt P$ is $O(\pi(\sqrt P)^2)=o(M)$. The main term in units $M$ is
$$
                \int_{.1}^{.5}\frac{dx}{x(1-x)}=\log9.
$$
Imposing coprimality to $N$ removes $O(P^{.9})$ indices, since $O(1)$ primes dividing $N$ exceed $P^{.1}$. This deletion has negligible cost in every logarithmic sum since the weight per row is at most two.

We give details for the second estimate in (2). Temporarily use the indices before this deletion, omitting $q\mid N$ in the sum. Their inclusion after deletion would give zero. Fix $0<\delta<.01$, and work first with $P^\delta<q\le P^{.5-\delta}$. The prime-index contribution agrees with the density $1/q$ up to $o(M)$ after summation by Bombieri–Vinogradov and the removal of primes $\le P^{.1}$. Replacing $1/(q-1)$ by $1/q$ costs $o(M)$.

For the semiprimes take rectangles of primes in dyads $p\asymp Y$, $r\asymp Z$, with $Y,Z\gg P^{.1}$ and $YZ\ll P$. For a block $q\asymp Q$ of prime moduli the nonprincipal character contribution, with the $t_q$ weights, is at most
$$
 \ll \frac{\sqrt{(Q^2+Y)(Q^2+Z)YZ}}{Q}.                         \tag{3}
$$
Indeed all nonprincipal characters are primitive and Cauchy's inequality followed by the multiplicative large sieve gives (3). This is bounded by a constant times
$Q\sqrt{YZ}+Y\sqrt Z+Z\sqrt Y+YZ/Q$, saving a fixed power of $P$ in this range. For the principal character, pairs on which $q\mid pr$ affect the summed reference term by $O(P^{-\delta} M)$ since each pair has at most two such primes, and changing $1/(q-1)$ to $1/q$ again costs $o(M)$.

For clarity, one may subdivide every dyad into multiplicative intervals of relative length at most $\eta$, for any small fixed $\eta$. Retain whole rectangles below $pr=P$ and $p<r$. The cells intersecting $p=r$ have $O(P/L^2)$ pairs, and those intersecting $pr=P$ have $O(\eta M)+o_\eta(M)$ pairs by the prime number theorem on the $r$ variable and the bounded reciprocal sum on $p$. The actual log weight per pair is bounded by two and the reference weight is bounded as well. This justifies the restrictions after taking $\eta\downarrow0$. Only $O_\eta(L^3)$ blocks occur.

The missing end intervals for (2) cost $O(\delta M)+o(M)$. For $q\le\sqrt P$ the count of rough indices in the class of $N$ is $O(P/(qL))$ by the elementary upper sieve. For example, exclude primes below $P^{.04}$ other than $q$ with level $P^{.15}$, using density $1/p$ and error $O(1)$ per divisor. The omitted local factor costs at most two. Sum by Mertens. The omitted primes dividing $N$ have negligible reciprocal log weight, as follows by splitting at $L^2$ and using $\sum_{q\mid N}\log q\le2L$. Let $\delta\downarrow0$ to get (2).

Higher powers add $o(M)$ to the logarithmic mass. For $q^j\le P^{.1}$ with $j\ge2$ apply the same elementary sieve in the class modulo $q^j$ and use $\sum_q(\log q)/(q(q-1))<\infty$. For $q\le P^{.05}$ retain the first power exceeding $P^{.1}$ for each base, affecting $O(P^{.05}(1+P^{.9}))$ rows. For $P^{.05}<q\le P^{2/3}$ count $q^2\mid N-i$ trivially by $O(P^{.95}+P^{2/3})$ in total. For larger bases write $N-i=bq^2$ with $b\le P^{2/3}$. Spacing for fixed $b$ gives $O(1+P^{1/3}/b)$ possibilities. These exceptional rows each cost at most two.

## 3. A dyadic upper bound for rough indices

Let $Q=P^t$, $1/2\le t\le1-\tau$ for fixed $\tau>0$, and use either of the limiting levels
$$
 d_A(K,t)=\max\{1-t,(5-K-2t)/6\},\qquad
 d_F(K,t)=\max\{1-t,(6-K-3t)/6\}.                                \tag{4}
$$
For $0<s\le5$ define
$$
 C(s)=2+2\int_3^{\max(3,s)}\frac{\log(v-2)}{v-1}\,dv,\qquad
 U(d,z)=C(d/z)/d .
$$
For $1\le s\le5$ this is $C(s)=s e^{-\gamma} F(s)$ for the upper linear sieve, by the delay equations with $sF(s)=2e^\gamma$ through $3$ and $sf(s)=2e^\gamma\log(s-1)$ on $[2,4]$. We use [the classical linear sieve](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf) for $d_A$ and Iwaniec's Theorem 1 above for the bilinear step of $d_F$.

For $d$ equal to the chosen level or a smaller positive number bounded away from zero, $.05\le z\le .14$ and $d/z\le5$, we claim
$$
 \sum_{Q<q\le2Q\ {\rm prime}}(\log q)
  \#\{1<i\le P:P^-(i)>P^z,\ q\mid N-i\}
       \le (U(d,z)+o(1))\,M\log 2.                              \tag{5}
$$
All limiting levels are approached from below. We give details because $t$ can be far below the range used for the prime-index tail in the [fixed progression note](chatgpt-2026-12-19-fixed-progression.md).

Take a nonnegative smooth unimodal compactly supported majorant $W$ of $[0,1]$ with integral arbitrarily close to one. In each class $i\equiv N\bmod q$ start with the odd integers weighted by $W(i/P)$. Sift by odd primes below $P^{z'}$ with $z'=\min(z,(d-\eta)/3)$ and level $P^{d-\eta}$ for small fixed $\eta>0$. Every odd sieve prime power has density its reciprocal since its base differs from $q$. The dimension and prime-power conditions follow from Mertens and $\sum_{p\ge w}\sum_{a\ge2}p^{-a}\ll1/w$. In applying Iwaniec's theorem one can first apply it on the level sets of $W$ with main term their length divided by $2q$, then integrate. Its coefficients are independent of the sequence and can be kept fixed across these sets and all $q$ in the block. One may translate finite sequences to positive integers by a multiple of the product of all relevant sieve divisors if needed.

The main term per prime modulus is at most
$$
 \left(\frac{C((d-\eta)/z')}{d-\eta}+o(1)\right)
                   \frac{P\int W}{qL}
$$
in the limit of vanishing sieve tolerance. This follows from the product over odd primes, asymptotic to $2e^{-\gamma}/(z'L)$. When $z'<z$ the argument of $C$ is three, preserving the same constant. Sum using $\sum_{Q<q\le2Q}(\log q)/q=\log2+o(1)$, then let $\eta$ and the excess in $\int W$ go to zero. For $d\le1-t$ the sum of trivial divisor errors is $O(P^{1-\eta}L)$ and this completes (5).

### Nonzero frequencies

It remains to justify the error for the two other levels $d_*$ in (4) where $d_*>1-t$. It suffices to prove (5) at the intended level $d$ using a divisor bound $P^{d-\eta}$, where $1-t<d\le d_*$. At the absolute level take arbitrary coefficients of modulus at most one on odd sieve divisors. This bounds the sum of absolute errors over divisors for the **combined** sequence over $q$, by taking their signs. At the factorable level use Iwaniec's bilinear remainder, with the squarefree restriction following his (9). The number of sums depends only on the fixed sieve tolerance. Use the global lengths
$$
 R_*S_*=P^{d-\eta},\qquad
 S_*=\begin{cases}
       1&\text{absolute},\\
       P^{1-t-\eta}&\text{factorable}.
      \end{cases}
$$
Here $\eta<\tau/2$, and $R_*>1$ in the factorable case since $d>1-t$. At equality $d=1-t$ use the trivial estimate.

Write $n=N/2$. For an odd divisor $a=rs$ Poisson summation over odd multiples of $a$ in the class $N\bmod q$ gives
$$
    \frac{P}{2aq}\sum_{h\in\mathbb Z}(-1)^h
         \widehat W\left(\frac{hP}{2aq}\right)e(hn\bar a/q),
 \qquad e(x)=\exp(2\pi i x).
$$
All divisors are smaller than $q$ and the term $h=0$ is precisely the expected density term. Split into dyads $r\asymp R$, $s\asymp S$ within the global lengths, with $s=1$ in the absolute case. Keep $0<|h|\le H=10P^\xi RSQ/P$ for small fixed $\xi>0$. Rapid decay permits this with arbitrary power saving. Empty blocks contribute only the discarded tail.

After extracting $P/(RSQ)$ one can separate the smooth weight into Fourier twists in $r/R,s/S,q/Q,h/H$ with total integral norm $O(P^{O(\xi)})$. Indeed after multiplying by fixed smooth cutoffs the derivatives up to any fixed order $m$ are $O_m(P^{m\xi})$. Integrate by parts in all four coordinates. The parity sign is a separate coefficient. The remaining restrictions on $r,s$ are independent of $q$. Cauchy in $q,s$ absorbs the outer coefficients including $\log q$ at a squared cost $QS P^{o(1)}$. In the remaining square extend $q$ to integers with a fixed nonnegative smooth majorant $w(q/Q)$, omitting each summand with $(q,rs)>1$.

Write $r_1=gu,r_2=gv$ with $(u,v)=1$. The expanded inner sum is
$$
  \sum_{(q,m_0)=1}w(q/Q)e(nk\overline{m_0}/q),
  \quad m_0=guvs,\quad k=h_1v-h_2u .
$$
For $k=0$ there are $O(RH\log(2R))$ choices of $r_1,r_2,h_1,h_2$ by summing $O(Hg/R)$ choices per divisor pair. This part of the original error is $\ll P^{O(\xi)+o(1)}\sqrt{PQS}$, saving a power by the choice of $S_*$.

For $k\ne0$ take $k>0$ by conjugation. Set $T=nk/(m_0 Q)$ and $J=nk/Q^2$. Then $T\gg P^{K-t-2d_*}$, and the last exponent is $(4K-t-5)/3$ or $(4K-6)/3$ respectively, both at least $2/9$. Reciprocity and Poisson in residue classes modulo $m_0$ give the bound
$$
 \left|\sum_{(q,m_0)=1}w(q/Q)e(nk\overline{m_0}/q)\right|
                 \ll P^{o(1)}\sqrt{nk/Q}.                        \tag{6}
$$
In detail the dual frequencies $j$ have prefactor $Q/m_0$, complete Kloosterman sum $S(-nk,-j;m_0)$ and phase $T/x+jQx/m_0$ in the integral against $w(x)$. Outside positive $j\asymp J$ repeated integration by parts makes the sum negligible. Inside, the integral costs $O(T^{-1/2})$ by the second derivative bound. The complete sum costs $P^{o(1)}\sqrt{m_0(j,m_0)}$ by Weil–Estermann, and the sum of $(j,m_0)^{1/2}$ costs $O(J\tau_0(m_0))$ by divisor expansion whenever the interval contains an integer. Here $\tau_0$ is the divisor function. This proves (6) using $J=m_0 T/Q$.

Since $|k|\ll HR$, the square of the off-diagonal contribution divided by $P^2$ is at most
$$
             P^{O(\xi)+o(1)} H^2\sqrt{NHR/Q}/Q .
$$
Before the frequency losses the exponent is at most
$3(d-\eta)+t+(K-5)/2-\frac12\log_P S_*$ by monotonicity in $R,S$. This is at most $-3\eta$ or $-5\eta/2$ respectively. Take $\xi$ small in terms of $\eta,\tau$. This proves (5) with uniform margins on the stated dyads. The argument uses absolute values on the completed sums and requires no signed cancellation between determinants.

### Terminal dyads

For $P^{.995}\le Q\le P$ the left side of (5) is $O(M)$ uniformly. Here is a short version of the [two-variable calculation](chatgpt-2026-12-19-smooth-layer.md) with $w=1$, where the letter $w$ in that note denotes a fixed modulus. In variables $q,b$ majorize by a fixed smooth weight $V_1(q/Q)V_2((N-bq)/P)$. Take nonnegative compactly supported $V_j$ with $V_1\ge1$ on $[1,2]$, supported in $(0,\infty)$, and $V_2\ge1$ on $[0,1]$. Sift $q(N-bq)$ below $Z=P^{.025}$. Both desired factors exceed this cutoff and have no prime divisor below it. The density of forbidden pairs modulo a prime $p$ is $g(p)=1-(1-1/p)^2$ even when $p\mid N$. The continuous mass is $O(P)$. The Selberg denominator is at least $\sum_{j<Z}\tau_0(j)/j\gg L^2$ by grouping integers by radical since $g(p)/(1-g(p))=\sum_{a\ge1}(a+1)/p^a$. Use the elementary [Selberg square](chatgpt-2026-12-19-four-forms.md) (3).

For squarefree $r\le Z^2$, apply Poisson in both variables on forbidden classes. The zero frequency gives the continuous mass times $g(r)$. For completeness, the unnormalized finite transform $B_r(j,k)$ of these classes obeys
$$
              \sum_{j\bmod r}|B_r(j,k)|^2\le r^{2+o(1)}(r,k)
$$
by Parseval in the first variable and the Chinese remainder theorem. At a prime, $q=0$ gives a full fiber in $b$, and each other $q$ a single point. With prefactor $1/r^2$, the continuous transform is
$$
 P\int \frac{V_1(x)}x \widehat V_2(-kP/(rQx))
             e(-jQx/r-kN/(rQx))\,dx .
$$
Terms with $k=0$, $j\ne0$ are negligible. Truncate to $0<|k|\le P^{.01}rQ/P$ by rapid decay. For $T=N|k|/(rQ)\gg P^{.60}$ only $|j|\asymp J=Tr/Q$ need be kept. The nonstationary tails save arbitrary powers by integration by parts, using bounded derivatives of the rapidly decaying transform on the fixed support. In the retained range the integral including $P$ is $O(P/\sqrt T)$. Cauchy in $j$ and the finite transform bound, allowing $O(1+J/r)$ periods, give per $k$
$$
  \ll P^{1+o(1)}\sqrt{\frac{(r,k)}{rQ}}\sqrt{1+T/Q}.
$$
Since $T/Q\ll P^{.015}$ and $\sum_{1\le k\le H}(r,k)^{1/2}\le H\tau_0(r)$, the error per $r$ is $O(P^{.55})$. Even summing with $3^{\omega(r)}$ gives $O(P^{.61})$. The sifted mass is therefore $O(P/L^2)$, proving the asserted dyadic bound after restoring $\log q$. This argument also bounds the same rough-index count for a single boundary dyad. Thus the omitted terminal strip of exponent width $\tau$ costs $O(\tau P)+o(P)$ in unnormalized log mass. This permits $\tau\downarrow0$ after $P\to\infty$.

## 4. Integrating the bound

For either profile write $d(t)=d_A(K,t)$ or $d_F(K,t)$ and
$$
              B(K)=\int_{1/2}^1 U(d(t),.1)\,dt .
$$
Using (5) on dyads and the terminal estimate gives
$$
 \frac1M\sum_{i\in\mathcal I}\sum_{\sqrt P<q\le P,\ q\mid N-i} t_q
                \le B(K)+o(1).
$$
The transitions are continuous, and a partial dyad can always be covered by a full one. In this step all $i\in\mathcal I$ are counted among the rough indices on the left side of (5). From (2), $\log_P(N-i)=K+o(1)$ uniformly, and the negligible higher powers,
$$
 \frac1M\sum_{i\in\mathcal I}\sum_{q>P,\ q\mid N-i} t_q
                      \ge (K-1/2)m-B(K)-o(1).                    \tag{7}
$$
Every witness contributes at most $K$.

In the absolute case put $a=(3-K)/4$, $h=3$. In the factorable case put $a=(3-K)/3$, $h=2$. In both cases put $b=(3-K)/6$. The two portions of (4) meet at level $a$, and the level at $t=1$ is $b$. Changing variables to $s=10d(t)$ yields
$$
 B(K)=\int_{10a}^{5} C(s)\frac{ds}{s}
        +h\int_{10b}^{10a} C(s)\frac{ds}{s},\qquad
 B'(K)=\frac{h C(10b)-(h-1) C(10a)}{3-K}\le 2.
$$
Indeed $C(10b)=2$ and $C\ge2$. Since $m>3.1972$, the quantity $(K-1/2)m-B(K)-cK$ is increasing for both target constants $c$. The rational checker at $K=5/3$ gives the following strict bounds.

| Input | Upper $B(5/3)$ | Lower $(7/6)m-B(5/3)$ | Lower after division by $5/3$ |
|---|---:|---:|---:|
| Absolute completion | $3.396518$ | $.333577$ | $.200146$ |
| Bilinear remainder | $3.229630$ | $.500465$ | $.300279$ |

In each integral the script bounds $C(s)$ at the right endpoints and $1/s$ at the left on a mesh of width $1/90000$. In $C$ itself the logarithm is bounded above by an upper sum and $1/(v-1)$ at the left endpoint. The series for $2\log 3$ is truncated from below. All rounding is outward. The strict margins prove (1), and neither numerical comparison supplies a prime-only witness.

# A fixed-height upper bound for the second weight and a power cutoff on its free variable

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base** b9ad18512d2e71a715cfe7787ba413c5459e6401 on the review branch
- **Task** Issue #1, Williamson, Wall II
- **Status** Proposed estimates for review. The upper bound obtained for the original sum is too large to exclude a counterexample.
- **Check** [Integer bounds, constants and finite convolution tests](../../scripts/fixed_t2_bounds_20261219.py)

## 1. Two bounds at the same height

Use [fixed odd witnesses](chatgpt-2026-12-19-fixed-odd-witnesses.md), especially (4), (6) and (8). Thus $P^{5/3}\le N=P^K\le P^2$ is even, $L=\log P$, $M=P/L$, $t_x=\log x/L$ and $\tau=10^{-5}$. All sums over $q$ use primes. Denote the least and greatest prime factors by $P^-$ and $P^+$, with $P^-(1)=+\infty$ and $P^+(1)=1$. Put
$$
 f(i)=\sum_{q>P,\ q\mid N-i}t_q,\quad
 I(i)=\sum_{\sqrt P<q\le P^{1-\tau},\ q\mid N-i}t_q,\qquad
 E(i)=I(i)-\sum_{\sqrt P<q\le P^{1-\tau}}t_q/q .
$$
Count the squarefree $1<i\le P$ coprime to $N$ with $f(i)>0$ and all prime factors above $P^{.1}$. Let $A_j$ count these with exactly $j$ prime factors and $W_1$ sum $f(i)/M$ over the prime ones. Then $W_1\le K A_1/M$ and $A_2\le(\log 9+o(1))M$.

Write $\ell(i)=t_i$, $\lambda(i)=\Lambda(i)/L$, $J_2=\lambda*\lambda$ and $G_2=\mu*\ell^2=\ell\lambda+J_2$ with $*$ denoting Dirichlet convolution. The original sum in (6) of the linked note satisfies
$$
 T_2=\frac1M\sum_{i\le P}G_2(i)E(i)+o(1).
$$
Our bounds, uniformly for sufficiently large $P$, are
$$
\begin{aligned}
 K-1.5001-W_1-o(1)&\le T_2,\\
 T_2 &< 2(K-1+\tau)-.071-.30(K-5/3)-.756328 W_1,\\
 T_2 &< 2(K-1+\tau)-.142-.40(K-5/3)-.699712 W_1.
\end{aligned}\tag{1}
$$
The first line is the earlier lower bound. The second uses just the absolute level of [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3. The third uses the stronger estimates proposed in [combined levels](chatgpt-2026-12-19-combined-levels.md) §2. These analytic inputs remain subject to review. No averaging over the height is used.

At $K=5/3$, $A_1=0$ would require $.1665<T_2<1.192$ with the stronger input. There is a substantial gap. The bound $T_2\le .1665$ alone would give $60000 A_1>A_2$, and $T_2\le .12$ would give $80 A_1>A_2$.

Section 3 gives an exact cancellation of indices with a very large prime factor. Sections 4–6 instead keep an unrestricted integer cofactor. They give a test with both variables above fixed powers, including a version with $m>P^{.07}$. The test changes the weight, and its required upper bound remains open.

## 2. Simultaneous thresholds on the smaller factor

Put $Z_2=M^{-1}\sum_{i\le P}J_2(i)f(i)$. The small-prime mass, the nonnegativity of the missing terminal mass and the total masses of $\ell\lambda,J_2$ give
$$
 T_2\le 2(K-1+\tau)-W_1-Z_2+o(1).                       \tag{2}
$$
For $.10\le v<.20$ let $W_2(v)$ sum $f(i)/M$ on the same semiprimes as in $A_2$ with the additional restriction $P^-(i)>P^v$. The argument for (2) of the combined-levels note **before** division by $K$ gives
$$
 W_1+W_2(v)\ \ge\
 (K-1/2)(1+\log((1-v)/v))-
 \int_{1/2}^1 C(D/v)\frac{dt}{D}-o(1).                  \tag{3}
$$
Here $C(s)=2+2\int_3^{\max(3,s)}\log(x-2)\,dx/(x-1)$ and $D=D(K,t)$. Take either $D=\max(1-t,(5-K-2t)/6)$ or (3) of combined levels. In either case $1/6\le D\le1/2$, so $D/v\le5$. To justify the full range of $v$, the count and the small-prime calculation in §2 of semiprime indices work with any of these fixed cutoffs by the same rectangles. For the remaining mass enlarge the prime and semiprime union to all $P^v$-rough indices, apart from $O(P^v)$ primes. Sift only to exponent $\min(v,(D-\eta)/3)$ and take the limit as in that proof. Repetitions and failure of coprimality have negligible cost.

For successive thresholds $v=.100,.102,\ldots,v_*$ use $h(v)=2v(1-v)$ and coefficients $b_v=h(v)-h(v_{\rm prev})$, taking the first previous value to be zero. For $i=pr$ squarefree, $p<r$, one has $J_2(i)=2t_p t_r$. Omitting $i\le P/L^3$ at negligible cost, this equals $h(t_p)+o(1)$. Thus by monotonicity through $1/2$,
$$
 W_1+Z_2\ \ge\ (1-h(v_*))W_1+
      \sum_v b_v(W_1+W_2(v))-o(1).                     \tag{4}
$$
In particular each semiprime is charged at most its own weight, even if it occurs at many thresholds.

The checker uses a height grid of step $1/1200$ and a modulus exponent grid of step $1/3000$. In each cell use the left height for the positive term in (3) and the lower level at the upper right corner rounded down as in the integer formulas. A lower level can be used directly in the sieve. Use the right height in subtracting the indicated slope times $K-5/3$. Lower and upper integrals of the reciprocal on a mesh of step $1/30000$ enclose all logarithms. Round $D/v$ up in $C$ for the chosen grid level, and use the upper endpoint for the numerator and the lower endpoint for the denominator in each integration cell. The resulting lower enclosures for the weighted right side of (3), excluding vanishing errors and after subtraction of the slope term, are

| Level | $v_*$ | $h(v_*)$ | Slope | Minimum lower enclosure |
|---|---:|---:|---:|---:|
| Absolute | .142 | .243672 | .30 | .0711136776202 |
| Combined | .184 | .300288 | .40 | .1421171940374 |

The strict margins give (1) by (2)–(4).

## 3. Small divisors and an exact cancellation at the other end

Use
$$
 \beta=\max\left(\frac{11-4K}{18},\frac{46-16K}{82}\right),
 \qquad U=P^\beta,\qquad Y=P^{1-\beta}.                  \tag{5}
$$
Thus $\beta=13/54$ at $K=5/3$ and $7/41$ at $K=2$. One can instead use $\beta=.166$ throughout without any of the derivative improvements below.

The absolute estimate used in §5 of fixed odd witnesses extends to $d\le U$, with a power saving for smooth weights. Here are the margins for a dyad of prime moduli at exponent $t\in[1/2,1-\tau]$, truncating as needed.

- For $K\le1.85$ the first expression in (5) dominates. Below $t=.94$ the basic level $(5-K-2t)/6$ exceeds it by more than $.001$. Above this point $t>K/2$, and [two shifts](chatgpt-2026-12-19-dual-shifts.md) §§1 and 6 gives $(15-4K-4t)/18=\beta+2(1-t)/9$ for arbitrary divisors.
- For $K\ge1.85$ the second expression dominates. Below $t=.97$ the basic level again exceeds it by more than $.001$. Above this point $(7K+10)/25<t\le(20K-30)/7$. The absolute row of [third derivative](chatgpt-2026-12-19-third-derivative.md) §1 gives $(65-16K-19t)/82=\beta+19(1-t)/82$.

The fixed slack allows splitting dyads at the transitions. The basic completion condition $K-t-2\beta>0$ holds throughout. In particular, for bounded coefficients $a_d$ and $j=0,1,2$,
$$
 \frac1M\sum_{d\le U} a_d\sum_{m\le P/d} t_m^j E(dm)=o(1). \tag{6}
$$
Use $t_m=1-t_d+L^{-1}\log(dm/P)$ and the smooth endpoint argument of §5 of fixed odd witnesses. The two end strips of width $O(PL^{-10})$ cost $O(PL^{-9}+U)$.

For a direct removal of very large prime factors of the index, write
$$
 C_2(i)=\sum_{d\mid i,\ d\le U}
       \left(\mu(d)t_{i/d}^2-(\mu*G_2)(d)\right).
$$
Since $G_2\ge0$ and $\mathbf1*G_2=\ell^2$, the second coefficient has absolute value at most $t_d^2$. Equation (6) disposes of the full correlation with $C_2$. If $i=pl$ with $p>Y$ prime, then $l<U<p$. All divisors in this sum are precisely those of $l$. In the first term sum the square of $t_p+t_{l/d}$ and in the second use $\mathbf1*\mu*G_2=G_2$. This gives
$$
 C_2(pl)=t_p^2\mathbf1_{l=1}+2t_p\lambda(l)=G_2(pl),
$$
where the last identity follows also by pairing $d$ and $pd$ in the definition of $G_2$. Consequently
$$
 \boxed{\displaystyle
 T_2=\frac1M\sum_{\substack{i\le P\\P^+(i)\le Y}}
             (G_2(i)-C_2(i)) E(i)+o(1).}                \tag{7}
$$
There is no loss of a fixed constant here. Primes below $Y$ have negligible total contribution. Every remaining $i>P/L^3$ in (7) splits into two factors at least $U/L^3$. Indeed, use a prime factor in $[U,Y]$ if there is one. Otherwise multiply prime factors until first reaching $U$, obtaining a factor below $U^2<Y$. The shorter initial range can be omitted since $|G_2-C_2|\le 1+2\sum_{d\mid i}1$ and the elementary divisor sum up to $X$ is $O(X\log(2X))$.

The same cancellation with $C_0(i)=\sum_{d\mid i,\ d\le U}\mu(d)$ gives a useful comparison. Put
$$
 V=-\frac1M\sum_{\substack{i\le P\\P^+(i)\le Y}}C_0(i)E(i).
$$
Indeed $C_0(pl)=\mathbf1_{l=1}$ for $p>Y$, so (6) makes $V$ equal to the prime contribution up to $o(1)$. Hence $V+W_1\ge K-1-11\tau-o(1)$ and $V\le .12$ would give $7 A_1>A_2$ since $7(K-1-11\tau-.12)>2.2K$. The comparison with $V$ has no identified upper estimate at this precision.

## 4. Keeping the free integer variable above a fixed power

For fixed $0<\delta\le .07$ set $y=P^\delta$, $x=1-\delta$ and define
$$
 B_\delta=\frac1M\sum_{d>U}\mu(d)
       \sum_{y<m\le P/d}(t_m-\delta)^2 E(dm).
$$
In particular $d<P^{1-\delta}$ and $m<P^{1-\beta}$. No factorization conditions are imposed on $m$. This is a different weight from the original $T_2$. We obtain
$$
\begin{aligned}
 B_\delta+x^2 W_1&\ge b(K,\delta)-o(1),\\
 b(K,\delta)&=(K-1/2-12\tau)x^2-(1-2\tau)x\\
 &\quad -(K-1/2)\left(1.185\delta
            -\delta^2(\log(x/\delta)+3/2)\right).
\end{aligned}                                                   \tag{8}
$$
The following are separate tests. The lower bounds in column two are uniform in $K$. Each implication uses the upper bound in column three as a hypothesis.

| $\delta$ | $b(K,\delta)$ exceeds | If | Then |
|---|---:|---:|---:|
| .018 | .12014 | $B_\delta\le .12$ | $25000 A_1>A_2$ |
| .04 | .06854 | $B_\delta\le .06$ | $400 A_1>A_2$ |
| 1/16 | .02057 | $B_\delta\le .015$ | $600 A_1>A_2$ |
| .07 | .00555 | $B_\delta\le .004$ | $2100 A_1>A_2$ |

For the proof let $F(z)=(1-z)_+^2$, $R(i)=\sum_{dm=i}\mu(d)F(\log_y m)$ and $H(i)=\sum_{dm=i}\mu(d)(t_m-\delta)_+^2$. Equation (6) shows $B_\delta=M^{-1}\sum_{i\le P} H(i)E(i)+o(1)$, since the terms with $d\le U,\ m\le y$ cost $O(Uy)=o(M)$ when replacing the positive part by the polynomial. Exactly,
$$
 H=G_2-2\delta\lambda+\delta^2\mathbf1_{i=1}-\delta^2 R.       \tag{9}
$$
The quantitative prime number theorem for the Möbius function gives $\sum_{i\le P}R(i)=o(M)$ by summing over $m\le y$ first and using $\sum_{d\le P/m}\mu(d)\ll (P/m)L^{-4}$. Thus $M^{-1}\sum H=2x+o(1)$. The reciprocal term in $B_\delta$ costs $(1-2\tau)x+o(1)$ by Mertens.

We use the following two facts proved below, writing $R_+=\max(R,0)$.
$$
 \frac1M\sum_{i\le P}R_+(i)\le \frac{1.185}{\delta}+o(1),\qquad
 \lim_{\epsilon\downarrow0}\limsup_{P\to\infty}
 \frac1M\sum_{\substack{i\le P\\P^-(i)\le P^\epsilon}}|R(i)|=0 .
                                                               \tag{10}
$$

On primes the positive part of the square in $H$ gives $x^2+o(1)$ for indices above $P/L^3$. Their uncentered contribution is at least $x^2(K-1/2-12\tau-W_1)-o(1)$ by the terminal estimate of §4 of fixed odd witnesses. For $i=pr$ with distinct primes $H(i)\ge0$ since $(s-\delta)_+^2$ is superadditive for $s\ge0$. Moreover, on these semiprimes above $P/L^3$ with $p<r$,
$$
 R(i)=1-(1-t_p/\delta)_+^2 .
$$
Their contribution to $M^{-1}\sum R_+$ is at least
$$
 \int_\delta^{1/2}\frac{du}{u(1-u)}
  +\int_0^\delta\frac{2u/\delta-u^2/\delta^2}{u(1-u)}\,du-o(1)
 \ \ge\ \log(x/\delta)+3/2-o(1).                         \tag{11}
$$
For the lower bound first keep $t_p\ge\epsilon$ and use the prime number theorem on $r$ and Mertens on $p$. Then let $\epsilon$ decrease to zero.

On the remaining indices (9) gives $H\ge-\delta^2 R_+-2\delta\lambda$. The $\lambda$ term here is confined to proper prime powers with negligible total mass. In bounding $R_+ I$ on this remaining set one may use $K-1/2$ in place of the trivial $K$ as a multiplier of its total $R_+$ mass. Indeed, first keep indices with $P^-(i)>P^\epsilon$. Repetitions and failure of coprimality to $N$ then cost $o(M)$ for fixed $\epsilon$, since the weight is bounded by $2^{1/\epsilon}$. With any fixed number of distinct prime factors the weight is a bounded continuous function of their normalized logarithms. The small-prime calculation in §2 of fixed odd witnesses gives $1/2$ times its total mass, up to $o(M)$. To apply the proof there for four or more factors, group one prime against all the others, whose multiplicity is bounded by the factorial of their number. Both group lengths exceed a fixed power, the large sieve still saves a power in the trimmed range, and in the boundary boxes one can sum over the last prime by the prime number theorem. The omitted modulus endpoints are bounded by the same rough upper sieve. The product $N-i$ has log mass at most $K$. Subtracting the small-prime contribution and dropping the remaining nonnegative terms outside $I$ proves the multiplier assertion. Finally the second part of (10) permits $\epsilon\downarrow0$ since $I\le K$.

Combining (10) and (11) now proves (8). For each line with proposed comparison constant $C_*$ and threshold $b_*$ the checker verifies $b(K,\delta)-b_*>2.2 K x^2/C_*$ at both endpoints, sufficient by affinity.

## 5. Absolute mass of the reflected divisor sum

We give details of (10) because this is where a fixed power cutoff can lose the entire margin. We use the usual count $\Phi(X,w)$ of integers through $X$ with no prime factor at most $w$, including 1. For $X\ge w\ge2$ we use $\Phi(X,w)\ll X/\log w$. For $\log_w X$ in a compact subinterval of $(1,\infty)$ we use
$$
 \Phi(X,w)=\frac{X}{\log w}\big(\omega(\log_w X)+o(1)\big)
$$
as $w\to\infty$, where $\omega$ is Buchstab's function. See [Fan, *Numerically explicit estimates for the distribution of rough numbers*](https://arxiv.org/abs/2306.03347), introduction. In particular $\omega(z)=1/z$ for $1\le z\le2$ and $(z\omega(z))'=\omega(z-1)$ thereafter. We need only $\omega\le1$ and $\omega\le.57$ for $z\ge2$. On $[2,3]$ the latter follows by minimizing $.57z-1-\log(z-1)$, since $\log(1/.57)<.57$. Propagate the inequality by integration over successive unit intervals.

Take the smallest three distinct prime bases $p_j\le y$ of $i$, or all such bases if fewer exist. Write $s$ for the number taken, $u_j=\log_y p_j$, $i=(\prod_{j\le s}p_j^{a_j})i'$ with exact valuations and $b=\sum(a_j-1)u_j$. Put $\Delta_u F(z)=F(z)-F(z+u)$. Directly from the two possible exponents of each selected prime in the Möbius factor,
$$
 R(i)=(-1)^s\sum_{mn=i'}\mu(n)
     \Delta_{u_1}\cdots\Delta_{u_s}F(b+\log_y m).          \tag{12}
$$
For $s<3$ the residual $i'$ is $y$-rough, so only $m=1$ contributes. For $s=3$ both $m,n$ are $p_3$-rough. With $u<v<w$ the three normalized logarithms, the difference at $z\ge0$ is
$$
 \Delta_u\Delta_v\Delta_w F(z)=
 2\int_0^u\int_0^v \mathbf1_{1-w\le z+a+c<1}\,dc\,da .   \tag{13}
$$
This follows by integrating $F''$ twice. The first and second differences are nonnegative and at most $2u$ and $2uv$ respectively. The support in (12) requires $(\prod p_j^{a_j})m\le y^{s+1}\le y^4$. Thus the available range for $n$ ends at $X\ge P/y^4$ with $\log_y X\ge1/\delta-4>2$.

**Removing small bases.** Suppose $p_1\le P^\epsilon$ and $0<\epsilon<\delta$. For $s=3$ the support in (13) restricts $m$ to an interval of endpoint ratio at most $p_3^3$. The harmonic sum of the $p_3$-rough integers there is $O(1)$, by isolating 1 and using partial summation of $\Phi$ above $p_3$. Bound $n$ by the rough count, sum the valuations by geometric series and use (13). The result is at most a constant times
$$
 P\sum_{\substack{p_1<p_2<p_3\le y\\p_1\le P^\epsilon}}
 \frac{u_1u_2}{p_1p_2p_3\log p_3}.
$$
At fixed $p_3$ the inner two sums without $1/(p_3\log p_3)$ cost $O(\min(\epsilon/\delta,u_3)u_3)$ by log-weighted Mertens. Splitting the last sum at $P^\epsilon$ gives $O((P/\log y)(\epsilon/\delta)(1+\log(\delta/\epsilon)))$. For $s=1,2$ use $m=1$ and $\log y$ instead of $\log p_3$ in the denominator. This costs $O((P/\log y)\epsilon/\delta)$. This proves the second assertion of (10). With $p_1>P^\epsilon$ all repeated prime factors cost $o(M)$ by the bound for the number of indices with a square divisor of prime base above $P^\epsilon$. Hence we may now take $b=0$.

## 6. Constants in (10)

Use $|\mu(n)|\le1$ in (12). Counting $n$ by $\Phi$ costs at most $(.57+o(1))X/\log y$ for $s<3$ and $(.57+o(1))X/(w\log y)$ for $s=3$. Here and below first keep $\epsilon$ fixed. By Mertens the reciprocal prime sums in logarithmic variables give $du/u$ and so on. We can extend the resulting positive integrals down to zero. In units of $.57P/\log y$ the costs for $s=0,1,2$ are at most
$$
 1,\quad \int_0^1(2u-u^2)\frac{du}{u}=\frac32,\quad
 \int_{0<u<v<1}\frac{2uv-(u+v-1)_+^2}{uv}\,du\,dv\le\frac{23}{24}.
$$
For the last inequality use $1/(uv)\ge1$ on the subtracted term and integrate it on half of the upper triangle.

For $s=3$ the reciprocal sum over $m$ has an atom of size one at $m=1$. For $m>1$ it gives the measure $\omega(t/w)\,dt/w$ on $w\le t=\log_y m\le1$ by partial summation of the rough count. This convergence against (13) is uniform for $w\ge\epsilon/\delta$. Indeed one can omit $1\le t/w\le1+\eta$ at cost $O(\eta)+o(1)$ by the upper bound on $\Phi$, use the uniform asymptotic on the remaining compact interval and then let $\eta\downarrow0$. The functions in (13) are uniformly bounded and Lipschitz in $t$. The reciprocal prime sums are over a compact simplex after trimming, with boundary of zero measure.

For $a\in[0,u]$ and $c\in[0,v]$ set $z=(1-a-c)/w$. After inclusion of the atom, the mass selected in (13) is
$$
 h(z)=\begin{cases}
 0&z\le0,\\
 1&0<z\le1,\\
 \displaystyle\int_{\max(1,z-1)}^z\omega(r)\,dr&z>1.
 \end{cases}
$$
In particular the atom and the continuous part do not contribute simultaneously. For $1<z\le2$ one has $h(z)=\log z$. For $2\le z\le3$ the upper bound $\log(2/(z-1))+.57(z-2)$ is convex and at most $\log 2$ at both endpoints. Beyond 3 use $.57$. Thus $h(z)\le\min(\log z,\log 2)$ for $z>1$ and $h\le1$ everywhere.

The resulting third cost is bounded by
$$
 \int_{0<u<v<w<1}\frac{2}{uv w^2}
 \int_0^u\int_0^v h((1-a-c)/w)\,dc\,da\,du\,dv\,dw .
$$
Set $u=Uw,v=Vw,a=\xi u,c=\zeta v$, using local integration variables $U,V$. Equivalently this is the expectation of $\int_0^1 h(1/w-C)\,dw$ for $C=\xi U+\zeta V$, where $(U,V)$ has density 2 on $0<U<V<1$, and $\xi,\zeta$ are independent uniforms on $[0,1]$ independent of these variables. One has $\mathbb E C=1/2$. In the loss from 1 retain just $z=1/w-C>1$. By convexity of $(z+C)^{-2}$ the cost is at most
$$
 1-\int_1^\infty\frac{1-\min(\log z,\log 2)}{(z+1/2)^2}\,dz
   =\frac13+2\log(6/5).
$$
This proves, after removing the trimming,
$$
 \frac1M\sum_{i\le P}|R(i)|
 \le \frac{.57}{\delta}\left(1+\frac32+\frac{23}{24}
                   +\frac13+2\log(6/5)\right)+o(1).
$$
The signed mean is $o(M)$, so only half the displayed coefficient is needed for $R_+$. This is less than $1.185/\delta$, proving (10).

## 7. What the calculations establish

The checker uses integer inequalities and interval bounds for logarithms. For the short numerical inequalities it uses the series for $2\operatorname{arctanh}((x-1)/(x+1))$, bounding the remaining positive terms by a geometric series and using powers of two for range reduction. It also checks (9) and (12) on 72,000 cases with completely additive integer substitutes for logarithms, and the cancellation in (7) at six cutoffs. The proofs do not rely on extrapolating those finite checks.

The upper estimates (1) give a quantitative restriction at each fixed height. The power cutoff (8) controls a different signed sum through a one-sided loss estimate. There is still no upper estimate at any of the thresholds in §4, or at the sufficient threshold in §1. In particular these arguments do not establish the original incidence constant or close Wall II.

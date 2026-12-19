# A pointwise test using the exact gcd of two deficient rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Pointwise necessary condition for review. No exclusion at one prescribed height is claimed.
- **Assumptions** The dimension-two sieve, singular-factor mean and pointwise single-prime estimates in the linked notes. This argument needs no asymptotic formula for pairs or for two pairs sharing a cofactor.
- **Dependencies** [Cofactor counts](chatgpt-2026-12-19-cofactor-moments.md) §§1–3, [small parts](chatgpt-2026-12-19-cofactor-cdf.md) §§1–3, [paired rows](chatgpt-2026-12-19-paired-rows.md) and [rational checker](../../scripts/cofactor_bounds_20261219.py).

## Statement

Let $N$ be even, $5/3\le K=\log_P N\le2$, $L=\log P$, and $I$ the odd prime indices at most $P$. Assume every prime factor of every $N-i$, $i\in I$, is at most $P$. Take the **same** subfamily $C\subset I$ as in [paired rows](chatgpt-2026-12-19-paired-rows.md). For $i\ne j$ put
$$
 d_{ij}=\gcd(N-i,N-j)=\gcd(N-i,|i-j|).
$$
Use only ordered pairs of indices $i,j\in C$ for which
$$
 P^{0.00001}\le d_{ij}\le P^{0.96},\qquad
 (N-i)/d_{ij}=qr,\qquad (N-j)/d_{ij}=q'r',
$$
where the four primes are distinct and in $(\sqrt P,P]$. Write
$$
 \mathfrak S(M)=2\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)
 \prod_{p\mid M,\ p>2}\frac{p-1}{p-2}
 \quad(M\ {\rm even}).
$$
Then, for sufficiently large $P$,
$$
 \boxed{\displaystyle
 \mathcal E(C)=\frac{L^3}{P^2}\sum_{i,j}^{*}
              \frac{d_{ij}}{\mathfrak S(Nd_{ij})}>0.314 .} \tag{1}
$$
In particular the same lower bound holds on $I$. No pair of indices can contribute twice. A uniform upper bound $0.314+o(1)$ on this statistic would exclude the whole band, by the strict margin below.

There is also a first-moment consequence for individual cofactors. For each integer $d$ in the indicated interval, coprime to $N$, count
$$
 B_d=\#\{i\in C:N-i=dqr,\ \sqrt P<q<r\le P,\ q,r\ \text{prime}\}.
$$
Here a row with three distinct large primes supplies three different cofactors before restricting their range. Put
$$
 x_d=\log_P d,\quad v_d=K-x_d,\quad
 \nu_d=\frac{\mathfrak S(Nd)}{dL},\quad
 R_d=\frac{dL^2 B_d}{P\mathfrak S(Nd)},\quad
 g(v)=\begin{cases}
  \log(2v-1)/v&1\le v\le3/2,\\
  -\log(v-1)/v&3/2<v\le2,\\
  0&\text{otherwise}.
 \end{cases}
$$
We prove
$$
 \boxed{\displaystyle
 \sum_{\substack{d:B_d>0\\R_d\ge2.20\,g(v_d)}}\nu_d>10^{-7}.} \tag{2}
$$

The density $g$ is the geometric projection of $du\,dv/(uv)$ on the sum of the exponents in the ordered half-square $1/2<u<v<1$. The geometric comparison for the quadratic statistic is $\int_1^K g(v)^2\,dv<0.0777$. Thus (1) exceeds four times this comparison even though (1) uses only part of the range. The comparison is a calculation for the projected density. It is **not** an upper bound on the actual statistic or a claim about its mean over $N$. Likewise the coefficient $2.20$ in (2) does not concern the original kernel $c_K$.

## 1. A cofactor weight valid for two and three primes

Set $a=0.94$, $R=K-a$, and
$$
             \omega_K(v)=\max(v-a,R/3),\qquad 1\le v\le K.
$$
For the small part $D_i$ of $N-i$ including all powers of primes at most $\sqrt P$, let $Y_i=\log_P D_i$. If a row of $C$ has exactly two large primes, they occur once each since their squares exceed $P$ and the prime powers on the retained rows are at most $P^{0.999998}$. Its unique cofactor is $D_i$, so the weight pays at least $R-Y_i$. For a triple, each of the three weights pays at least $R/3$. All cofactors are coprime to $N$ by repetition inside $C$. Each is at most $P^{K-1}$.

Consequently before cutting the cofactor interval the normalized sum of weights is at least
$$
 \frac L P\sum_{i\in C}(R-Y_i)
 \ge T(K)-0.000085-o(1), \tag{3}
$$
by (5) of [small parts](chatgpt-2026-12-19-cofactor-cdf.md), where
$$
 T(K)= K-\tfrac12-a-[12+16(K-5/3)](1-a-a\log(1/a))+16(1-a)^3/6.
$$
At the lower end $d<P^{0.00001}$ the row has just one pair since the cofactor of a pair from a triple exceeds $\sqrt P$. The lost score is at most $1.06[-2\log(1-2\cdot10^{-5})]+o(1)$ by (1) of that note. Since $T'(K)>0.97$, after this loss we have at least
$$
             B(K)-o(1),\qquad B(K)=0.20506+0.97(K-5/3).
$$

For the upper end $d>P^{0.96}$ there is a loss only for $K>1.96$. With $\delta=K-1.96\le0.04$, each such pair has both factors between $\sqrt P$ and $P^{1/2+\delta}$. Moreover $v_d<K-0.96\le1.04$ so its weight is $R/3$. On any row the number of such pairs is at most the number of primes in this short range because there are at most three. Brun–Titchmarsh and Mertens therefore bound the loss by
$$
 \frac{1.06}{3}\int_{1/2}^{1/2+\delta}\frac{2\,dt}{t(1-t)}+o(1)
 =\frac{2.12}{3}\log\frac{1/2+\delta}{1/2-\delta}+o(1).
$$
A prime dividing $N$ can account only for the index equal to it. Using the lower endpoint for $B$ and upper endpoint for the loss on each of $[1.96,1.98]$ and $[1.98,2]$ gives, on the retained interval,
$$
  \sum_{d:B_d>0}\nu_d R_d\,\omega_K(v_d)\ge B_*(K)-o(1),
 \qquad B_*(K)=
 \begin{cases} B(K),& K\le1.96,\\ 0.374,&1.96<K\le2 .\end{cases} \tag{4}
$$

## 2. Squaring and removing every spurious collision

By the uniform harmonic mean (4) of [small parts](chatgpt-2026-12-19-cofactor-cdf.md) and partial summation,
$$
 \sum_{d:B_d>0}\nu_d\omega_K(v_d)^2
 \le I(K)+o(1),\qquad I(K)=\int_1^K\omega_K(v)^2\,dv
 =\frac{29R^3}{81}-\frac{(1-a)R^2}{9}.
$$
Indeed the break is at $a+R/3$ and enlarging to the full interval only increases this integral. By Cauchy–Schwarz,
$$
 \frac{L^3}{P^2}\sum_d \frac{d B_d^2}{\mathfrak S(Nd)}
 =\sum_d \nu_d R_d^2
 \ge \frac{B_*(K)^2}{I(K)}-o(1)>0.3141-o(1).
$$
For $K\le1.96$, $B(K)^2-0.3141I(K)$ is positive at $5/3$ and has positive derivative, using $I'(K)\le29(1.06)^2/27$. Above this range use $I(K)\le I(2)$.

The diagonal costs $O(P^{-0.04}L^2)$ since $\sum B_d\le3|I|$ and $\mathfrak S(Nd)\gg1$. For fixed $(i,d,q,r)$ any other index with the same $d$ sharing $q$ must be congruent to $i$ modulo $dq$. There are at most $2P/(dq)$ other such indices. The same holds for $r$. Thus after multiplication by $d$ these overlaps cost at most $4\sqrt P$ per incidence, and their total normalized cost is $O(L^2/\sqrt P)$.

For each remaining ordered collision the two quotient products are coprime. Necessarily $d=d_{ij}$. Conversely any pair in (1) is such a collision. This gives (1), with an asymptotic margin of at least $0.0001$ over the displayed threshold.

## 3. The same test before squaring

Put $J_\omega(K)=\int_1^K g(v)\omega_K(v)\,dv$. The checker gives $J_\omega(5/3)<0.09293$ and $\int_1^2g(v)^2\,dv<0.0777$ by upper sums. The two parts of $g$ increase and decrease respectively, and $\omega_K$ is nondecreasing in $v$. Differentiation gives
$$
 J_\omega'(K)=(K-a)g(K)+\frac13\int_1^{a+R/3}g(v)\,dv<0.226.
$$
Indeed the first term is below $0.18$ at $5/3$ and decreases, by differentiating $-(1-a/K)\log(K-1)$. The second is at most $0.463(a+1.06/3-1)/3$. From (4), uniformly,
$$
 B_*(K)-2.20J_\omega(K)>0.00060 .
$$
Partial summation as above gives $\sum_{d:B_d>0}\nu_d\omega_K(v_d)g(v_d)\le J_\omega(K)+o(1)$. Thus the cofactors in (2) contribute at least $0.00060-o(1)$ to the left side of (4). By the pointwise dimension-two sieve (3) of [cofactor counts](chatgpt-2026-12-19-cofactor-moments.md), also valid without selecting a single pair per row, $R_d\le5000+o(1)$. Using $\omega_K\le1.06$ proves (2).

## Gap and reproducibility

The same individual sieve followed by $\sum B_d\le3|I|$ gives only $\mathcal E(C)\le15000+o(1)$. The gap between this bound and (1) is substantial. The estimate needed now involves two *different* rows with the same exact gcd and four different prime factors after division. No parity or randomness heuristic was used as an inequality.

Run the rational checker from the repository root with Python 3. It checks the numerical comparisons, including the endpoint losses, the derivative test and the two upper sums using 4096 intervals on each side of $3/2$. It does not certify the analytic arguments.

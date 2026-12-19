# Excess and repeated pairs at a single cofactor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed pointwise result for independent review. No complete exclusion.
- **Assumptions** The prime number theorem, Brun–Titchmarsh, Mertens and the inputs of the linked proofs.
- **Dependencies** [Small parts](chatgpt-2026-12-19-cofactor-cdf.md), [paired rows](chatgpt-2026-12-19-paired-rows.md), [rational checks](../../scripts/cofactor_bounds_20261219.py).

Use the final set $C$ from the paired-rows note and the distribution lemma (1)–(5) of the cofactor CDF note. Assume $5/3\le K\le 2$ and restricted support throughout. All estimates are pointwise in the even height $N=P^K$. There is no assumption on the distribution of products of primes in short intervals.

Select **one** unordered pair $q<r$ of primes above $\sqrt P$ from each row $\ell\in C$, arbitrarily. Write $d=(N-\ell)/(qr)$. For each $d\le P^{0.96}$ let $A_d$ count the selected rows having cofactor $d$. This convention prevents counting a triple more than once. Any lower bound on these counts or their nonnegative factorial moments also applies when counting all pairs of the same kind. Each such $d$ is coprime to $N$. Indeed, by the repetition property of all pairs in $C$, the same $d$ occurs for at least $10^{-6}P/(dL^2)$ rows, tending to infinity uniformly. A common prime divisor of $d$ and $N$ would force the prime index to equal that divisor. The other rows need not have selected that particular pair.

Write
$$
 x_d=\log_P d,\qquad \nu_d=\frac{\mathfrak S(Nd)}{dL},\qquad
 R_d=\frac{dL^2 A_d}{P\mathfrak S(Nd)},\qquad
 U=\min(K-1,0.96).
$$
All sums below are over $1\le d\le P^U$ coprime to $N$. All selected cofactors up to $P^{0.96}$ lie in this range because $qr>P$. By (4) of the distribution lemma,
$$
               \sum_{d\le P^u,\ (d,N)=1}\nu_d=u+o(1)
               \qquad (0\le u\le U) . \tag{1}
$$

## 1. How much survives the cutoff

For $c=|C|L/P$ one has
$$
 c>0.2966+0.675(K-5/3).
$$
Indeed, with $a=0.94$, $h=0.069$, inequality (5) and the integral of the distribution bound give
$$
 (K-a-h)c\ge T(K)-0.000085-(1-2h)\log(1-2h)-2h-o(1).
$$
Subtract $(K-a-h)(0.2966+0.675(K-5/3))$. The resulting lower bound is a concave quadratic in $K$, positive by checking $5/3$ and $2$.

Put $M=\sum_d \nu_d R_d=(L/P)\sum_d A_d$. If $K\le1.96$ the cutoff loses nothing. Otherwise a discarded pair has $qr<P^{K-0.96}$, hence both primes belong to $(\sqrt P,P^{1/2+\delta}]$ with $\delta=K-1.96\le0.04$. Counting both of these incidences by Brun–Titchmarsh and Mertens, the discarded fraction in units of $P/L$ is at most
$$
 \frac12\int_{1/2}^{1/2+\delta}\frac{2\,dt}{t(1-t)}+o(1)
 =\log\frac{1/2+\delta}{1/2-\delta}+o(1).
$$
Primes dividing $N$ cost $o(1)$ here. The right side before the error has derivative at least 4 in $K$. Consequently
$$
 M>\begin{cases}
 0.2966+0.675(K-5/3),&5/3\le K\le1.96,\\
 0.3612,&1.96<K\le2 .
 \end{cases} \tag{2}
$$
The lower bound in the second line uses $0.2966+0.675/3-\log(54/46)>0.36125$.

## 2. A pointwise sieve for each cofactor

For each fixed $d$ the number of pairs in question obeys
$$
                  R_d\le\frac{8+o(1)}{(1-x_d)^2}. \tag{3}
$$
The bound holds also for all rows $N-\ell=dqr$ with $q<r$ above $\sqrt P$, independently of the selection and even without the support assumption.

Put $H=P/d$, which is at least $P^{0.04}$, and let $z=H^{1/2-\eta}$ for fixed small $\eta>0$. Sift the values $m(N-dm)$ for the integers $m$ in $[(N-P)/d,(N-3)/d]$. For $m=qr$ neither factor of $m$ lies below $z$. Excluding indices $\ell=N-dm<z$ costs at most $z+1=o(H/\log^2 H)$. For a prime $p$ there are $\rho(p)=1$ forbidden residues if $p\mid Nd$ and $\rho(p)=2$ otherwise. This uses $(d,N)=1$ and includes $p=2\mid N$. By the Chinese remainder theorem a squarefree modulus $e$ has density $\rho(e)/e$ and remainder $O(\rho(e))$, with $\rho$ multiplicative. Selberg's upper square, in the form used for (2) of the distribution lemma, gives the upper bound
$$
 \frac{H}{G(z)}+O\left(\sum_{e<z^2}6^{\omega(e)}\right)+O(z+1),\qquad
 G(z)=\sum_{j<z}\mu^2(j)\prod_{p\mid j}\frac{\rho(p)}{p-\rho(p)}.
$$
The sum in the error is $O(z^2(1+\log z)^5)$ by comparison with $\tau_6$.

Here
$$
                G(z)\ge (1-o(1))\frac{\log^2 z}{2\mathfrak S(Nd)}
$$
uniformly. To see this fix $W\ge2$, $\mathcal W=\prod_{p\le W}p$ and $X_0=z/\mathcal W$. Retain the full choice of squarefree divisors of $\mathcal W$ times the squarefree factors below $X_0$ coprime to $\mathcal W$. The latter sum is bounded below by
$$
 \sum_{uv<X_0\atop(u,Nd\mathcal W)=1,\ (v,\mathcal W)=1}\frac1{uv}.
$$
Indeed group by the radical of $uv$. For $p>W$ dividing $Nd$ the unrestricted local sum on a positive exponent is $1/(p-1)$, while at any other $p>W$ it is $(2p-1)/(p-1)^2\le2/(p-2)$. Extracting the forbidden prime factors of $u$ and $v$ in the full double harmonic sum bounds the last display below by
$$
 \frac{\varphi(Nd\mathcal W)}{Nd\mathcal W}\frac{\varphi(\mathcal W)}{\mathcal W}
                   \frac12\log^2 X_0 .
$$
The unrestricted double harmonic sum is at least $\sum_{v<X_0}\log(X_0/v)/v\ge\frac12\log^2 X_0$ by integration. Restore the factor $\prod_{p\le W}(1-\rho(p)/p)^{-1}$ from the small primes. The product accompanying $\frac12\log^2 X_0$ is
$$
 \prod_{p\mid Nd}(1-1/p)
 \prod_{p\le W,\ p\nmid Nd}\frac{(p-1)^2}{p(p-2)}.
$$
This equals $(1+O(1/W))/\mathfrak S(Nd)$. Let $P\to\infty$ first and $W\to\infty$ afterwards. Finally $\eta\downarrow0$ gives (3), since $\mathfrak S(Nd)$ is bounded below by a positive absolute constant.

## 3. An excess over the geometric profile

Define the reference profile
$$
 g(v)=\begin{cases}
 \log(2v-1)/v,&1\le v\le 3/2,\\
 -\log(v-1)/v,&3/2\le v\le 2,
 \end{cases}
 \qquad J(K)=\int_1^K g(v)\,dv.
$$
This is the density of the sum of the two exponents in the triangle $1/2<u<w<1$ with measure $du\,dw/(uw)$. It is obtained by integrating $1/[u(v-u)]$ from $\max(1/2,v-1)$ to $v/2$. No asymptotic for prime pairs at the specified height is presumed.

Write $g_d=g(K-x_d)$. By (1) and partial summation,
$$
                  \sum_d \nu_d g_d\le J(K)+o(1).
$$
One has $J(2)=\log^2(2)/2<0.2403$. Also $J(5/3)<0.205$, by upper sums as checked in the script. The density $g$ increases up to $3/2$ and then decreases, with $g(5/3)<0.25$. Thus $J(K)\le0.205+0.25(K-5/3)$. Write
$$
 E=\{d:R_d\ge1.44 g_d\}.
$$
By (2),
$$
 \sum_{d\in E}\nu_d R_d\ge M-1.44J(K)-o(1)
 \ge\begin{cases}
 0.0014+0.315(K-5/3)-o(1),& K\le1.96,\\
 0.0151-o(1),&K>1.96 .
 \end{cases} \tag{4}
$$
Combining with (3) gives, for all sufficiently large $P$,
$$
                         \sum_{d\in E}\nu_d>0.000003 . \tag{5}
$$
For the first range, $[0.0014+0.315(K-5/3)](2-K)^2/8$ is log-concave and its endpoint values exceed $0.000003$. For the second range, $0.0151\cdot0.04^2/8>0.000003$. If $g_d=0$ and $A_d=0$, one may remove $d$ from $E$ throughout without modifying (4). In particular (5) holds for the subset of represented cofactors alone.

## 4. Ordered collisions at fixed cofactor

The selected rows satisfy
$$
 \boxed{\quad
 \frac{L^3}{P^2}\sum_d\frac{d A_d(A_d-1)}{\mathfrak S(Nd)}>0.131,\qquad
 \frac{L^3}{P^2}\sum_{d:A_d>0}\frac{d A_d(A_d-1)}{\mathfrak S(Nd)g_d}
                 >1.44^2 J(K)+0.004 .
 \quad} \tag{6}
$$
Both count ordered pairs of different rows. The second expression is also greater than $0.429$. For comparison the geometric profile satisfies $\int_1^K g(v)^2dv\le(2/3)\log 2\,J(2)<0.112$.

Indeed by Cauchy–Schwarz the first quadratic sum before removal of the diagonal is at least $M^2/(U+o(1))$. For $K\le1.96$ its lower bound $(0.2966+0.675(K-5/3))^2/(K-1)$ is increasing, and at $5/3$ it exceeds $0.131$. Above $1.96$ use $0.3612^2/0.96$. The second quadratic sum is at least $M^2/(J(K)+o(1))$. The lower bound $M\ge1.44J(K)+0.0014-o(1)$ gives $M^2/J(K)\ge1.44^2J(K)+0.004032-o(1)$ by expansion. The absolute lower bound follows from the increasing function $(0.2966+0.675y)^2/(0.205+0.25y)$ for $y=K-5/3\ge0$ and from $0.3612^2/0.2403$ on the upper range.

The removal of the diagonal costs $O(P^{-0.04}L^2)$ in both expressions. Indeed $\sum A_d\le |I|\ll P/L$ and $\mathfrak S(Nd)\gg1$. Moreover, when $A_d>0$,
$$
   K-x_d=t_q+t_r+O(P^{1-K}/L)\in [1.000002,1.999996+o(1)]
$$
by $s=0.500001$ and $b=0.999998$ in the paired-rows note, using $N>N-\ell$ for the lower bound. Thus $g_d\gg1$ with a fixed absolute constant. This proves (6).

The same pointwise sieve only gives, for instance, $\sum\nu_d R_d^2\le(5000+o(1))M\le5000+o(1)$ here. The excess and both collisions are necessary conditions. A contradiction at a prescribed height would require further information, for example a sufficiently sharp upper bound on these correlations.

The [exact gcd test](chatgpt-2026-12-19-gcd-energy.md) uses **all** pairs on the retained rows and a different weight. It gives a stronger bound for that choice of counts.

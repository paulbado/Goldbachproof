# A mean-square estimate retaining the individual cofactors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main, following 544553b6e4b91eef35ebef769bff9a6e9c1f16fe on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed estimate for independent review at the lower edge. Exceptional heights remain.
- **Assumptions** Siegel–Walfisz, [Kumchev–Tolev, Lemma 3.1](https://tigerweb.towson.edu/akumchev/a17.pdf) for the prime exponential sum, and the classical zero-free input specified in [the fourth-moment lemma](chatgpt-2026-12-19-prime-fourth.md).
- **Dependencies** [Fourth moment](chatgpt-2026-12-19-prime-fourth.md), [singular-factor average](chatgpt-2026-12-19-cofactor-cdf.md) equation (4), [exact gcd statistic](chatgpt-2026-12-19-gcd-energy.md) for notation. The average proof uses neither restricted support nor the pointwise dispersion bound.

## Result

Let $P^{5/3}\le X\le P^{1.68}$, $L=\log P$, $K=\log_P N$ and $P^{0.00001}\le d\le P^{0.96}$. For **all** odd prime indices $\ell\le P$ write
$$
 B_d(N)=\#\{\ell:N-\ell=dqr,\quad\sqrt P<q<r\le P,\quad q,r\text{ prime}\}.
$$
Let $\mathfrak S$ and $g$ be as in [the exact gcd test](chatgpt-2026-12-19-gcd-energy.md). For any fixed $\epsilon,A>0$, outside $O_{\epsilon,A}(XL^{-A})$ even heights $N\in[X,2X]$ we obtain
$$
 \frac{L^3}{P^2}\sum_{d:(d,N)=1}
 \frac{d}{\mathfrak S(Nd)}
 \left| B_d(N)-\frac{P\mathfrak S(Nd)}{dL^2}g(K-\log_P d)\right|^2
 <\epsilon. \tag{1}
$$
In particular, for the ordered statistic on the full set $I$ of prime indices with the exact gcd and four distinct quotient primes,
$$
 \left|\mathcal E(I)-
 \int_{0.00001}^{0.96} g(K-x)^2\,dx\right|<\epsilon \tag{2}
$$
outside another exceptional set of the same order. Here $g$ is extended by zero. The integral is below $0.0777$ by the rational check in the exact gcd test. This gives a comparison with real heights, while the exclusion of a *single* anomalous height remains open.

The point of (1) is the order of summation. A mean square after summing all $d$ would allow positive and negative deviations to cancel. Here each $d$ is squared separately.

## 1. Smooth versions and Fourier notation

Use smooth lower and upper bounds $0\le U_P^-\le\mathbf1_{(\sqrt P,P]}\le U_P^+\le1$ for positive arguments, with the lower one equal to one on $[2\sqrt P,P/2]$ and the upper one supported on $[\sqrt P/2,2P]$. Use fixed dilates of smooth cutoffs at each end so that $(x\partial_x)^j U_P^\pm$ are uniformly bounded at every fixed order. In either version write $U=U_P^\pm$. Take $W$ smooth, supported on $(1/4,3)$ and one on $[1/2,2]$. With $e(x)=\exp(2\pi i x)$ put
$$
 D(\alpha)=\sum_{3\le\ell\le P,\ \ell\ \mathrm{prime}}e(\alpha\ell),\qquad
 F_d(\alpha)=\sum_{q<r}U(q)U(r)W(dqr/X)e(\alpha qr),
$$
where $q,r$ are primes. The coefficient of frequency $N$ in $D(\alpha)F_d(d\alpha)$ is the corresponding smoothed count $B_d^U(N)$ since $W((N-\ell)/X)=1$ on the required window. Parseval gives $\int_{\mathbb T}|F_d|^2\ll X/d$ by uniqueness of the unordered prime factors. Here and below constants may depend on the smooth functions.

Define
$$
 f_P(u)=U(P^u)/u\quad (u>0),\qquad g_P=\tfrac12 f_P*f_P,
$$
extending $f_P$ by zero otherwise. The $f_P$ have bounded variation and bounded supremum uniformly in $P$. Thus $g_P$ is uniformly Lipschitz. Since the transitions have total length $O(1/L)$ in $u$, one has $g_P=g+O(1/L)$ uniformly. The continuous models are
$$
 D_0(\beta)=\int_2^P e(\beta y)\frac{dy}{\log y},\qquad
 F_{d,0}(\beta)=\frac{1}{dL}\int W(z/X)g_P(\log_P(z/d))e(\beta z)\,dz.
$$
The second formula follows from substituting $z=dxy$, $u=\log_P x$ in the unordered continuous prime-pair integral $\frac12\iint U(x)U(y)W(dxy/X)e(\beta dxy)\,dx\,dy/(\log x\log y)$.

For an arbitrarily large fixed $M$ choose $R=L^B$, with $B$ sufficiently large in terms of $M$. The major arcs are $|\alpha-a/m|\le R^4/P$ about reduced fractions $a/m$ with $1\le m\le R$, on the circle. They are disjoint for large $P$. Write $\mathfrak m$ for the complement. On the $1/P$ enlargement $\mathfrak m^+$ of that complement,
$$
 \sup_{\mathfrak m^+}|D|\ll P L^{-M-10}. \tag{3}
$$
Indeed Dirichlet approximation with parameter $\lfloor P/R^2\rfloor$ gives a denominator between $R$ and $P/R^2$ (up to harmless endpoints), since a smaller one would put the point strictly inside the removed arcs. Apply the prime exponential sum bound cited above. The omission of $2$ costs at most one.

## 2. A translated-grid estimate on the minor arcs

For $H\le d<2H$, restricted to any subset of the allowed integers, take arbitrary translations $\theta_d\in[0,1)$. We claim
$$
 \sum_d\ \sum_{\substack{0\le j<d\\(j+\theta_d)/d\in\mathfrak m}}
 \left|D\left(\frac{j+\theta_d}{d}\right)\right|^2
 \ll HP^2 L^{-M}. \tag{4}
$$
Choose a nonnegative smooth bump $\psi$ of compact support, at least one on $[-1,1]$, and form the periodic density
$$
 \mu(y)=P\sum_d\sum_{j=0}^{d-1}\sum_{n\in\mathbb Z}
 \psi\big(P(y-n-(j+\theta_d)/d)\big).
$$
Include every $j$ here. The mean is $O(H^2)$. At frequency $k\ne0$ its Fourier coefficient is bounded by $|\widehat\psi(k/P)|\sum_{d\mid k,\ d\sim H}d$. Consequently
$$
 \|\mu-\widehat\mu(0)\|_2^2\ll H^2 P L^3
$$
by rapid decay and $\sum_{k\le Y}\tau(k)^2\ll Y\log^3(2Y)$ (use $\tau^2\le\tau_4$).

For each point $x$ in (4), integrate the fundamental theorem of calculus over $[x-1/P,x+1/P]$ to get
$$
 |D(x)|^2\le\frac P2\int_{|y-x|\le1/P}|D(y)|^2dy+
 2\int_{|y-x|\le1/P}|D(y)D'(y)|\,dy .
$$
The sum in (4) is thus at most $\int \mu G$ with
$G=\mathbf1_{\mathfrak m^+}(|D|^2+2|DD'|/P)$. Parseval gives $\|D\|_2+\|D'\|_2/P\ll\sqrt P$. Hence $\|G\|_1\ll P$ and $\|G\|_2\ll P^{3/2}L^{-M-10}$ by (3). Cauchy–Schwarz proves (4), since the contribution from the mean is $O(H^2P)$ and $H\le P^{0.96}$.

Substitute $\theta=d\alpha\bmod1$ separately in each minor-arc integral. Taking the supremum of the inner grid sum for each $d$ before applying (4) is legitimate, because the translations in (4) are independent. Thus
$$
 \sum_{d\sim H}d\int_{\mathfrak m}|D(\alpha)F_d(d\alpha)|^2\,d\alpha
 \ll (X/H)\, HP^2 L^{-M}. \tag{5}
$$
This is the step retaining individual cofactors.

## 3. Major arcs for the prime pair

For every reduced $a/m$ as above put $m'=m/(m,d)$ and $c(m')=\mu_{\rm Mob}(m')/\varphi(m')$, where $\mu_{\rm Mob}$ is the Möbius function. For any fixed $A'>0$ we claim
$$
 \int_{|\beta|\le R^4/P}
 | F_d(d(a/m+\beta))-c(m')F_{d,0}(\beta)|^2\,d\beta
 \ll_{A',B} (X/d^2)L^{-A'}. \tag{6}
$$

First replace $q<r$ by half of the sum over all ordered primes. The diagonal is $O(\sqrt{X/d})$ pointwise, so its squared cost is $O((X/d)R^4/P)$, admissible since $d\le P^{0.96}$. The primes in the support are units modulo $m'$. Expand the periodic factor $e(adqr/m)$ on those units in multiplicative characters of $qr$ modulo $m'$. Each coefficient has modulus at most one, the principal coefficient is $c(m')$ by the Ramanujan sum, and the number of terms is at most $R$.

Apply a smooth dyadic partition to both prime variables with lengths $Q,S$. There are $O(L^2)$ blocks, and on occupied blocks $QS\asymp X/d$, $Q,S\gg\sqrt P$ and $Q,S\ll P$. The rescaled weights and their derivatives are uniformly bounded. Test a block against an arbitrary $h$ of norm one in $L^2(|\beta|\le R^4/P)$. Write
$$
 G_0(z)=W(z/X)\int h(\beta)e(\beta z)\,d\beta,\qquad
 \widetilde G_0(t)=\int_0^\infty G_0(z)z^{-it}\frac{dz}{z}.
$$
Plancherel in $z$ and in $\log z$ gives $\|\widetilde G_0\|_2\ll X^{-1/2}$. Integration by parts gives
$$
 |\widetilde G_0(t)|\ll_j (R^4/P)^{1/2}
             (1+XR^4/P)^j |t|^{-j}.
$$
We can truncate Mellin inversion at $|t|\le P^{0.69}$ with arbitrarily large power savings because $X/P\le P^{0.68}$.

After Mellin inversion the test contains the product of the two prime polynomials twisted by the same character, multiplied by $\widetilde G_0(t)d^{it}/(2\pi)$. For each nonprincipal character, and for the principal character off $|t|\le L$, the [fourth-moment lemma](chatgpt-2026-12-19-prime-fourth.md) and Hölder bound the $L^2(dt)$ norm of the product by $O_D(QS L^{-D})$ for every fixed $D$. The continuous polynomials with measure $dy/\log y$ have the same off-central savings by repeated integration by parts after rescaling. For the principal character on $|t|\le L$, replace each prime polynomial by its continuous version with errors $O_D(Q L^{-D})$ and $O_D(S L^{-D})$ respectively by the prime number theorem with logarithmic savings and partial summation. The units restriction removes no primes here. The difference of products has $L^2$ norm $O_D(QS L^{-D})$ after increasing the savings used at the start.

Cauchy–Schwarz against the transform now gives an error $\ll_D X^{1/2}d^{-1}L^{-D}$ per test. Summing the blocks and the characters, and using duality, proves (6).


## 4. Recombination and the singular series

On each major arc the Siegel–Walfisz theorem and partial summation give
$D(a/m+\beta)=c(m)D_0(\beta)+O_D(P L^{-D})$ for any fixed $D$, with constants depending on $B,D$. Combining (6) with $|D|\le P$ and $\|F_{d,0}\|_{L^2(\mathbb R)}^2\ll X/d^2$ gives a product error of squared norm $\ll_D XP^2d^{-2}L^{-D}$ on each arc. This absorbs the at most $O(R^2)$ arcs by increasing $D$. For the model product, we can extend the integral in $\beta$ at each frequency $N$ to the entire real line. Here are details of the sampled error.

Integration by parts yields $|D_0(\beta)|\ll\min(P,|\beta|^{-1})$ and
$$
 |F_{d,0}(\beta)|\ll(dL)^{-1}\min(X,|\beta|^{-1}),
$$
by bounded variation of the rescaled density. On $R^4/P<|\beta|\le1/2$, Parseval for the Fourier coefficients at integer $N$ bounds the squared norm of this error by $O(P^2R^{-8}X/d^2)$ for each arc. The part $|\beta|>1/2$ periodizes to a bounded function of size $O(1/(dL))$ by summing $O(1/(dL|\beta|^2))$ over integer translates. It contributes $O(1/(dL)^2)$ in squared norm. The phase $e(-aN/m)$ has modulus one. Even after summing errors by the triangle inequality over $O(R^2)$ arcs the resulting power of $R$ in the first squared bound is $R^{-4}$.

The full convolution at $X\le N\le2X$ is
$$
 C_d(N)=\frac1{dL}\int_2^P g_P(\log_P((N-y)/d))\frac{dy}{\log y}
 =\frac{P}{dL^2}\left(\lambda_P\,g_P(K-\log_P d)+O(P/X)\right),
 \quad \lambda_P=\frac LP\int_2^P\frac{dy}{\log y}.
$$
Here $W=1$ throughout the integral. The arc coefficients sum to
$$
 S_R(d,N)=\sum_{m\le R} c(m)c(m/(m,d))\,c_m(N),\qquad
 c_m(N)=\sum_{a\bmod m,\ (a,m)=1}e(-aN/m).
$$
For even $N$ the full series $S_\infty(d,N)$ equals $\mathbf1_{(d,N)=1}\mathfrak S(Nd)$. Indeed its local factors are $1-c_p(N)/(p-1)$ for $p\mid d$, and $1+c_p(N)/(p-1)^2$ otherwise, with $c_p(N)=p-1$ if $p\mid N$ and $-1$ otherwise. This also checks the factor at two. For fixed $N,d$ the product converges absolutely.

For arbitrary fixed $0<\zeta<1/4$, the term at $m$ is bounded by
$O_\zeta(m^{-2+\zeta}(m,d)(m,N))$, since only squarefree $m$ contribute. Averaging the square of the absolute tail gives
$$
 \frac1X\sum_{X\le N\le2X}\sum_{d\le P^{0.96}}\frac1d
 |S_\infty(d,N)-S_R(d,N)|^2
 \ll_\zeta L\sum_{m,n>R}\frac{(m,n)^2}{(mn)^{2-2\zeta}}
 \ll_\zeta L R^{-1+4\zeta}. \tag{7}
$$
In fact, expanding $(m,d)(n,d)$ by divisors bounds its average with measure $1/d$ by $O(L\tau(m)\tau(n)(m,n))$, because a pair of divisors $u,v$ contributes at most $O(Luv/[u,v])$. The average over $N$ has the same bound without $L$, since the number of multiples of $[u,v]$ in $[1,2X]$ is at most $2X/[u,v]$. Absorb the divisor factors by starting with smaller exponents. For the last inequality write $m=ga,n=gb$ with $g=(m,n)$ and sum first over $a,b>R/g$, then over $g\le R$ and $g>R$. This argument does not assume a uniform small tail for each pair $d,N$.

By Parseval for the minor arcs in (5), the major-arc bounds and (7), for each fixed $A'>0$ we have
$$
 \sum_{\substack{X\le N\le2X\\N\ {\rm even}}}
 \sum_d d\,|B_d^U(N)-C_d(N)S_\infty(d,N)|^2
 \ll_{A'} XP^2 L^{-A'}. \tag{8}
$$
In the parameter choices first take $M>A'+3$ to absorb the dyadic blocks, then $B$ large enough for (3), (7) and the sampled tails, then the arbitrarily large logarithmic savings on the major arcs. No power saving for the major arcs is claimed.

## 5. Sharp endpoints and the quadratic statistic

For $(d,N)=1$, $\mathfrak S(Nd)$ is bounded below by a positive constant and $\sum_{d:(d,N)=1}\mathfrak S(Nd)/d\ll L$ uniformly by (4) of [the small-part note](chatgpt-2026-12-19-cofactor-cdf.md). Since $\lambda_P=1+O(1/L)$ and $g_P=g+O(1/L)$, replacing the main term of (8) by $P\mathfrak S(Nd)g(K-\log_P d)/(dL^2)$ costs $O(L^{-2}+(P/X)^2)$ in the normalized squared norm of (1), for each even $N$. The sharp count lies between the two smoothed counts, so its error is bounded by the larger absolute error. Use (8) and Markov's inequality with $A'>A+4$ to prove (1).

By partial summation in the same uniform harmonic estimate the squared norm of the main term is
$$
 \sum_{d:(d,N)=1}\frac{\mathfrak S(Nd)}{dL}g(K-\log_P d)^2
 =\int_{0.00001}^{0.96} g(K-x)^2\,dx+o(1).
$$
The implied error is uniform since $g^2$ is bounded and of bounded variation. The triangle inequality for norms proves the analogous assertion for $\sum d B_d^2/\mathfrak S(Nd)$ after normalization, by choosing a sufficiently small fixed tolerance in (1).

Finally each row yields at most three pairs, because $N\le2P^{1.68}<P^2$ for large $P$. Cofactors not coprime to $N$ cannot occur for two distinct prime indices. For the other cofactors removing the diagonal and the pairs sharing one of the quotient primes costs $O(P^{-0.04}L^2+P^{-1/2}L^2)$, exactly as in §2 of the exact gcd test. The remaining collisions have $d=\gcd(N-i,N-j)$ and are counted once each. This proves (2).

## What the estimate leaves open

The average in (8) ranges over heights at fixed cutoff. Even arbitrarily many logarithmic savings do not imply an estimate at a prescribed exceptional height. The major-arc argument here stops below the exponent $1.69$ because the fourth-moment input was proved only up to $|t|=P^{0.69}$. The interval in the statement retains a fixed margin. This note makes no claim of a stronger exceptional count than the separate, single-prime [collision argument](chatgpt-2026-12-19-collisions.md).


# One matching of sextuplets filling many common lists of short gaps

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Necessary conditions for review. No exclusion.
- **Dependencies** [Progression first moment](chatgpt-2026-12-19-smooth-layer.md) (7), or [short gaps](chatgpt-2026-12-19-short-gaps.md) (3) for the unrestricted version, [elementary upper square](chatgpt-2026-12-19-shift-anticoncentration.md) section 2. The [matching construction for pairs](chatgpt-2026-12-19-coupled-rectangles.md) motivates the last step.

## Statement

Use any of the progressions in the progression note, including $w=1$. The notation is $M=P/L$, $M_w=M/\varphi(w)$, $\rho=\varphi(N)/N$, $\sigma=\rho\varphi(w)/w$, $Z=\sigma L^2$, $H=8Z$. Each cofactor $d$ belongs to $\mathcal D_w$, in particular $w\mid d$, $(d,N)=1$ and $P^{.00001}\le d\le P^{.999998}$. A pattern is a list of six even offsets
$$
             0=h_1<h_2<\cdots<h_6<H .
$$
An occurrence consists of six indices $N-d(m+h_j)\in C_w$ such that each $m+h_j$ is a product of two distinct primes above $\sqrt P$. Each pair of those six complementary rows has exact gcd $d$ and the twelve quotient primes are distinct.

At every sufficiently large height satisfying the support hypothesis in the band, there is a single collection of more than $.00025 M_w$ occurrences, all its prime indices mutually disjoint. In this same collection the following hold, with positive absolute implied constants.

- At least $\gg Z^5$ different patterns each have $\gg M_w/Z^5$ occurrences.
- There are $\gg L$ patterns and more than $P^{.000005}$ distinct cofactors such that **every** combination of one of these patterns and one of these cofactors has at least $P^{.000001}$ occurrences in the collection. All 15 positive differences within each of these chosen patterns are different. The sets of 15 differences are also disjoint between the chosen patterns.

The conclusion applies to the smaller gap scale for $w=W$ in the progression note. For $w=1$ it applies directly to the original set $C$ from the short-gaps note without any growing-progression input.

## 1. Many disjoint sextuplets

Write $R=K-.94$, $\omega(v)=\max(v-.94,R/3)$ and $J=5R^2/9-.02R$. At fixed $d$ partition the interval of possible products, of length at most $P/d$, into half-open intervals of width $H$. In each take disjoint groups of six available products, leaving at most five. By the first moment, the total weight of the resulting groups, giving each group weight $\omega(K-t_d)$ where $t_d=\log_P d$, is at least
$$
 \frac{M_w}6\left(B(K)-5J/8-o(1)\right),\qquad
                    B(K)=.20506+.97(K-5/3).
$$
Indeed there are at most $1+P/(dH)$ intervals per cofactor if one includes a possible final singleton endpoint. The unit losses cost $O(P^{.999998})=o(M_w)$, and the other term follows by partial summation from $\sum_{d\le x,\ w\mid d,\ (d,N)=1}1/d\le(\rho\log x+O((1+\log L)^2))/w$. The expression $B(K)-5J/8$ is concave and exceeds $.030$ at both endpoints. Each group has weight at most $1.06$. Each index is used in at most three groups since it has at most three eligible cofactors, and at each cofactor the groups are disjoint. Greedy selection therefore costs at most 18 groups per choice. The displayed matching size follows since $.030/(6\cdot1.06\cdot18)>.00025$.

## 2. Sieve in one cell

For such a matching let $e_{d,\mathbf h}$ count occurrences at a fixed cofactor and pattern. Put
$$
 \nu_d=\frac{w}{\rho dL},\qquad
 \theta_{\mathbf h}=Z^{-5},\qquad
 y_{d,\mathbf h}=\frac{d Z^6}P\,e_{d,\mathbf h}.
$$
Then $\nu_d\theta_{\mathbf h}y_{d,\mathbf h}=e_{d,\mathbf h}/M_w$. We prove
$$
                 \sum_{d,\mathbf h}\nu_d\theta_{\mathbf h}y_{d,\mathbf h}^2\ll1. \tag{1}
$$
In fact (1) holds when counting all occurrences without the matching requirement.

Let $Y=P/d\ge P^{.000002}$. Sift $m$ over an interval of length $Y$ by the twelve forms
$$
                 m+h_j,\qquad N-d(m+h_j)\qquad(1\le j\le6).
$$
Use primes below $z=Y^{1/3}$. All quotient products are free of such primes. Cases where some index is a prime below $z$ cost $O(z+1)$ choices of $m$ in a cell. With $r_p$ the number of forbidden classes modulo $p$, let
$$
 S(d,\mathbf h)=\prod_p(1-r_p/p)(1-1/p)^{-12}.
$$
The Selberg upper square gives the uniform estimate
$$
 e_{d,\mathbf h}\ll S(d,\mathbf h)\frac{Y}{\log^{12}Y}
                       +Y^{2/3}(1+L)^{35} .
$$
Indeed $r_p\le12$, with equality off the prime divisors of the nonzero polynomial-size integer
$$
 Nd\Delta\prod_{a\ne b}(N-d(h_a-h_b)),\qquad
 \Delta=\prod_{a<b}(h_b-h_a).
$$
If $r_p=p$ the sifted set is empty for large $P$. Otherwise the diagonalization and radical grouping in section 2 of the shift anti-concentration note apply with twelve harmonic variables. Explicitly include all exceptional primes and all primes $\le L$ in the finite product. The mean logarithm of its squarefree divisor variable with local weights $r_p/(p-r_p)$ is $\sum r_p\log p/p\ll\log L$, so truncation at $\exp(\sqrt L)$ costs $o(1)$ in relative size. For the remaining primes the local weights dominate $\sum_{a\ge1}\tau_{12}(p^a)/p^a$ by Bernoulli's inequality. Group by the radical and extract the prime factors from the finite product as in the four-form proof. The unrestricted harmonic sum is at least $(\log z-\sqrt L)^{12}/12!$, and the omitted ordinary singular factors have product $1+o(1)$. This gives a sifting denominator $\gg (\log z)^{12}/S(d,\mathbf h)$. The square's remainder costs $O(\sum_{j<z^2}36^{\omega(j)})\ll z^2(1+L)^{35}$ by comparison with $\tau_{36}$, where $\omega(j)$ in this divisor estimate denotes the number of distinct prime factors.

Put $V(n)=\prod_{p\mid n}(1-1/p)^{-1}$ and $V_0(n)=\prod_{p\mid n,\ p\nmid Nw}(1-1/p)^{-1}$. We have
$$
 S(d,\mathbf h)\le\sigma^{-6}V(\Delta)^{12}\,
                 V_0(d)^{12}\prod_{a\ne b} V_0(N-d(h_a-h_b)). \tag{2}
$$
The local factor is at most $(1-1/p)^{r_p-12}$. For $p\mid Nw$ and $p\nmid\Delta$, the six first forms have six distinct roots, and $\sigma^{-6}$ covers the loss. All $p\mid\Delta$ are covered by $V(\Delta)^{12}$, and $p\mid d$, $p\nmid Nw$ by $V_0(d)^{12}$. At every other prime both lists of six roots are individually distinct. Each collision of one root from each list forces $p\mid N-d(h_a-h_b)$ for one ordered pair $a\ne b$. This proves (2). Because $\log Y\ge .000002 L$, the normalized $y_{d,\mathbf h}$ is thus bounded by an absolute constant times the right side of (2) without $\sigma^{-6}$, plus $o(1)$.

## 3. Averaging the possible collisions

For any fixed integer $j\ge1$ and any nonzero difference $u=h_a-h_b$,
$$
 \sum_d\nu_d V_0(d)^j\ll_j1,\qquad
 \sum_d\nu_d V_0(N-du)^j\ll_j1.
$$
To check this expand in squarefree divisors $s$ coprime to $Nw$ with coefficients $b_j(s)=\prod_{p\mid s}((1-1/p)^{-j}-1)$. Each divisor imposes one class on $d/w\bmod s$, or none if $(s,u)>1$ in the second sum. Counting in an interval with $(d/w,N)=1$ has discrepancy $O(\tau(N))$ by inclusion–exclusion. The coefficients sum to $P^{o(1)}$ for $s\le P^3$ by Mertens, and $\sum b_j(s)/s\ll_j1$. The lower cutoff $d/w\ge P^{.00001-o(1)}$ absorbs all errors by partial summation. Hölder therefore gives a bounded $\nu_d$-mean of the square of the last two factors on the right of (2), uniformly in the pattern.

Likewise $\sum_{\mathbf h}\theta_{\mathbf h} V(\Delta)^{24}\ll1$. Bound the integrand by the product of the corresponding factors for the 15 positive differences. Apply Hölder with exponent 15 and use $\sum_{1\le n\le H} V(n)^{360}\ll H$ by the same divisor expansion. Each difference value at fixed positions allows $O(Z^4)$ lists. This proves (1).

## 4. Selecting the patterns and cofactors

Both measures have bounded total mass and $\sum\nu_d\theta_{\mathbf h} y_{d,\mathbf h}>.00025$. Thus for some fixed $\lambda,\delta>0$ the cells $y_{d,\mathbf h}\ge\lambda$ have product measure at least $\delta$, by Cauchy–Schwarz after dropping the smaller cells. A positive fraction of the $\asymp Z^5$ patterns therefore have a positive bounded-below $\nu_d$-mass of such cells. Each of these patterns accounts for $\gg M_w/Z^5$ tuples of this one matching. Also a set of cofactors of $\nu_d$-mass bounded below has $\gg Z^5$ such patterns per cofactor.

Choose $\lfloor cL\rfloor$ patterns independently and uniformly from all lists for a sufficiently small absolute $c>0$. At each choice require all 15 positive differences to be distinct and to avoid those of previous choices. At most $O((1+cL)Z^4)=o(Z^5)$ possibilities are excluded, since each forbidden equality is a nontrivial linear equation and $Z\gg L^2/(1+\log L)$. For each cofactor in the last set, the probability of meeting all conditions and having all selected cells above threshold is at least $\alpha^{\lfloor cL\rfloor}$ for some fixed $\alpha>0$. By expectation some sequence meets all conditions and has common cofactor mass $\gg\alpha^{\lfloor cL\rfloor}$. Choose $c$ so this exceeds $P^{-.000004}$ for large $P$. Each cofactor has weight at most $P^{-.00001+o(1)}$, giving more than $P^{.000005}$ common cofactors. Finally every selected cell contains at least $\lambda P/(dZ^6)>P^{.000001}$ occurrences by the upper cutoff on $d$. All indices remain disjoint because the original matching has only been restricted.

These constraints on repeated lists do not yield an upper bound contradicting the required total.

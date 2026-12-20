# A fixed mask for small witness mass throughout Wall II

**20 December 2026 · proposed argument for review**

[Exact rational certificate](../../scripts/ds_certificate.py) · [Two-mark method](chatgpt-2026-12-20-two-marks.md) · [Classical terminal estimate](chatgpt-2026-12-19-first-rank.md) · [Counting with composite moduli](chatgpt-2026-12-20-mixed-exceptions.md)

## 1. Scope

Let $P\to\infty$, $L=\log P$, $M=P/L$, $I$ the odd primes through $P$ and $m=|I|$. Write $K=\log_P N$ for even $P^{5/3}\le N\le P^2$. Set
$$
 n_d(N)=\#\{\ell\in I:d\mid N-\ell\},\qquad
 W_1=\frac1P\sum_{\ell\in I}\sum_{\substack{p>P\\p\mid N-\ell}}\log p,
 \qquad b=\frac{1813}{2000}=.9065.
$$
The letter $p$ denotes a prime. Construct the discrepancy
$$
 H_K(N)=\frac1M\sum_{\substack{d\le P^b\\(d,N)=1}}a_d
              \left(n_d(N)-\frac m{\varphi(d)}\right)
$$
with one of eleven fixed coefficient arrays specified below. The only nonzero coefficients occur at primes and products of two distinct primes. We obtain
$$
 \begin{aligned}
 H_K(N)+1.034 W_1&\ge .00097-o(1)&& (5/3\le K\le1.733),\\
 H_K(N)+W_1&\ge .00050-o(1)&& (1.733<K\le2).
 \end{aligned}                                                     \tag{1}
$$
Consequently the fixed mask $\mathcal M=\{N:H_K(N)\ge .00009\}$ satisfies
$$
 \boxed{\quad \{N:W_1(N,P)\le .0004\}\subseteq\mathcal M,
                   \qquad |\mathcal M|\ll P^{.813}.\quad}          \tag{2}
$$
The inclusion holds for all sufficiently large $P$. The exponent is $2b-1$. These are statements at fixed $P$. They still allow individual exceptions. The analytic input for the terminal range is the classical completion argument in §§2–3 of the first-rank note. No stronger signed terminal hypothesis or GRH is used.

## 2. Terminal bound and upper part of the band

For bounded nonnegative piecewise affine weights $f$ with finitely many pieces, write $t_p=\log_P p$. The bound needed is
$$
 \frac1M\sum_{P^b<p\le P} f(t_p)n_p(N)
 \le\int_b^1 f(t)\frac{12}{5-K-2t}\frac{dt}t+o(1).                 \tag{3}
$$
For clarity, the starting point $.911$ in [first-rank, §3](chatgpt-2026-12-19-first-rank.md) was used in its final budget. The same proof of the dyadic estimate works from $.9065$. Indeed for $b\le t\le1-\tau$ the limiting level is $\lambda_*=(5-K-2t)/6$. One has
$$
 \lambda_*+t-1=(4t-1-K)/6\ge .626/6>0,
 \qquad K-t-2\lambda_*=(4K-t-5)/3\ge2/9 .
$$
At $\lambda=\lambda_*-\eta$ the off-diagonal exponent in that argument is
$2(\lambda+t-1)+(K-1)/2+\lambda-t=-3\eta$. The arithmetic moduli remain smaller than the prime variable, and the diagonal saving holds for fixed $\tau>0$. The resulting dyadic upper factor is $2/\lambda_*$ in the limit. Apply the estimate blockwise with the upper envelope of the weight on each doubling block, then let $\eta\downarrow0$. There are only finitely many blocks meeting jumps and their mass is $O(1/L)$ each. For $1-\tau<t\le1$ take $\tau<.004$ and use the [elementary terminal sieve, §2](chatgpt-2026-12-20-prescribed-crt.md), with total logarithmic length $\tau L$, for cost $O(\tau)+o(1)$. Let $\tau\downarrow0$. This proves (3), with uniform errors in the stated range of $K$.

In the upper part of the band take $a_p=t_p$ for $p\le P^b$ and all other coefficients zero. Summing the logarithm of $N-\ell$ over all $\ell\in I$, the [prime-power estimate, §5](chatgpt-2026-12-20-semiprime-maximal.md) makes repeated occurrences negligible. The moduli dividing $N$ contribute at most the rows $\ell\mid N$, with total normalized cost $o(1)$. Mertens gives the reference $b+o(1)$ and (3) with $f(t)=t$ gives
$$
 H_K(N)+W_1\ge K-b-6\log\left(1+\frac{2(1-b)}{3-K}\right)-o(1).
$$
The explicit expression is concave in $K$. At $K=1.733$ it exceeds $.000501$ and at $K=2$ it exceeds $.06492$. The checker verifies the required lower bound $.00050$ by rational logarithm enclosures.

## 3. The ten lower-band arrays

Use the ten cells with consecutive endpoints
$$
 5/3,\ 1.68,\ 1.69,\ 1.70,\ 1.71,\ 1.715,\ 1.720,\ 1.725,\
                 1.728,\ 1.731,\ 1.733 .
$$
Either adjacent array works at a shared endpoint. Write $[l,u]$ for the current cell, $A=34$, $h=15$, $D=A/b$ and $x_p=D t_p$. A small occurrence has $0<x_p\le h$, a medium one $h<x_p\le A$, and a terminal one $A<x_p\le D$. For a nonsmall occurrence through $D$ use cell $i<x_p\le i+1$. The verifier stores one array per $[l,u]$, all entries divided by $10^{10}$. Its decoding is as follows.

* The first two entries give $\lambda,\mu$ with $\mu\ge0$.
* For each $i=h,\ldots,33$ the next four entries give $w_i(i),w_i(i+1),B_i(i),B_i(i+1)$. Interpolate affinely. For $i=34,\ldots,37$ only the two $w_i$ entries occur, with $w_i\ge0$ and $B_i=0$.
* The remaining entries are $C_{ij}\ge0$ in lexicographic order for $h\le i\le j$ and $i+j<A$. Extend symmetrically, with zero elsewhere.

The array defining $H_K$ uses the following coefficients through $P^b$ and zero elsewhere.

| Modulus | Occurrence sizes | Coefficient |
|---|---|---|
| Prime | Small $x$ | $\lambda x+\mu x^2$ |
| Prime | Medium $x$ | $w_i(x)$ |
| Two distinct primes | Small $x,y$ | $2\mu xy$ |
| Two distinct primes | Medium $x$, small $y$ | $-yB_i(x)$ |
| Two distinct primes | Medium $x,y$ | $-C_{ij}$ |

At each row let $s$ be the sum of all small occurrence sizes, using multiplicities, and take the score
$$
 F=\lambda s+\mu s^2+
 \sum_{h<x\le D} w_i(x)
 -\sum_{h<x\le A} B_i(x)\sum_{\substack{y\le h\\x+y\le A}} y
 -\sum_{\substack{\{x,y\}\ {\rm medium}\\x+y\le A}} C_{ij}.
$$
The last sum is over unordered pairs of distinct occurrences. Every summand uses factors of this row, and factors above $D$ are ignored. All small pairs fit since $2h\le A$. Let $G$ be the expression with both pair cutoffs dropped. Then $F\ge G$ since $C_{ij}\ge0$ and $B_i\ge0$ whenever $i+1+h>A$.

## 4. Full unit-slab certificate

For a smooth row the exposed sum $s+\sum x$ lies in $[Dl,Du]$ up to $o(1)$ at the lower endpoint, repaired by increasing $s$ by $o(1)$. For a nonsmooth row it lies in $[0,D(u-1)]$ since a missing occurrence exceeds $D$. Impose the corresponding constraint and, for each fixed list of nonsmall cells, restrict $s$ to every unit slab $[j,j+1]$ with $j\ge0$ integral. Use closed unit cells for each $x$, even for the final truncated cell. This enlarges the feasible set.

Every vertex has all coordinates integral or has exactly one fractional coordinate on one of the two bounding sum faces. This follows by perturbing two interior coordinates in opposite directions. The checker visits every integral $s$ and every compatible tuple of integral endpoints. On a fractional face $z$ it takes either fractional $s$ or one fractional $x$, the latter with **any** admissible nonnegative integral $s$. More precisely, for an integral tuple of nonsmall coordinates of sum $t\le z$, either $s=z-t$ or one lower endpoint is increased by $\{z\}$ and $s=\lfloor z\rfloor-t$.

Represent each point by a random vertex of its own slab with that point as its mean. The variance of each coordinate is at most $1/4$, and each absolute covariance is at most $1/4$. Thus the lower bound on $G$ is the minimum of
$$
 G(S,\mathbf X)-\mu/4-\tfrac14
       \sum_i |B_i(i+1)-B_i(i)|
$$
over these vertices, with multiplicity in the sum. Write $L_c$ for this bound on a smooth row. In each table the verifier gives $.99999<L_c\le1$ and the nonsmooth lower bound is at least $-.034$. Since the fraction of nonsmooth rows normalized by $M$ is at most $W_1$ and $m/M=1+o(1)$,
$$
 \frac1M\sum_{\ell\in I} F(N-\ell)\ge L_c-1.034W_1-o(1).            \tag{4}
$$

## 5. Mean score and the mask

Erasing extra copies in $F$ costs $o(1)$ on average. For a small prime a deletion changes $F$ by $O(x_p)$, and for a nonsmall prime the same estimate holds since $x_p\ge h$. The prime-power bound used in §2 applies. Rows with $\ell\mid N$ cost $o(1)$ since the score is bounded and there are $O(L)$ such rows. Expanding the remaining factors gives the mean $H_K(N)$ plus the reference cost and the actual terminal contribution, up to $o(1)$. Reinstating the excluded rows for coprime moduli costs $o(1)$ by bounded absolute row weights.

The reference cost is
$$
 \begin{aligned}
 C_0={}&h\lambda+\tfrac32 h^2\mu+
 \sum_{i=h}^{33}\int_i^{i+1}
       (w_i(x)-B_i(x)\min(h,A-x))\frac{dx}{x}\\
 &-\sum_{h\le i\le j,\ i+j<A}\frac{C_{ij}}{1+\mathbf1_{i=j}}
 \iint_{\substack{i<x\le i+1,\ j<y\le j+1\\ x+y\le A}}
                  \frac{dx\,dy}{xy}.
 \end{aligned}
$$
Indeed $\sum_{p\le P^b}x_p\delta_{x_p}/(p-1)$ tends weakly to $dx$ on $[0,A]$ by Mertens, and removing $p\mid N$ costs $o(1)$ by splitting at $L^2$ and using $\sum_{p\mid N}\log p\le2L$. The pair diagonal disappears in the limiting nonatomic measure. Formula (3) bounds the terminal term by $C_1+o(1)$, with
$$
 C_1=\sum_{i=34}^{37}\frac{12}{5-u-2v_i/D}
                    \int_i^{v_i} w_i(x)\frac{dx}{x},
 \qquad v_i=\min(i+1,D).
$$
The checker encloses affine integrals by rational alternating logarithm sums through terms 23 and 24. For $i+j=A-1$ it lower-bounds the triangular integral by area times $1/(xy)$ at the centroid, valid by convexity. For all ten tables it gives
$$
                  L_c-C_0-C_1>.00097.
$$
For the first table alone the checker also verifies a gap above $.00562$. Together with (4) this proves (1). Run `python3 scripts/ds_certificate.py` to check the finite inequalities. They are separate from the analytic estimates.

Finally, the coefficients in each array obey $|a_p|\ll t_p$ and $|a_{pr}|\ll t_p t_r$. The [composite-modulus count, §3](chatgpt-2026-12-20-mixed-exceptions.md) therefore gives $O(P^{2b-1})$ heights with $|H_K|\ge .00009$ for each fixed array. Its proof only needs these weight bounds, squarefree support on primes and products of two primes, and a fixed threshold. Using only odd primes instead of all primes changes the normalized sums by $o(1)$, by the bounded divisor weights on the row $N-2$. Taking the union over the eleven arrays proves the cardinality in (2). The inclusion follows from (1) since $.00050-.0004=.00010>.00009$ and $.00097-1.034\cdot.0004>.00009$. The mask uses only moduli up to $P^b$ at the prescribed height.

## 6. A smaller cutoff near the initial height

On $5/3\le K\le1667/1000$ the [initial verifier](../../scripts/ds_initial.py) gives a separate array. Replace $b$ by $111/125=.888$, keep $A=34$, and take $h=14$, $D=A/b$. The nonsmall cells now start at $i=14$, with terminal cells $34\le i\le38$. All displayed sums in §§3–5 use the corresponding endpoints. In §2 the needed positivity is $(4t-1-K)/6\ge .885/6$ on this shorter band. The remaining terminal and prime-power estimates hold unchanged. The same full unit-slab verification gives $L_c>.99999$, $L_c\le1$, the nonsmooth lower bound $-.034$ and a cost gap exceeding $.00185$. Thus
$$
 H_K^{\rm init}(N)+1.034W_1\ge .00185-o(1),\qquad
 \#\{N:5/3\le K\le1.667:\ W_1\le.0004\}\ll P^{.776}.
$$
Indeed each such height has $H_K^{\rm init}\ge.00009$ for sufficiently large $P$, and $2b-1=.776$. This is a separate strengthening on the initial band and leaves the bound across the entire band unchanged.

## 7. Allowing the rank to vary

Both counts of small witness mass hold also for the number of **distinct even heights** admitting some real $P\in[X,2X)$ with the respective condition on $K$, replacing $P$ by $X$ on the right. To see this, cover the dyad by a fixed number of intervals $[Z,1.01Z]$. For a witness in one such interval, retain the odd indices through $Z$. The part of $W_1(N,Z)$ due to factors in $(Z,P]$ is $o(1)$ by the single top block estimate of [the prescribed-height note, §2](chatgpt-2026-12-20-prescribed-crt.md), with the upper cutoff on the modulus allowed to reach $1.01Z$. Its main term counts $O(Z/\log^2 Z)$ incidences and its power saving persists since $N\le(1.01Z)^2$. Thus
$$
 W_1(N,Z)\le1.01 W_1(N,P)+o(1)\le .000404+o(1).
$$
At size $Z$ one has $K_Z=K+O(1/\log Z)$. Select the array by the original cell of $K$. The estimates at the endpoints persist with an $o(1)$ loss. Indeed all inequalities with a strict power saving in §2 persist, the terminal integrals change by $o(1)$, and the same holds for the logarithmic lower bound just beyond 2. For the row minima this follows also by compactness. There are finitely many cell lists and the score $G$ is continuous on each closed box, so limiting points of rows meeting the sum constraints up to $o(1)$ satisfy the exact constraints. The bound on repeated powers is unchanged with an absolute constant in the upper bound on $N/Z^2$.

Since $.00050-.000404>.00009$ and the lower-band gaps suffice as well, one of the fixed arrays at size $Z$ detects the height. The composite-modulus count allows $N\le 2Z^2$, since the size restriction enters the count through the divisor bound for differences. Sum over the fixed partition and arrays. This argument does not count pairs $(P,N)$.

## 8. Details of the terminal completion

For reference, here is a direct derivation of the dyadic input used in §2. It also applies to the smaller cutoff in §6 on its specified range. Fix $\tau,\eta>0$ as in §2, put $Q=P^t$, $\lambda=\lambda_*-\eta$ and $z=P^{\lambda/2}$. Use a smooth nonnegative majorant $W$ of $\mathbf1_{[0,1]}$ of compact support with integral at most $1+\varepsilon$. Work on $Q<q\le 2Q$ with prime $q$. Rows $\ell\le z$ cost $O(z L)$ in the logarithmic sum by factoring $N-\ell$. On the other rows majorize primality by the Selberg upper square in [§2 of the prescribed-height note](chatgpt-2026-12-20-prescribed-crt.md) applied just to $\ell$, with $g(d)=1/d$ on squarefree integers, $|\lambda_d|\le1$ and
$$
 G_z=\sum_{d\le z}^{\rm sf}1/\varphi(d)\ge\sum_{n\le z}1/n\ge\log z
$$
by grouping the harmonic sum by radical. The square is one for primes above $z$. With $a$ the lcm of two divisors of the square, write $\ell=am$, so $m\equiv N\bar a\bmod q$ because $a\le P^\lambda<Q$. Poisson summation in $m$ has zero mode $P\widehat W(0)/(aq)$. Summed over the square and primes with weight $\log q$, the zero modes cost at most
$$
 \frac{P(1+\varepsilon)}{G_z}\sum_{Q<q\le2Q}\frac{\log q}{q}
 \le \frac{2(1+\varepsilon)P}{\lambda L}(\log2+o(1)).
$$

On a divisor block $a\asymp R$ the remaining terms have prefactor $P/(RQ)$ and summands
$$
 \beta_q\gamma_a \frac{RQ}{aq}\widehat W(hP/(aq))e(hN\bar a/q),
 \qquad 0<|h|\le H=10RQ P^{-1+\xi}.
$$
Here $e(x)=\exp(2\pi\mathrm i x)$, $\beta_q$ carries the prime weight, $|\gamma_a|\le3^{\omega(a)}$, and the tail is negligible by rapid decay. The smooth factors have uniformly bounded derivatives in $q/Q$ on a fixed compact neighborhood of $[1,2]$ in the positive axis. Cauchy in $q$ allows extension of the squared inner sum to all integers with a smooth nonnegative majorant, retaining the coprimality with $a$. Divide the squared error by $P^2$. Apart from $P^{o(1)}$ the new prefactor is $1/(R^2Q)$. On expansion put
$$
 a_1=gu,\quad a_2=gv,\quad (u,v)=1,\quad M_0=guv,\quad k=h_1v-h_2u .
$$
The phase is $Nk\overline{M_0}/q$. For $k=0$ one needs $(h_1,h_2)=j(u,v)$, giving $O(RH\log(2R))$ tuples after summing $O((R/g)^2 Hg/R)$ over $g$. Their normalized cost is $O(P^{t-1+\xi+o(1)})$.

Otherwise $T=N|k|/(M_0Q)$ lies between constant multiples of $P^{K-t-2\lambda}$ and $P^{K-1+\xi}$. The upper bound uses $|k|\ll HR/g$. Reciprocity gives a phase $-Nk\bar q/M_0+Nk/(M_0 q)$. Poisson summation modulo $M_0$ has prefactor $Q/M_0$. Only dual frequencies $|j|\asymp J=M_0T/Q$ of the stationary sign matter. Outside that range repeated integration by parts gives $O_A((T+|j|Q/M_0)^{-A})$ for each integral, summably negligible since $T$ exceeds a fixed positive power. The remaining integrals are $O(T^{-1/2})$ by the second derivative test. The [Weil–Estermann bound](https://royer.perso.math.cnrs.fr/publication/mr2836376/mr2836376.pdf#page=57) for the complete Kloosterman sums gives $P^{o(1)}\sqrt{M_0(j,M_0)}$. If the range is nonempty then $J\gg1$ and $\sum_{|j|\asymp J}\sqrt{(j,M_0)}\ll J\tau(M_0)$ by summing over divisors. The integer $q$ sum is therefore $\ll P^{o(1)}\sqrt{M_0 T}$, including the trivial modulus 1.

Using $O(R^2H^2)$ tuples, the normalized off-diagonal square is
$$
 \ll \frac{H^2}Q P^{\lambda+(K-1+\xi)/2+o(1)}
 \ll P^{-3\eta+5\xi/2+o(1)}.
$$
Choose $\xi$ sufficiently small after $\tau,\eta$, sum the blocks, and let $\varepsilon$ tend to zero. This proves the stated dyadic input without any distribution hypothesis on the terminal multiset.

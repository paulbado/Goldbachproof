# The six-factor lower estimate in every interval of length P, with exceptions

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 4f4cecac1c777b1546984be3714b102cb1546784 on the review branch
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Local exceptional-set estimate proposed for independent review. No exclusion of a single prescribed height.
- **Checks** [Power margins and finite divisor identities](../../scripts/local_composite_heights_20261219.py)
- **Inputs** Prime number theorem, Mertens, maximal Bombieri–Vinogradov, ordinary Dirichlet polynomial mean square, second derivative test and van der Corput differencing. For the optional prime-index extension use the Vinogradov–Vaughan bound as in [pair mean](chatgpt-2026-12-19-pair-mean.md) §2.

## 1. Statement

Use $P$ tending to infinity, $M=P/\log P$, and the critical range $5/3\le K=\log_P N\le1.68$. Take the six-factor counts $B_V,R_V$ of [composite pair cuts](chatgpt-2026-12-19-composite-pair-cuts.md). There is an absolute $c>0$ such that in **any interval of length $P$**, all but $O(P^{1-c})$ of the even integers in this range have
$$
                            B_V>.99 R_V.                         \tag{1}
$$
On the inputs of the composite pair reduction this excludes restricted support at all those good heights. This is a local count of exceptions, independent of the location of the interval. The exponent in this proof may be extremely small.

More precisely put $r(x)=\sum_{j=2}^6 R_j(x)$ in the notation of that note. For any fixed $\eta>0$, with $c=c(\eta)>0$, all but $O_\eta(P^{1-c})$ of those integers satisfy
$$
                  B_V\ge r(53)J_L(V)+r(28)J_U(V)-\eta .           \tag{2}
$$
The same proof works for any fixed positive lower cutoff exponent and fixed upper multiplicity in place of these two composite classes. We give a two-sided estimate on fixed interior rectangles. Only the lower estimate is needed in (2). Dropping the remaining strips by positivity avoids a pointwise upper estimate on their actual mass.

The main idea is to use a finite average of counts of rough **divisors** of $N-i$ in separate size ranges. This average is close to one on the index sequence at each height. Approximating it by upper sieve weights leaves a long unrestricted summation variable in each term. This gives power savings in the Fourier transform on the major arcs. The approximation is made before estimating the exceptional set, so its error can be a small fixed fraction of $M$.

## 2. Uniform averaging on the indices

Fix $z>0$ and a positive integer $k$. Let $\mathcal I$ consist of all $i\le P$ with $P^-(i)>P^z$, $2\le\Omega(i)\le k$. We can instead take one of the corresponding exact multiplicities, or just the primes above $P^z$. In each case $|\mathcal I|\ll_z M$, and in the six-factor case $|\mathcal I|/M=r(1/z)+o(1)$ by [signed pair deficits](chatgpt-2026-12-19-signed-pair-deficits.md) §2.

For any $0<2\omega<.4z$, and coefficients $|\gamma_d|\le \tau(d)^C$ for fixed $C$, we have uniformly in the height
$$
 \sum_{d\le P^{2\omega}}\gamma_d
 \left(\#\{i\in\mathcal I:d\mid N-i\}
  -\frac{\mathbf1_{(d,N)=1}}{\varphi(d)}|\mathcal I|\right)=o(M).  \tag{3}
$$
Indeed write $i=m p$ with $p$ its largest prime factor. This decomposition is unique even with repeated primes. The admissible $p$ form a prime interval ending at $P/m\ge P^z$ after fixing $m$, and $i$ is coprime to $d$. Maximal Bombieri–Vinogradov applied at $P/m$ gives arbitrary log savings for the sum of absolute errors over $d$ before the divisor weights. The price of replacing the logarithmic integral by the actual prime count in the reference term is harmless by the modulus-one bound. Sum over $m$ using $\sum_m1/m=O_z(1)$ by the Euler product over primes above $P^z$ up to $P$. For the weights, Cauchy with one copy of the absolute error as measure suffices. The trivial error for each $d$ is $O(P\tau(d)/d)$ and $\sum_{d\le P}\tau(d)^{2C+1}/d$ is at most a fixed power of $\log P$ by the Euler product. When $(d,N)>1$ both terms vanish.

For any fixed $\epsilon>0$ we now construct a nonnegative mark $Z^+(m)$ on positive integers with
$$
          \sum_{i\in\mathcal I}|Z^+(N-i)-1|\le \epsilon M         \tag{4}
$$
at every such height for all sufficiently large $P$. We may prescribe $\omega$ as small as desired, subject to (3). The mark will have the form
$$
 Z^+(m)=\frac1J\sum_{j=1}^J \frac1{A_j}
       \sum_{\substack{P^{a_j}<f\le P^{2a_j}\\ f\mid m}}
                 \sum_{\substack{l\mid f\\ l\le P^{a_j/2}}}\lambda_{j,l},
 \qquad |\lambda_{j,l}|\le1,\quad 2a_j\le\omega,                    \tag{5}
$$
with $J$ and all $a_j>0$ fixed and $A_j$ bounded above and below by positive constants. The coefficients and normalizing constants are independent of $N$.

Choose a large fixed integer $D$, let $s=8(D+1)$ and $\beta_j=a_j/s$. Put $a_1=\omega/2$ and $a_{j+1}=\beta_j/4$. In the $j$th interval of (5), first use the exact condition $P^-(f)>P^{\beta_j}$ in place of the divisor sum. Write $\mathcal F_j$ for this rough class and $A_j=\sum_{f\in\mathcal F_j}1/f$. Mertens gives $A_j\gg1$ from primes alone and $A_j\ll_s1$ by the Euler product on the prime support $(P^{\beta_j},P^{2a_j}]$. The supports for different $j$ are disjoint.

Write $Z_j(m)=\sum_{f\in\mathcal F_j,\ f\mid m}1$. Equation (3) gives $\sum_i Z_j(N-i)=A_j|\mathcal I|+o(M)$, since primes dividing $N$ in the support have negligible reciprocal sum and $\varphi(f)/f=1+o(1)$ uniformly. The same argument gives $\sum_i Z_j(N-i)Z_{j'}(N-i)=A_j A_{j'}|\mathcal I|+o(M)$ for $j\ne j'$. For the diagonal the mean in units of $M$ is $O_{z,s}(1)$, since
$$
 \sum_{f,g\in\mathcal F_j}\frac1{[f,g]}
 \le\prod_{P^{\beta_j}<p\le P^{2a_j}}\left(1+\sum_{h\ge1}\frac{2h+1}{p^h}\right)
 \ll_s1 .
$$
The coefficient at a given least common multiple in (3) is at most $\tau(d)^2$. Consequently the mean absolute error of $J^{-1}\sum_j Z_j/A_j$ against one, in units of $M$, is $O_{z,s}(J^{-1/2})+o(1)$ by Cauchy. The constant before $J^{-1/2}$ is independent of the scale exponents. Take $J$ sufficiently large after $D$.

## 3. An upper approximation with a free variable

Fix one scale and omit $j$. Put $y=P^\beta$. Split primes up to $y$ into bands
$$
       \mathcal P_h=(y^{2^{-h-1}},y^{2^{-h}}]\cap\{\text{primes}\},
                 \qquad h\ge0.
$$
Only finitely many are nonempty. In each band use the inclusion-exclusion sum over squarefree divisors of $f$ made from at most $r_h=2(D+h)$ primes there. If $f$ has $n_h$ distinct prime factors in the band then this sum is one for $n_h=0$ and $\binom{n_h-1}{r_h}$ otherwise. The product of these sums, denoted by $U(f)$, is nonnegative and majorizes the roughness indicator. Its expansion is exactly the inner sum of (5) with coefficients $0,\pm1$ since
$$
             \sum_{h\ge0}2^{-h} r_h=4(D+1)=s/2 .
$$

We claim that the excess of this majorant on the scale has arbitrarily small total mass with weight $1/\varphi(f)$ as $D\to\infty$ after the height limit. For squarefree $l\le P^{a/2}$ we have
$$
 \sum_{\substack{P^a<f\le P^{2a}\\ l\mid f}}\frac1{\varphi(f)}
       =c_0 a\log P\,g(l)+O(P^{-a+o(1)}),
\quad
 c_0=\prod_p(1+1/(p(p-1))),\quad
 g(l)=\prod_{p\mid l}\frac{p}{p^2-p+1}.                            \tag{6}
$$
Indeed expand $f/\varphi(f)=\sum_{e\mid f}\mu^2(e)/\varphi(e)$ and sum $1/f$ over multiples of $[e,l]$. The harmonic error is $O(P^{-a})$ per $e\le P^{2a}$ before its weight, also for $[e,l]>P^a$. Extending the main sum beyond $P^{2a}$ costs $O(P^{-2a+o(1)})$ since $[e,l]\ge e$. The Euler factors give (6).

The excess of $U$ over the exact indicator is at most
$$
                  \sum_h \binom{n_h}{r_h}\prod_{j\ne h} U_j(f)
$$
where $U_j$ denotes the corresponding band factor. This follows by telescoping, taking the other factors at their upper values. Each summand expands on divisors at most $P^{a/2}$. The number of bands to retain is $O(\log\log P)$, so (6) evaluates their total up to $o(1)$ using independent divisibilities of probabilities $g(p)$ and the multiplier $c_0 a\log P$. In each band the sum of these probabilities is bounded by an absolute constant $C$, and the probability of no factor is bounded below by an absolute $c_1>0$ by Mertens and $g(p)\le2/3$. The mean of the binomial term is at most $C^{r_h}/r_h!$. The mean of $U_h$ exceeds the no-factor probability by at most this same bound. Thus with $E_D=c_1^{-1}\sum_{h\ge0}C^{r_h}/r_h!$ the total excess is
$$
 \le c_0 a\log P\,\prod_{p\le y}(1-g(p))\exp(E_D) E_D+o(1)
 \ll s \exp(E_D) E_D+o(1).
$$
Here $s E_D\to0$. The constant is independent of the chosen scale for fixed parameters in the limit.

Apply (3) with coefficients $U(f)-\mathbf1_{\mathcal F_j}(f)$ on the indicated interval, bounded by $\tau(f)+1$. They are nonnegative, so dropping the condition $(f,N)=1$ on the reference only enlarges the error estimate. Dividing by $A_j$ and averaging over scales proves (4), first choosing $D$, then $J$, and finally taking $P$ sufficiently large. This step does not apply the fundamental lemma to the unknown pair incidences.

## 4. Interior boxes and a centered local Fourier sum

Fix a real center $X$ with $K_0=\log_P X$ in the critical range and put $T=K_0-1$. We consider integer heights $|N-X|\le P$. A fixed prime rectangle has exponent coordinates $u=\log_P r,v=\log_P q$ satisfying
$$
        1/2<u<v<1-\tau,\quad u+v<K_0-\tau,\qquad
        v\le T\quad\text{or throughout the box}\quad v\ge T+\tau ,
$$
for a fixed positive $\tau<.01$. The first alternative is also throughout the box. The labels $r,q$ carry arbitrary coefficients $a_r,b_q$ of modulus at most one, fixed throughout the height window. Put
$$
          F(m)=\sum_{r,q}a_r b_q(\mathbf1_{rq\mid m}-1/(rq)).
$$
On the relevant interval $|F|\ll1$ since $m\asymp X$ and Mertens bounds the reciprocal sums. We will show that for any fixed $\epsilon>0$
$$
     \left|\sum_{i\in\mathcal I}F(N-i)\right|\ll \epsilon M          \tag{7}
$$
outside $O_\epsilon(P^{1-c})$ heights in this window, for some $c>0$ depending on the parameters. The implied constant on the left comparison is absolute. Use $Z=1$ in the lower range $v\le T$ and $Z=Z^+$ in the upper range, taking $\omega<\min(.1z,\tau/4)$ in (4). By (4) it suffices to prove the analogous bound with $F$ replaced by $ZF$.

Let $w$ be smooth with compact support and equal to one on $[-2,2]$. With $e(x)=\exp(2\pi i x)$ put
$$
 \widehat F(\alpha)=\sum_{m\ge1}w((m-X)/P)Z(m)F(m)e(\alpha m),
 \qquad D(\alpha)=\sum_{i\in\mathcal I} e(\alpha i).
$$
The pointwise divisor bound in (5) gives $\int_0^1|\widehat F|^2\ll P^{1+o(1)}$. Our major-arc assertion is that for some fixed $\rho>0$ and all sufficiently small fixed $\delta>0$,
$$
 \widehat F(a/d+\theta)\ll P^{1-\rho}
       \quad ((a,d)=1,\ d\le P^\delta,\ |\theta|\le 2P^{-1+\delta}). \tag{8}
$$
We prove this at the given $X$ using ordinary mean squares and cancellation on unrestricted integer variables. In particular, the prime labels need no distribution hypothesis for this step.

For the positive divisibility term in $F$ (before its reciprocal subtraction), write $m=brqf$, where in the upper case $f$ carries the coefficient from (5) and in the lower case $f=1$. The factors of $f$ are smaller than both prime labels, so the joint divisibility is exactly divisibility by $rqf$. Work on dyads $r\asymp R=P^u,q\asymp Q=P^v,f\asymp Y=P^y$ (put $Y=1$ for the lower case). All scale inequalities allow $O(1/\log P)$ at endpoints. Insert a smooth compactly supported factor $\psi(b/B)$, $B=X/(RQY)$, equal to one on every required value, with support in $(1/32,4)$. In particular $B\ge P^{\tau/2}$.

Use Mellin inversion of $G(x)=w((x-X)/P)e(\theta x)$ with measure $dx/x$. Its transform has modulus $O(P/X)$ and can be truncated at $|t|\le P^{T+2\delta}$ at arbitrary power savings by integration by parts. The extra oscillation costs at most $O(P^\delta)$ per rescaled derivative. Split $r,q,f,b$ into residue classes modulo $d$ to freeze the rational phase. Sums over these classes cost at most $P^{4\delta}$ when taken absolutely. After dividing the four polynomials by their respective lengths, the Mellin integral carries a common factor $O(P)$.

For $|t|\le P^{t_0}$, where $t_0=.1$ below and $t_0=\tau/10$ above, replace the $b$ polynomial in each class by the integral of $\psi(x/B)x^{it}$ divided by $d$. Euler summation costs $O(1+|t|)$ before normalization. The integrated error relative to $P$ is
$$
                    O(P^{2t_0+4\delta+o(1)}/B).
$$
Since $B$ has exponent at least $.32$ below and at least $\tau/2$ above, this saves a power in both cases. The continuous term extends to all $t$ since the Mellin transform of $\psi$ decays rapidly. Summing the classes of $b$ in the main term gives $\mathbf1_{d\mid f}$ since the prime labels exceed $d$. Inverting back and changing variables in the integral gives, after assembling blocks,
$$
     \left(\sum_{q,r}\frac{a_r b_q}{qr}\right)
       \sum_f \frac{\lambda(f)\mathbf1_{d\mid f}}f\int G(x)\,dx,     \tag{9}
$$
where $Z(m)=\sum_{f\mid m}\lambda(f)$. The reciprocal subtraction in $F$ has exactly this main term. Indeed apply Euler summation directly in each class to $\sum_{b\ge1}G(bf)e(abf/d)$, with cost $O(d(1+P^\delta))$ per $f$. The total is $O(P^{\omega+2\delta+o(1)})$. Centering before inserting the mark handles all nonprimitive $f$ with $d\mid f$.

## 5. The remaining Mellin frequencies

Write $P^{t_0}< |t|\le P^{T+2\delta}$ after taking $t_0=.1$ below, $\tau/10$ above. For a Dirichlet polynomial with coefficients $O(P^{o(1)})$ in a fixed multiple of the length $L_0$, divided by $L_0$, its squared integral over $|t|\le H$ is $O(P^{o(1)}(1+H/L_0))$. This follows by expanding the square and bounding the off-diagonal integrals by $O(L_0/|m-n|)$ before normalization. Residue restrictions preserve this bound.

**Lower boxes.** Here $B=P^{w_0}$ with $w_0=1-T+m_0$ and $m_0=2T-u-v\ge0$ up to endpoint errors. Thus $w_0\ge.32+m_0$ and $m_0\le.36$. On the full $t$ interval Cauchy and the mean square for the two prime polynomials lose at most $P^{m_0/2+2\delta+o(1)}$. Up to $|t|\le P^{.5}$ they lose only $P^{o(1)}$.

On a residue class of $b$ the phase is $t\log(b)/(2\pi)$ on an interval of scale $Z_0=B/d$ in the progression variable. Derivatives of order $j$ have size comparable to $|t|Z_0^{-j}$. After division by the class length the second derivative bound is
$$
             \ll |t|^{1/2}/Z_0+|t|^{-1/2}.
$$
The third derivative bound when $1\le |t|\le Z_0^3$ is
$$
             \ll |t|^{1/6}/Z_0^{1/2}+|t|^{-1/6}.
$$
For the latter take a van der Corput differencing length comparable to $Z_0 |t|^{-1/3}$ and use the second derivative bound on each difference, which has second derivative of size $\asymp |t|h/Z_0^3$ at shift $h$. These estimates apply on all subintervals using the full scale for normalization, and partial summation allows $\psi$. Division by $B$ in lieu of $Z_0$ only improves them.

For $|t|\le P^{.5}$ the second derivative bound saves a fixed power, since $.25<.32$ and $|t|\ge P^{.1}$. Above $P^{.5}$ if $m_0\ge .05$, the two terms in the second derivative estimate after the mean-square cost have exponents at most $.02-m_0/2$ and $m_0/2-.25$ up to $O(\delta)+o(1)$. Both are strictly negative. For $m_0<.05$ use the third derivative bound, whose two corresponding exponents are at most $.68/6-.32/2$ and $.05/2-.5/6$ up to the same losses. Also $.68<3\cdot.32$. All margins allow the additional $4\delta$ for residue classes by choosing $\delta$ sufficiently small.

**Upper boxes.** Take a scale in (5) with exponent $a_*=a_j$. Group the $b$ and $r$ polynomials. Their product has divisor-bounded coefficients and length $BR=X/(QY)$ with exponent at least $T+\tau-\omega$ up to endpoint errors. Also $Q\gg P^{T+\tau}$. The two mean squares for $br$ and $q$ therefore cost only $P^{o(1)}$ after Cauchy.

It remains to save a power on the $f$ polynomial over each of its residue classes. In its expansion in (5) fix $l\le P^{a_*/2}$ and write $f=ln$. The progression for $n$ is empty or one class modulo $d/(d,l)$, on a scale $Z_0\ge P^{a_*/2-\delta+o(1)}$ in the progression variable. The upper and lower cutoffs and the dyadic block specify one subinterval. We use the elementary fact that the sum of $e(t\log f/(2\pi))$ on this progression is $O(Z_0 P^{-\rho_*})$ for some fixed $\rho_*>0$, uniformly for $P^{\tau/10}\le|t|\le P$ and $\delta<a_*/6$.

Here is one proof of the fact. Set $\sigma=a_*/4$ so $Z_0\ge P^\sigma$. At any derivative stage the phase is a log phase or a repeated positive-shift difference on this scale, with effective parameter $T_*$, initially $|t|$. Its second derivative has fixed sign and size comparable to $T_*/Z_0^2$, by integrating the corresponding derivative of the original logarithm. If $T_*\le Z_0$, the second derivative test gives normalized cost $O(Z_0^{-1/2}+T_*^{-1/2})$. Otherwise difference with length $\lfloor Z_0^{1/2}\rfloor$. Shifts below $Z_0^{1/4}$ have total normalized cost $O(Z_0^{-1/4})$ in the squared bound. Each other shift $h$ replaces the parameter by $T_* h/Z_0$, bounded below by $Z_0^{1/4}$ and above by $T_*Z_0^{-1/2}$. After at most $\lceil 2/\sigma\rceil+1$ differences the second derivative step applies, always with parameter at least $\min(P^{\tau/10},Z_0^{1/4})$. The finitely many square roots leave a fixed power saving. The same reasoning with zero extension works on a shortened interval. All shifted arguments of the phase in the nonempty intersections remain on the original scale.

Summing $O((Y/l)P^{-\rho_*})$ over $l$ and dividing by $Y$ costs only a logarithm in addition to the saving. The parameter $\rho_*$ can be chosen independently of $\delta$ under the stated upper bound. Since the number of scales is fixed, choose $\delta$ sufficiently small to absorb all $4\delta$ losses in every scale. All dyads and divisor factors contribute $P^{o(1)}$. This proves (8).

## 6. Minor arcs and passage to the composite count

Outside the arcs in (8), Dirichlet approximation gives $a/d$ with $P^\delta<d\le P^{1-\delta}$ and $|\alpha-a/d|\le1/d^2$. In the composite case,
$$
                             |D(\alpha)|\ll P^{1-\delta/2+o(1)}   \tag{10}
$$
for $\delta<z$. To see this ignore indices with a repeated prime, at cost $O(P^{1-z})$ by summing $P/p^2$. At each multiplicity $j\ge2$ sum over ordered prime factors above $P^z$, dividing by $j!$ and allowing repetitions at the same cost. Isolate the first prime and group the others, whose coefficients are bounded by $j!$. In dyads $m\asymp Y,n\asymp Z_1$ with $YZ_1\le P$, $Y,Z_1\gg P^z$, use Cauchy in $m$ and expand the square in $n$. The product cutoff $mn\le P$ leaves a single interval of $m$ after fixing the two $n$ variables. The squared bound is at most
$$
  \ll_j YZ_1\left(Y+
         \sum_{1\le h\le 2Z_1}\min(Y,\|h\alpha\|^{-1})\right)
  \ll_j (YZ_1)^2 (\log P)\left(\frac1Y+\frac1{Z_1}+\frac1d+
                                           \frac d{YZ_1}\right).
$$
For the last inequality split into intervals of length at most $d/2$, in which the fractional parts are $1/(2d)$-separated. This proves (10) after summing dyads. For the optional prime index set use the cited Vinogradov–Vaughan estimate with $\delta$ small enough, removing primes below $P^z$ trivially for the cutoffs here.

By Parseval on all integer shifts,
$$
 \sum_{|N-X|\le P}\left|\sum_{i\in\mathcal I}Z(N-i)F(N-i)\right|^2
                   \le \int_0^1|\widehat F(\alpha)D(\alpha)|^2\,d\alpha .
$$
On the major arcs this is bounded by $O(P^{3-2\rho})$ by (8) and the squared integral of $D$. On the complement it is $O(P^{3-\delta+o(1)})$ by (10) and the squared integral of $\widehat F$. Chebyshev and (4) give (7), with $c$ chosen smaller than $\min(2\rho,\delta)$.

Finally, for an interval in the statement take $X$ in its intersection with the critical range. On this window $K=K_0+o(1)$. Choose a sufficiently fine fixed mesh on the exponent square, keeping only boxes in the interior of each of the two regions, separated also from the diagonal, with $v<T-\tau$ or $v>T+\tau$. These retain the same classification at every height in the window. The omitted **predicted** mass is $O(\tau+\text{mesh width})+o(1)$ by Mertens, since only finitely many line strips are lost and the limiting reciprocal density is bounded. Within each retained rectangle use a constant lower bound for the kernel, losing the same order by its Lipschitz bound. Apply (7) with both prime coefficients equal to one and the appropriate index set, first choosing the mesh and then $\epsilon$ sufficiently small depending on $\eta$. There are boundedly many rectangles. All actual omitted contributions are nonnegative. This proves (2) with one power saving for the window. The bounds for the reference constants in composite pair cuts give $r(53)J_L+r(28)J_U\ge R_V$. Since $J_V\ge(\log(5/3))^2/6-o(1)$ by the floor on the triangle through $5/6$, we have $R_V>.5$ for sufficiently large $P$. Taking $\eta=.004$ gives (1).

This controls the lower test for $B_V$ directly, whether or not smoothness holds. For the count of heights with restricted support the [collision argument](chatgpt-2026-12-19-collisions.md) §4 already gives a stronger numerical exponent on its own inputs. The exceptional set here can still contain a prescribed failure. The proof uses an average over the heights in each window and supplies no bound for the particular height chosen by a first-failure argument.

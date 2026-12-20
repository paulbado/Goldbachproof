# A local exceptional set of square-root size under Dirichlet GRH

**Wall II · 20 December 2026 · analytic proposal for independent review**

[Original deficit](chatgpt-2026-12-20-residual-band.md) · [Four factors](chatgpt-2026-12-20-four-factor-deficit.md) · [Previous local estimate](chatgpt-2026-12-20-local-shift.md) · [GRH input](https://github.com/openai/math/blob/main/lean/docs/384.md)

[Finite arithmetic checks](../../scripts/square_root_windows_20261220.py) cover denominator extraction, the residue-class discrepancy and sparse orthogonality. They do not verify the GRH estimates, the Fourier argument or the asymptotic conclusion.

## 1. Statement

We use GRH for primitive Dirichlet characters, including the conductor one case, explicitly as an input. Nothing in the proof requires a hypothesis on elliptic curves or on the abc conjecture. We use the usual additive large sieve, the local partial fraction formula and unit interval zero count for Dirichlet L-functions. The argument below has not been formalized.

Fix $0<b<1$, a positive integer $m$, and $0<c<d<1$. Write $L=\log P$, $M=P/L$, $t_q=\log_P q$. For primes $q$ put
$$
 \mathcal Q=(P^c,P^d],\qquad
 D_{=m}=\frac1M\sum_{\substack{1<i\le P,\ \Omega(i)=m\\P^-(i)>P^b}}
       \sum_{q\in\mathcal Q} t_q(1/q-\mathbf1_{q\mid N-i}).
$$
Here $\Omega$ counts with multiplicity. For any fixed $A>0$ and **every** interval $I$ of $H$ consecutive integers in $[P^{5/3},P^2]$, $1\le H\le P$, the proposed estimate is
$$
 \boxed{\quad\#\{N\in I: |D_{=m}|>L^{-A}\}
             \ll_{A,b,c,d,m}\sqrt H\,L^{C_A}.\quad}                  \tag{1}
$$
The finite exponent may also depend on the fixed parameters. There is no lower bound on the window length in (1). The trivial bound $H$ can be better on very short windows.

In particular, outside one set of this size, the **entire** $D_6(.074)$ of the residual-band note and the four-factor deficits of the linked note are $O_A(L^{-A})$, throughout $5/3\le K\le2$. Take a finite union over the multiplicities and intervals. No distribution estimate from the project is needed in (1). For $m=1$ the missing primes $\le P^b$ are negligible. Thus the prime excess $V$ on $(P^{2/3},P^{1-10^{-5}}]$ is also $O_A(L^{-A})$ off this set. Using **in addition** §7 of [two frequencies](chatgpt-2026-12-19-v-two-frequencies.md), for all sufficiently large $P$ the even heights off the set satisfy
$$
 W_1>.1496,\qquad
 W_1=\frac1M\sum_{\ell\le P,\ \ell\ {\rm prime}}\ 
                    \sum_{q>P,\ q\mid N-\ell}t_q .
$$
For example $H=\lceil P^{1/10}\rceil$ gives $O(P^{1/20}L^{C_A})$ possible exceptions in each such interval. For any fixed $0<\theta\le1$ and $H\asymp P^\theta$ with $H\le P$ the exceptional fraction is $O(P^{-\theta/2}L^{C_A})$. The bound allows an isolated failure at a prescribed height.

## 2. Reduction to one box

Use $\ll_*$ to allow a fixed power of $L$, increasing from line to line. Count ordered tuples and divide by $m!$. The tuples with repetitions cost $O_m(P^{1-b})$ by summing $P/p^2$. Discard products $\le P/L^B$ and partition each factor above $P^b$ into intervals of ratio $1+L^{-B}$ with $B>A+5$. Retain full boxes inside the product range. Boundary products cost $O_m(P/L^B+1)$ by integer counting, since any integer has at most $m!$ representations here. The weight in the deficit is uniformly bounded by the complement logarithm and Mertens. There are $L^{O(1)}$ boxes.

In one box $\mathcal B=\prod_j I_j$ write $a(n)$ for the number of ordered tuples of primes with product $n$, and $X$ for the product of the upper endpoints. Thus $P/L^B<X\le P$ and the support lies in $[X/2,X]$ for large $P$. Define
$$
 g(s)=\mathbf1_{1\le s\le P^2}\sum_{q\in\mathcal Q,\ q\mid s} t_q,\qquad
 \mu_P=\sum_{q\in\mathcal Q}t_q/q,\qquad
 g_0(s)=g(s)-\mu_P
$$
on the interval from $\min I-\lfloor P\rfloor$ to $\max I-1$, and put $g_0=0$ elsewhere. Its support has length at most $2P$ and $|g_0|\ll1$. The box construction, including its model below, is independent of the height. For a set of $Z$ heights in $I$ and arbitrary complex weights $|\epsilon_N|\le1$ there, we will show
$$
 \left|\sum_N\epsilon_N\sum_n a(n)g_0(N-n)\right|
   \ll_* P H^{1/4}\sqrt Z + P^{1-\kappa}Z                              \tag{2}
$$
for a fixed $\kappa>0$ depending on $1-d$. Taking the exceptional heights and signs, summing over boxes and absorbing the smaller errors gives (1).

## 3. A Fourier estimate on a short arc

Write $e(u)=\exp(2\pi\mathrm i u)$ and use the positive sign for the Fourier sum. Put $R=\lfloor H^{1/4}\rfloor$. We construct functions $F_v(x)$ supported in the product range with supremum plus total variation
$$
                  \|F_v\|_{\rm BV}\ll_*1/v .
$$
For the Ramanujan sum $c_v(n)=\sum_{a\bmod v}^* e(an/v)$ set
$$
 B_R(n)=\sum_{v\le R} F_v(n)c_v(n).
$$
The required local estimate, uniform in the arc centre, is
$$
 \int_{\|\alpha-\gamma\|\le1/H}
       |\widehat a(\alpha)-\widehat B_R(\alpha)|^2\,d\alpha
       \ll_* P/\sqrt H .                                               \tag{3}
$$
We can assume $H$ exceeds an absolute constant, since otherwise (2) is trivial.

### Multiplicative transforms

For an interval $J\subset[Y/2,Y]$ of a factor, a character $\chi\bmod v$ with $v\le\sqrt P$ and $|u|\le P^2$, GRH gives
$$
 \sum_{p\in J}\chi(p)p^{\mathrm i u}
   -\mathbf1_{\chi=\chi_0}\int_J x^{\mathrm i u}\frac{dx}{\log x}
       \ll_* \sqrt Y .                                                  \tag{4}
$$
We may omit any bounded number of primes from the sum. To see (4), smooth each endpoint on scale one at cost $O(1)$ for primes. Use Mellin inversion of the cutoff divided by $\log x$ against $-L'/L(s-\mathrm i u,\chi)$, initially with real part two. The cutoff transform at $s=\sigma+\mathrm i w$ is $O_j(Y^\sigma(1+|w|)^{-1}(1+|w|/Y)^{-j})$ by integration by parts. Move to $\sigma=1/2+1/L$. The principal pole gives the integral. On this line the logarithmic derivative is bounded by a power of $\log(P(2+|w|))$ by the local partial fraction formula, GRH and the unit interval zero count. Indeed all nearby zero denominators have modulus at least $1/L$. The same bound holds on the horizontal edges at sufficiently large ordinates with the pole separated. The missing Euler factors for imprimitive characters cost a logarithmic power. The integral therefore costs $\ll_*\sqrt Y$. Higher prime powers cost $\ll_*\sqrt Y$ as well.

For a product of factor measures use multiplicative convolution, the pushforward under multiplication. If each factor is a nonprincipal twisted prime measure, or each is the difference of the prime measure and $dx/\log x$ on its interval, the transform of the convolution $\sigma$ satisfies
$$
 |\mathcal M\sigma(u)|=\left|\int x^{\mathrm i u}d\sigma(x)\right|
             \ll_*\sqrt{X'}\qquad (|u|\le P^2),
$$
Here $X'$ is a scale at least as large as the product of the remaining upper endpoints, with every possible remaining product in $[X'/2,X']$. The total variation of the measure is $\ll_* X'$.

For $1\le D X'\le 10P$ we use
$$
 \int_{-D}^D\left|\int e(\beta x)\,d\sigma(x)\right|^2d\beta
                  \ll_* DX' .                                          \tag{5}
$$
Here are details for the change of transform. Rescale to $y=x/X'$ and multiply the test by a fixed smooth cutoff supported in $(1/4,2)$ equal to one on $[1/2,1]$. Its transform in $\log y$ for the test $e(\beta X'y)$ decays as $O_j(|u|^{-j})$ for $|u|\ge100(1+DX')$ by nonstationary integration by parts. Truncate at $T=100(1+DX')L^2$, which is below $P^2$ for large $P$. The tail through $P^2$ is $\ll_*\sqrt{X'}$ in absolute value by (4), and farther out use total variation. The truncated transform represents a density in $\log y$ with squared norm $\ll_* T X'$ by Plancherel. Returning to $dx$ on the support of the cutoff costs a factor $O(1/X')$ in squared norm. Additive Plancherel on the entire line now gives (5).


### The rational phase and the density

Fix a reduced $a_0/v$ with $v\le\sqrt H$ and write $\Delta=3/(v\sqrt H)$. For each tuple read its prime coordinates in order, starting with denominator $v$. Whenever the current prime divides the current denominator, fix that prime and divide the denominator by it. In the other branch exclude the primes of the current denominator from that coordinate. Branches are disjoint. Only $O_{b,m}(1)$ leaves occur, since all primes considered exceed $P^b$. If the extracted product is $h$, the remaining denominator is $r=v/h$, the unfixed factors are units modulo $r$ and we use $X'=X/h$ as the scale. The product of the unfixed upper endpoints is at most $X/h$ since each fixed prime lies below or at its original upper endpoint. At least one factor remains since $h\le\sqrt P<X/2$.

On the units modulo $r$ expand $e(a_0 n/r)$ in characters. The principal coefficient is $\mu_{\rm Mob}(r)/\varphi(r)$ and the sum of the absolute coefficients is at most $\sqrt{\varphi(r)}$ by orthogonality. For each remaining coordinate let $\pi_j$ be the counting measure on the allowed primes and let $\lambda_j$ be $dx/\log x$ on the original interval. Split the principal product into the residual $\mathop{*}_{j}(\pi_j-\lambda_j)$ and the difference
$$
 w(x)\,dx=\mathop{*}_{j}\pi_j-\mathop{*}_{j}(\pi_j-\lambda_j).
$$
Every term of this difference contains at least one continuous coordinate. Each such term has density of BV norm $\ll_*1$. Indeed fix all but one continuous coordinate, whose argument is scaled by the product $s$ of the others. The scaled density has BV norm $O(1/s)$, and the integrals of $1/x$ against the other positive factor measures are bounded. Define
$$
 F_v(x)=\sum_{\rm leaves}\frac{\mu_{\rm Mob}(r)}{h\varphi(r)}w(x/h).
$$
This is independent of $a_0$ and has the asserted BV bound because $hr=v$. The model for $v=1$ uses the same definition.

For the other terms apply (5) with $D=h\Delta$ and change variables back. If $DX'<1$, use (5) at $1/X'$. In fact $DX'=\Delta X\gg L^{-B}$, so this adjustment costs only logarithmic factors. After summing character coefficients the squared error per leaf is
$$
 \ll_* r\Delta X/h \le v\Delta X .
$$
This proves
$$
 \int_{-\Delta}^{\Delta}\left|\widehat a(a_0/v+\beta)
              -\int F_v(x)e(\beta x)\,dx\right|^2 d\beta
      \ll_* P/\sqrt H .                                               \tag{6}
$$

### Comparison on the original arc

Dirichlet approximation supplies $v\le\lfloor\sqrt H\rfloor$ with $\|\gamma-a_0/v\|\le 2/(v\sqrt H)$. The arc in (3) is inside the one in (6). For $v>R$ the full squared norm of the integral in (6) is $\ll_*P/v^2$ by Plancherel. For $v\le R$ match it with the term of $\widehat B_R$ at frequency $-a_0/v$. For $|\beta|\le1/2$ the discrepancy between the sum of $e(\beta n)$ over any interval and the corresponding integral is $O(1)$ by the geometric sum formula, since $1/(e(\beta)-1)-1/(2\pi\mathrm i\beta)$ is bounded. Partial summation gives discrepancy $\ll_*1/v$ for this weighted term.

For any other reduced centre of denominator $u\le R$ the distance from any point on the original arc is at least $1/(2uv)$ for sufficiently large $H$. This follows from rational separation and $3u/\sqrt H=o(1)$. Summing the reciprocal distances for a given $u$ costs $O(uv+u\log(2u))$ by spacing within that denominator. The BV bound and partial summation therefore bound all other terms pointwise by $\ll_* Rv\ll H^{3/4}$ up to logarithms. Their squared integral on the original arc is $\ll_* H^{1/2}\le P/\sqrt H$ up to logarithms. This proves (3).

## 4. From local energy to the exceptional set

Let $T(\alpha)=\sum_N\epsilon_N e(N\alpha)$. After translating the frequencies into $[0,H]$, which preserves absolute values, the one-dimensional Sobolev inequality on a partition into $H$ arcs $J$ gives
$$
 \sum_J\sup_J|T|^2\ll H\int|T|^2+H^{-1}\int|T'_{\rm shifted}|^2
                       \ll HZ .
$$
By (3), Cauchy and $\|\widehat g_0\|_2\ll\sqrt P$, the contribution of $a-B_R$ to (2) is $\ll_*P H^{1/4}\sqrt Z$.

### Small denominators

Put $V_0=P^{(1-d)/4}$, decreasing its exponent to $c/2$ if needed. For $v\le\min(R,V_0)$ the moduli $q\in\mathcal Q$ are coprime to $v$. On any subinterval of $[1,P]$ we have, uniformly in $N\in I$,
$$
 \left|\sum_n c_v(n)\big(\mathbf1_{q\mid N-n}-1/q\big)\right|\le 2v^2.
$$
Indeed for each of the $v$ residue classes modulo $v$ the count differs from its reference by at most two by the Chinese remainder theorem, and $|c_v(n)|\le v$. Hence partial summation gives total cost $\ll_* ZP^d V_0^2$, a power saving over $PZ$.

### Larger denominators

Group the remaining denominators into dyads $V<v\le2V$, truncating at $R$. Put
$$
 U_v(\beta)=\sum_n F_v(n)e(-\beta n),\qquad
 |U_v(\beta)|\ll_*V^{-1}\min(P,1/\|\beta\|).
$$
By Fourier inversion the contribution on this dyad is bounded by
$$
 \int_0^1\sum_{v,a}^*
 |U_v(\beta)|\ |\widehat g_0(-a/v-\beta)|\ |T(a/v+\beta)|\,d\beta .
$$
The translated fractions are still separated by $1/(4V^2)$. The additive large sieve bounds the sum of the squared $g_0$ transforms by $O((P+V^2)P)=O(P^2)$. For the other factor include all numerators and use orthogonality:
$$
 \sum_{v,a}^*|T(a/v+\beta)|^2
 \le \sum_{N,N'}\sum_{\substack{v\asymp V\\v\mid N-N'}}v
 \ll V^2 Z+VP^{o(1)} Z^2 .
$$
The pairs here run over the selected heights. The diagonal gives the first term. Every other difference has magnitude at most $P$, so its number of divisors is $P^{o(1)}$ uniformly. Cauchy and the logarithmic integral of the kernel give
$$
 \ll_* P\sqrt Z+P^{1+o(1)}Z/\sqrt V
$$
per dyad. Since $V\gg V_0$, summing proves (2).

The large denominators are controlled collectively over the tested heights. For a singleton set the term $P H^{1/4}\sqrt Z$ in (2) is already too large. No step bounds a single prescribed height by cancellation among other heights.

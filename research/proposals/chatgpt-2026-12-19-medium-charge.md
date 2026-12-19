# A correction from small factors on singleton and double rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. The pointwise upper bounds needed for exclusion remain open.
- **Checks** [Rational verification](../../scripts/medium_charge_20261219.py)
- **Analytical inputs** [Triple charge](chatgpt-2026-12-19-triple-charge.md), [hybrid pairs](chatgpt-2026-12-19-hybrid-pairs.md), [signed profile on a fixed progression](chatgpt-2026-12-19-fixed-progression.md) and [local score](chatgpt-2026-12-19-local-score.md).

Use $K_0=5/3\le K=\log_P N\le K_1=1.68$, $N$ even, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$ and $y=.499$. Assume that every prime factor of $N-i$ for every odd prime $i\le P$ is at most $P$. With the same $A=A_4^{\le y}(I)$, horizon $8\rho L^2$, lower cofactor cutoff $P^{.00001}$ and $C_N=\prod_{p\nmid N}(1+(p-1)^{-3})$ as in local score, we obtain for sufficiently large $P$
$$
 \boxed{\displaystyle \frac A{C_N}>.6668+.139(1-1/C_N)>2/3.}      \tag{1}
$$
For the original consecutive tests of [adjacent gaps](chatgpt-2026-12-19-adjacent-gaps.md), with their unchanged cutoff $.954$, we also obtain
$$
                    G_{36}(C)>.151,\qquad G_8(C)>.1285 .            \tag{2}
$$
Both results here use the signed profile. The argument for (2) uses only the correction to the triple inequality in §1 below in addition to the earlier inputs.

## 1. Keeping the remainder in the triple inequality

Write $a=.957$ for (1), or $a=.954$ for (2). Set $z=K-y$, $c=.66$ and replace the residual multiplier of the triple-charge calculation by
$$
 r_*(u,v)=\frac{4a}{3(u+v)}-1-c(u-v)^2 .
$$
This is positive for $1/2<u<v$, $u+v\le z$ by the lower bound obtained with $u+v=K_1-y$ and $|u-v|=K_1-y-1$.

On a triple with exponents $u,v,t$ of sum $S$, one has the exact identity
$$
 \sum_{\rm cyc}\frac{t}{u+v}-\frac32
 =\frac12\sum_{\rm cyc}\frac{(u-v)^2}{(u+t)(v+t)}.
$$
It follows by expanding $S\sum_{\rm cyc}1/(u+v)-9/2$. Since
$c\,t(u+t)(v+t)\le c(K_1-1)(K_1-1/2)^2\le2a/3$, the modified charges satisfy
$$
                   \sum_{\rm cyc}t\,r_*(u,v)\ge 2a-S .
$$
Thus they still cover the score together with the three baselines $u+v-a$.

Put $\lambda(K)=1-K/2$. In the upper integral (4) of triple charge this saves at least
$$
 F_0=\frac{2c}{\lambda(K_0)}
  \int_{1/2}^{(K_0-y)/2}\int_u^{K_0-y-u}
     (v-u)^2(K_0-1-v)_+\frac{dv\,du}{uv}.                          \tag{3}
$$
Indeed the domain, the reciprocal level and the positive part of the unsubtracted logarithm all increase with $K$. Dropping the nonnegative term $\Delta$ inside the positive part gives (3). For (2), use this saving with $a=.954$, the signed profile, the original loss $.000135$ and the penalty $((K-a)y-y^2/2)/\sigma$ of adjacent gaps. The endpoint tests below give (2).

## 2. Additional credit on primes below the square root

For (1) set $a=.957$ from now on. Use the step function $\beta(s)$ with the following nonzero values on left-closed, right-open intervals.

| Interval | Value |
|---|---:|
| $[.395,.447)$ | $.008$ |
| $[.447,.475)$ | $.016$ |
| $[.475,.500)$ | $.026$ |

For an integer $n$ put $Z(n)=\sum_{p\mid n}\beta(\log_P p)$ over distinct prime divisors. Work first on indices $i\equiv N\bmod w$ in units $M/\varphi(w)$ for any fixed odd squarefree $w$ coprime to $N$. The mean of $Z(N-i)$ is
$$
                          T=\int\beta(s)\,ds/s
$$
up to $o_w(1)$ by Bombieri–Vinogradov on $wp$, Mertens and trimming at $1/2$ by Brun–Titchmarsh. The boundedly many prime divisors of $N$ in this range affect only exceptional rows. Add $Z(N-i)$ to the score $\sum\min(t,a)-a$ of triple charge, where $t$ runs over distinct factor exponents above $1/2$. The credit $T$ requires the following corrections.

### Zero or one large factor

A row with no large factor still has negative score since $Z\le4\cdot.026$. With one large prime of exponent $t$, at most two primes of the indicated medium range can occur since $K_1-3\cdot.395<1/2$. Two give a negative score by $K_1-2\cdot.395+2\cdot.026<a$. With one such prime of exponent $s$ the positive part of the score is
$$
           (t-a+\beta(s))_+-(t-a)_+ .
$$
Thus the total extra cost on singleton rows is at most
$$
 V_+=\frac{2}{\lambda(K_1)}\int\frac{ds}{s}
          \int_{a-\beta(s)}^1
          \frac{(t-a+\beta(s))_+-(t-a)_+}{t}\,dt,                 \tag{4}
$$
where the outer integration is over the indicated intervals.

For (4) use the first region of hybrid pairs with the prime of exponent $t$ as the long block, and the medium prime of exponent $s$ in the other block with the free cofactor and the auxiliary selector. Here $t\ge.931>K-1$, $t+s\le1.5<K$, and the medium prime is larger than the sieve moduli. These conditions suffice in that proof. On compact boxes with $t<1$ both blocks are longer than $P^{K-1}$ by a fixed power even after removing a sufficiently small selector from the shorter block. Multiplicities are bounded, and the selector is distinct from both specified primes. Imposing the fixed $w$ gives the factor $1/\varphi(w)$ as in triple charge. Near $t=1$ use the fixed-progression terminal estimate and the bounded number of medium partners. The signed estimate on $(t-a)_+$ in the original score is unchanged.

### Excluded doubles and triples

A double has at most one medium prime because its cofactor has exponent below $K_1-1<2\cdot.395$. A triple has none. Use $W(m)$ and the common square in §§1–2 of triple charge, now for each pair on the whole triangle $u+v\le z$. If the medium prime dividing $m$ is not among the primes subtracted in $W(m)$, its bonus is already paid by $r_*(u,v)W(m)$ since
$$
                    r_*(u,v)s\ge\beta(s)
$$
on each of the three intervals. If it is subtracted, add its bonus back explicitly inside the same square. In formulas the baseline is $u+v-a$ and the additional charge is
$$
 r_*(u,v)W(m)+
   \sum_{p\mid m,\ \log_P p\in\mathcal T}\beta(\log_P p).
$$
This charge is nonnegative before expansion. The coefficient of a subtracted prime changes from $-r_*s$ to $-r_*s+\beta(s)$. On each rectangle take upper constants for the nonnegative multiplier and for the logarithm of the cofactor before expanding the common square, and split the subtraction intervals at the jumps of the bonus. The resulting errors vanish on refinement. The estimates for each term are those with the selector in triple charge.

Here are details for the strip $K-1/2\le u+v\le K-y$ where the original residual was unnecessary. If $v<K-1$, then $1-u<K-u-v$ and the intervals (2) of triple charge still apply. The same margins hold with $u\le .5905$, and a compact subinterval of $s<1-u$ still leaves a free cofactor of positive exponent. Indeed $t_0-\Delta>0$ when $\Delta>0$ since $u+v\le K-.499$ gives $t_0\ge u-.501$ and $1.499-K/2-u>0$. If $v>K-1$, then $u<.501$ and $\Delta=0$. Use $0<s<K-u-v<1-u$ as the subtraction interval. At each such $s$ one of $v+s$ and $u+s$ lies strictly between $K-1$ and $1$, since $v-u<2-K$. The first-region grouping of triple charge applies and leaves zero residual logarithm in the limit. At $v=K-1$ trim by Brun–Titchmarsh. Take compact subintervals first and exhaust them as in triple charge. In both cases the bonus on subtracted primes costs at most the integral over $s<1-u$.

In particular the extra cost above the modified integral of §1 is at most
$$
 E_+=\frac{2}{\lambda(K_1)}\int_{1/2}^{(K_1-y)/2}
     \log\frac{K_1-y-u}{u}\left(\int_{s<1-u}\beta(s)\frac{ds}{s}\right)
     \frac{du}{u}.                                                   \tag{5}
$$
All the quantities enlarged here are nonnegative.

### Retained rows

Set $R=K-a$, $x_d=\log_P d$ and $h_d=R-x_d+Z(d)$. On a retained double the modified score is at most $h_d$. No medium prime occurs for $d<P^{.00001}$, so the loss $.000045$ of local score is unchanged. Write $B(K)$ for §3 of triple charge with $a=.957$, signed profile and this loss, using the original integral (4) there. Equations (3)–(5) give
$$
 \frac{\varphi(w)}M\sum_{w\mid d} B_d h_d
 \ge B_*(K)-o_w(1),\qquad
 B_*(K)=B(K)+T-V_+-E_++F_0 .                                        \tag{6}
$$
All sums on $d$ use $P^{.00001}\le d\le P^y$, $(d,N)=1$, and $B_d$ counts records on all odd prime indices as in local score.

## 3. Averaging the integer correction

Use the local factor $f(d)$ from §3 of local score, supported on the divisibility patterns of a fixed product $W$ of odd primes not dividing $N$. Under the harmonic law write $C(W)=\mathbb E f^2$, $\mathbb E f=1$. Its nonnegative expansion in divisibility indicators and (6) give
$$
                 \frac1M\sum_d B_d f(d)h_d\ge C(W)B_*(K)-o_W(1).
$$
Recall that the harmonic law here uses mass $1/(\rho dL)$ at $d$ coprime to $N$, with the exponent integrated over $[0,y]$ for an upper bound on penalties. Conditional on any fixed divisibility pattern, the same limiting integrals apply. In particular at exponent $x$ the mass with a medium prime of exponent in $ds$ is $\mathbf1_{s<x}\,ds/s$. Indeed there is at most one such prime on $d$, and writing $d=p e$ reduces this assertion to the uniform coprime harmonic estimate for $e$ and Mertens for $p$. Fixed pattern restrictions follow by inclusion-exclusion over divisors of $W$, which are coprime to these $p$ for large $P$.

Consequently upper bounds for the integrated first and second powers of $h_d$ are respectively
$$
 \begin{aligned}
 J&=Ry-y^2/2+\int_{s<y}\beta(s)(y-s)\,ds/s,\\
 D&=(R^3-(R-y)^3)/3+
 \int_{s<y}\beta(s)\left[(2(K_1-a)+\beta(s))(y-s)-(y^2-s^2)\right]ds/s.
 \end{aligned}
$$
Only the added term of $D$ has been enlarged to $K_1$.

Take $g=9.38$ and the integer sliding inequality with parameter $z'=g f(d)h_d$ at each $d$. For $\phi(t)=\{t\}(1-\{t\})$, its exact penalty is
$$
             \Psi(z')=\sum_{j\ge0}(z'-j)_+
                   =\frac{z'^2+z'+\phi(z')}{2}.
$$
The periodic function $\phi-1/6$ has a primitive with oscillation $1/(18\sqrt3)<.0321$. On one period use $t^2/2-t^3/3-t/6$. At a fixed value of $f$, the integral of $\phi(g f h_d)$ in the harmonic law is therefore at most
$$
                 y/6+\frac{.0321}{g f}(1+\log(y/.395)).              \tag{7}
$$
To see this, at exponent $x$ the weights of the three nonzero bonuses are the integrals of $ds/s$ on their respective intervals intersected with $s<x$. These weights increase and their terminal values sum to $\log(y/.395)$. The remaining probability decreases from one. For each bonus, including zero, the argument of $\phi$ is affine in $x$ of slope $-g f$. Integrating its centered part against a nonnegative monotone weight costs at most $.0321/(g f)$ times the maximum weight by the interval bound and layer integration. This proves (7).

We have $f\ge1/2$ by bounding the product of $1-(p-1)^{-2}$ from below by the product over all integers $p-1\ge2$. Hence
$$
 \mathbb E(1/f)=\mathbb E\big(2-f+(f-1)^2/f\big)\le1+2(C(W)-1).
$$
The sliding inequality subtracts $1/8$ of the integrated $\Psi$, with vanishing endpoint errors as in local score. Use (7), then let $W$ exhaust the primes coprime to $N$ through a growing fixed cutoff after the limit in $P$. The tail of $C_N$ is uniformly small. With $\delta=.0321(1+\log(y/.395))/(16g)$, the result is
$$
 \frac A{C_N}\ge
 g B_*(K)-\frac{g^2 D}{16}-\frac{g J}{16}-\frac y{96}-\delta
 +\left(\frac{g J}{16}+\frac y{96}-\delta\right)(1-1/C_N)-o(1).
$$

## 4. Endpoint tests and scope

The extra terms $T,V_+,E_+,F_0$ and the additions to the two harmonic moments are independent of $K$. Thus the concavity proof of triple charge gives endpoint reduction for the constant term. The coefficient of $1-1/C_N$ increases with $K$. The checker uses the same rational upper sum for the base cost, directed logarithm bounds for the added harmonic integrals, right endpoints on the increasing part of (4) and left endpoints on the decreasing integrand of (5). It uses rectangles entirely inside the integration region in (3) with lower bounds on each positive factor of the integrand. The lower bounds before the vanishing errors exceed $.66682$ for the constant and $.13955$ for the coefficient. This proves (1) subject to the stated analytical inputs.

The tests in (2) retain their definitions and only change the lower bound used in their proof. No upper estimate at a prescribed height approaching either (1) or (2) follows from this calculation.

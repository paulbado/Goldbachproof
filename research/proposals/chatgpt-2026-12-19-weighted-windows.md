# Integer counts in short windows and an optimized cofactor weight

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion remains open.
- **Checks** [Rational bounds](../../scripts/window_bounds_20261219.py)

Use the notation and hypotheses of [short gaps](chatgpt-2026-12-19-short-gaps.md),
including its first moment (3). We also use (4) of
[the small-parts note](chatgpt-2026-12-19-cofactor-cdf.md) and the rational
checker `window_bounds_20261219.py`. The upper bounds discussed below are targets.

## 1. A weighted variant of the short-gap test

Let $M=P/L$, $K=\log_P N\in[5/3,2]$, $a=.94$, $R=K-a$ and write
$$
 \omega_K(v)=\max(v-a,R/3),\qquad
 B(K)=.20506+.97(K-5/3).
$$
Define the geometric density of the pair sum as in the exact gcd note,
$$
 g(v)=\begin{cases}
 \log(2v-1)/v & 1\le v\le 3/2,\\
 -\log(v-1)/v & 3/2<v\le 2.
 \end{cases}
$$
Use the cofactors $P^{.00001}\le d\le\min(P^{.999998},P^{K-1})$,
$(d,N)=1$. Put $v_d=K-\log_P d$, $S_d=\mathfrak S(Nd)$ and $H_d=8L^2/S_d$.
In this variant the window depends on the cofactor. We have $H_d<6.1L^2$.
Indeed $S_d\ge2\prod_{p>2}(1-1/(p-1)^2)>80/61$ by retaining the primes
up to 150 and bounding the remaining product below by
$\prod_{n\ge150}(1-1/n^2)=149/150$.

Let $\mathcal B$ be the products of two distinct primes in $(\sqrt P,P]$.
For a set $U$ of odd prime indices write
$$
 A_d(U)=\frac1M
 \sum_{\substack{0<h<H_d\\ 2\mid h}}
 (1-h/H_d)\#\{m:m,m+h\in\mathcal B,\ N-dm,N-d(m+h)\in U\}.
$$
These are actual pairs of rows at exact gcd $d$ with all four quotient primes
distinct, since a common prime of the products would divide $h<\sqrt P$.

For a positive multiplier $\lambda$ let $j_\lambda(v)$ be the least positive
integer minimizing
$$
 U_\lambda(v)=\min_{j\ge1}\left(\frac{4\lambda g(v)^2}{j}+\frac{j+1}{16}\right).
$$
Only small integers are needed, since the real minimum before the restriction
to $j\ge1$ is at $8\sqrt\lambda\,g(v)$. The following is a necessary condition
on each of the indicated ranges. Take $U=C$ from the paired-row proof or the
entire set $I$ of odd prime indices. Then
$$
 \boxed{\quad
 \sum_d\frac{\omega_K(v_d)}{j_\lambda(v_d)}A_d(U)
 >4\lambda\int_1^K\frac{\omega_K(v)}{j_\lambda(v)}g(v)^2\,dv+.00019 .
 \quad}                                                               \tag{1}
$$

| Lower endpoint for $K$ | $\lambda$ |
|---|---:|
| $5/3$ | 4.05 |
| 1.82 | 8 |
| 1.89 | 10 |
| 1.95 | 12 |
| 1.99 | 14 |

The geometric comparison on the right uses the full interval $1\le v\le K$.
An upper bound on the left by the main integral term plus $o(1)$ at each
relevant height would therefore exclude the corresponding range.
The multipliers in (1) apply to this weighted statistic and its specified
windows, not to the original $A_4$.

## 2. Proof

Write $B_d=\#\{i\in C:(N-i)/d\in\mathcal B\}$ and
$$
 \nu_d=\frac{S_d}{dL},\qquad x_d=\frac{dL^2B_d}{P S_d}.
$$
The product $\nu_d x_d=B_d/M$ is unchanged by this normalization. Thus
$\sum_d\omega_K(v_d)\nu_dx_d\ge B(K)-o(1)$.
For real $t$ let $F_d(t)$ count the $B_d$ products in $(t,t+H_d]$.
Since $F_d$ is integral, for every integer $j\ge1$,
$$
 F_d(F_d-1)\ge2jF_d-j(j+1).
$$
Integrate on an interval of length $P/d+H_d$ containing the support.
We have $\int F_d=H_dB_d$, and each pair contributes twice the overlap
$H_d-h$ to the integral on the left. This proves
$$
 A_d(C)\ge\nu_d\left(jx_d-j(j+1)/16\right)-\frac{j(j+1)}{2M}.            \tag{2}
$$
Take $j=j_\lambda(v_d)$ and multiply by $\omega_K(v_d)/j$.
The last errors sum to $o(1)$ since $j=O(1)$ and $d\le P^{.999998}$.
Use the uniform harmonic mean of the singular factor and partial summation,
enlarging the interval for the nonnegative subtracted term. The functions
$j_\lambda$ have bounded variation since $g$ has two monotone pieces.
It follows that the left side of (1) minus its integral term is at least
$$
 B(K)-\int_1^K \omega_K(v)U_\lambda(v)\,dv-o(1).                          \tag{3}
$$

For the derivative of the integral with respect to $K$ one gets
$$
 R U_\lambda(K)+\frac13\int_1^{a+R/3} U_\lambda(v)\,dv.
$$
By taking $j=\max(1,\lceil8\sqrt\lambda g(v)\rceil)$,
$U_\lambda(v)\le\sqrt\lambda g(v)+1/8$.
In each line of the table $\sqrt\lambda g(K)\le.525$ by monotonicity
and the endpoint check. Everywhere $g\le1/2$ and $\sqrt\lambda<4$.
Thus the derivative is at most
$1.06(.525+.125)+.1(2+.125)<.97$. The minimum of (3) before vanishing errors
is at the stated lower endpoint. The checker gives a lower bound $>.00020$
in each line. This proves (1).

## 3. What the optimization can and cannot gain

Consider a deliberately relaxed model. Use $H_d=2cL^2/S_d$ with fixed $c>0$.
Treat $x=x(v)\ge0$ as free subject only to
$\int_1^K\omega_K x\ge B(K)$ on the enlarged interval.
Let $A(v)$ represent the local score per unit of the measure $\nu$.
The constraints being tested in this model are
$$
 A(v)\ge0,\qquad A(v)\ge jx(v)-j(j+1)/(4c)\quad(j=1,2,\dots),\qquad
 A(v)\le c\lambda g(v)^2 .
$$
The last inequality is a hypothetical local upper profile.
There is a feasible pair $A,x$ **if and only if**
$$
 B(K)\le\int_1^K\omega_K(v)\min_{j\ge1}
       \left(\frac{c\lambda g(v)^2}{j}+\frac{j+1}{4c}\right)dv.          \tag{4}
$$
Indeed the minimum is the largest permitted $x$ pointwise and one can take
$A=c\lambda g^2$. Thus arbitrary nonnegative cofactor weights and combinations
of the integer inequalities cannot improve the threshold in this relaxed model.
The local lower envelope itself is attained in an unrestricted spacing model
by a uniformly translated lattice of intensity $x$ in an interval of length
$2c$. Its point count takes only the two integers surrounding $2cx$, making
the corresponding lower inequality an equality in expectation.

At $K=5/3$, $c=4$, the transition in (4) is strictly between $4.05$ and $4.07$.
For all $c>0$ the pointwise minimum in (4) is between
$\sqrt\lambda g+1/(4c)$ and $\sqrt\lambda g+1/(2c)$ by AM–GM and rounding up.
Consequently even allowing arbitrarily long fixed multiples of $L^2$, the
limiting transition at $5/3$ is
$$
 \left(\frac{.20506}{\int_1^{5/3}\omega_{5/3}(v)g(v)\,dv}\right)^2
 \in(4.871,4.874).
$$
Even simultaneous tests at several $c$ admit the common profile
$x=\sqrt\lambda g$ whenever this limiting condition is feasible.

As a comparison, the standard dimension-two Selberg-square model with local
prime densities $2/p$ away from the singular factors has leading multiplier
$8/\theta^2$ for sieve level $P^\theta$. In that model the denominator of the
square at cutoff $P^{\theta/2}$ has leading size
$(\log(P^{\theta/2}))^2/2$ after normalization by the local factors.
At $\theta=1$ this gives $8$, above the limiting transition just found at
$5/3$. The same hypothetical bound $8$ would suffice in (1) for $K\ge1.82$.
For comparison, a model preserving one prime condition and paying a linear
sieve multiplier $2/(1-x)$ at level $P/d$ for the second, $x=\log_P d$,
would suffice already at $5/3$. Substituting $\lambda(v)=2/(1-5/3+v)$
in (4) at $c=4$ gives an integral below $.1703<.20506$.
Neither sieve profile is proved for the actual joint condition on the two
semiprimes and two prime indices. In particular these calculations impose
no general barrier on more informative sieves.

## 4. Rational verification

The script uses $60000$ equal intervals in $1\le v\le2$.
On each cell $\omega_K$ is increasing and $g$ is monotone. Take separate
endpoint bounds and use monotonicity of the minimum in $g$ and $\lambda$.
For $g$ the logarithm of $x\in[1,2]$ is bounded by the first 16 terms of
$2\sum_{j\ge0}y^{2j+1}/(2j+1)$ with $y=(x-1)/(x+1)$.
In units $10^{-12}$ the downward-rounded $y^2$ is low by less than two units.
The odd powers obtained by multiplication are low by less than two units by
induction, since $2/9+2/3+1<2$. Each term therefore loses less than five
units and the tail is below one. The integer minimum is obtained by trying
the floor and ceiling of the real optimum, restricted to integers at least one.
All comparisons use integer or rational arithmetic.

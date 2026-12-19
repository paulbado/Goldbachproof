# A lower bound on ordinary heights rules out the universal 0.300 target

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Analytical proposal for independent review. Wall II remains open.
- **Inputs** The prime number theorem and Mertens' theorem for fixed progressions, the elementary Selberg square and the fixed-shift estimate of [four forms](chatgpt-2026-12-19-four-forms.md). The fixed-shift estimate is used only to handle the tail of the local factors and to bound the score on an exceptional set.
- **Checks** [Rational integration and finite identities](../../scripts/mean_obstruction_20261219.py).

## 1. Result

Let $a=.00001$, $b=.499$, $5/3\le k\le1.68$, $L=\log P$, $M=P/L$, $X=P^k$ and
$$
       \exp(-L/(\log L)^2)\le\delta\le1,\qquad \mathcal X=[X,(1+\delta)X].
$$
The variable height $N$ is even. Write $\rho(N)=\varphi(N)/N$ and $H_N=8\rho(N)L^2$. Define $A(N,P)$ as the [truncated score](chatgpt-2026-12-19-truncated-a4.md) on **all** odd prime indices through $P$. Thus
$$
 A(N,P)=\frac1M\sum_{\substack{P^a\le d\le P^b\\(d,N)=1}}
 \sum_{h>0}\left(1-\frac{h}{H_N}\right)_+
 \#\{m:m,m+h\in\mathcal B,\ N-dm,N-d(m+h)\in I\}
$$
where $I$ is that index set and $\mathcal B$ consists of products $qr$ of primes $\sqrt P<q<r\le P$. All shifts counted are even. Define
$$
 g(v)=
 \begin{cases}
 \log(2v-1)/v & 1\le v\le3/2,\\
 -\log(v-1)/v & 3/2<v\le2,\\
 0 & \text{otherwise},
 \end{cases}
 \quad C_*=\prod_{p>2}(1+(p-1)^{-3}),\quad
 F(k)=4 C_*\int_a^b g(k-x)^2\,dx .
$$

**Proposition.** For every fixed $\epsilon>0$, at least $c_\epsilon\delta X$ even integers $N\in\mathcal X$ have
$$
                           A(N,P)>F(k)-\epsilon \tag{1}
$$
for a constant $c_\epsilon>0$ and all sufficiently large $P$. This holds uniformly in the displayed ranges. It also holds with the lower cutoffs strengthened to $d\ge2P^a$ and $q>\sqrt{2P}$. In particular $F(k)>.31319$ throughout this interval. In addition the mean over **all** even $N\in\mathcal X$ is at least
$$
 4\prod_{p>2}\left(1+\frac1{p(p-1)^2}\right)\int_a^b g(k-x)^2\,dx-o(1)>.30042
$$
for sufficiently large $P$. Hence an upper bound $.300+o(1)$ for **every** even height would be false. A bound just on heights with restricted support is a different statement, unaffected by (1).

For $k=5/3$ one may even replace $P$ by the real cutoff $P_N=N^{3/5}$ in (1) on intervals with $\delta=o(1)$. Indeed the strengthened cutoffs survive this change, all upper cutoffs grow, $H_N$ increases and the normalization changes by $1+o(1)$. If prime cutoffs are required take $P$ prime and the largest prime at most $P_N$. This lies between $P$ and $P_N$ and gives $\log N/\log P'=5/3+o(1)$ for that prime $P'$. For the original band at fixed $P$ it suffices to take $k=5/3$, since the whole interval then lies within $5/3\le\log_P N\le1.68$ eventually.

## 2. A fixed small modulus and a constant horizon

Fix $R\ge3$, $W=\prod_{p\le R}p$ and an even residue $n\bmod W$. Put
$$
 \rho_n=\prod_{p\mid(W,n)}(1-1/p),\qquad
 C_n^{(W)}=\prod_{\substack{p\mid W\\ p\nmid n}}\left(1+(p-1)^{-3}\right).
$$
Use the constant horizon $H=8(1-\eta)\rho_n L^2$ for fixed $0<\eta<1$, in place of $H_N$. Denote this modified score with the strengthened cutoffs by $A_H(N)$. We claim
$$
 \frac{1}{\#\{N\in\mathcal X:N\equiv n\bmod W\}}
 \sum_{\substack{N\in\mathcal X\\N\equiv n\bmod W}} A_H(N)
 \ \ge\ 4(1-\eta) C_n^{(W)}
            \int_a^b g(k-x)^2\,dx-o(1).                         \tag{2}
$$
The $o(1)$ may depend on $R,\eta$. The assertion is one-sided. No asymptotic formula for pairs of nearby semiprimes is used.

Put $\kappa=\delta/L$, and partition the $d$-range into consecutive full blocks $[D,(1+\kappa)D)$ starting at $2P^a$, discarding a possible last incomplete block. In each block use
$$
 U=X/D,\qquad \Delta=\frac{1+\delta-P/X}{1+\kappa}-1\sim\delta,\qquad
 \mathcal M_D=[U,(1+\Delta)U]\cap\mathbb Z .
$$
In all that follows $\delta,\kappa=P^{-o(1)}$. Retain only $m,m+h\in\mathcal M_D$. This guarantees $X\le dm+i\le (1+\delta)X$ for every $i\in I$. Write $b_m$ for the indicator on $\mathcal M_D$ of the strengthened set of semiprimes, extended by zero off it. We may remove prime indices $\le Y=P^{a/6}$ throughout. For positive $h$ any equality $dm+i=d(m+h)+j$ with $i,j$ prime forces $(d,N)=1$, since a shared prime of $d$ and $N$ would force both prime indices to equal that prime. Thus the restrictions above alone produce a lower bound.

Two uniform bounds for each block will be useful,
$$
 \sum_m b_m\ll\delta U/L,\qquad
 \sum_{1\le h<H}\sum_m b_m b_{m+h}\ll\delta U .             \tag{3}
$$
Sieve $m$ or $m(m+h)$ on the interval of length $\Delta U$ using primes below $P^{.1}$. Odd shifts can be omitted. For two forms the local root count is 2 except at $p\mid h$ where it is 1. The radical argument of [four forms](chatgpt-2026-12-19-four-forms.md) §1 with two harmonic variables gives
$$
 \sum_m b_m b_{m+h}\ll\frac{\delta U}{L^2}
 \prod_{p\mid h}(1-1/p)^{-1}+O(P^{.2}(1+L)^5).
$$
For example in the unrestricted harmonic sum keep one variable coprime to $h$, extracting its $h$-supported part at cost $h/\varphi(h)$. Group by radical, using $(1-1/p)^{-2}-1\le2/(p-2)$ away from $h$. For one form use one variable without exclusions. The errors are negligible since $U\ge P^{5/3-b}$, and $\sum_{h\le H}h/\varphi(h)\ll H$ by expanding on squarefree divisors. This proves (3).

## 3. Localized Fourier energy of primes

Write $e(t)=\exp(2\pi i t)$, and for a set $E$ of classes modulo $W$ let
$$
 D_E(\alpha)=\sum_{\substack{Y<i\le P,\ i\ {\rm prime}\\i\bmod W\in E}}e(i\alpha),
 \qquad B(\alpha)=\max_E |D_E(\alpha)|^2 .
$$
The number of possible $E$ is fixed. For $Q=\lceil WH\rceil$, let $\mathfrak A$ be the union on the circle of arcs of radius $P^{-a/2}$ about the distinct reduced fractions $r/q$ with $q\le Q$, including zero. We have
$$
                 \int_{\mathfrak A} B(\alpha)\,d\alpha
                   \ll_W P\log L/L^2 .                         \tag{4}
$$

Here is a short proof by lifting to disjoint rational translates. For squarefree $s\le Y$ with no prime factor $\le Q$ and prime $i>Y$, the Ramanujan sum $\sum_{(v,s)=1} e(iv/s)$ over reduced residues is $\mu(s)$. Include $s=1$ with its zero residue. Thus
$$
 G D_E(\alpha)=\sum_s\frac{\mu(s)}{\varphi(s)}
       \sum_{v\bmod s,\ (v,s)=1}D_E(\alpha+v/s),\qquad
 G=\sum_s\frac{\mu^2(s)}{\varphi(s)}\gg_W L/\log L .
$$
Indeed grouping by radical bounds $G$ below by the harmonic sum up to $Y$ on integers free of primes $\le Q$. Factoring out the omitted primes and using Mertens gives the bound. Cauchy gives $G|D_E|^2\le\sum_{s,v}|D_E(\alpha+v/s)|^2$. All the translated arcs are disjoint for large $P$. Each center $r/q+v/s$ has reduced denominator $qs$, whose factors up to $Q$ recover $q$ and hence $s$. The two residues are then determined uniquely. The separation is at least $(QY)^{-2}>2P^{-a/2}$. Integrating and using Parseval bounds the right hand side by $\pi(P)$. Sum over the finitely many $E$ to obtain (4).

## 4. Summing the short shifts before estimating the error

For each $u\bmod W$ put $F_m(\alpha)=b_mD_{\{n-um\}}(\alpha)$ in a given block, and
$$
 K_D(u,h,\alpha)=
 \sum_{\substack{D\le d<(1+\kappa)D\\d\equiv u\bmod W}}e(-dh\alpha),\qquad
 w_H(h)=(1-|h|/H)_+ .
$$
By Fourier orthogonality a lower bound for the **unnormalized** sum $M\sum_{N\in\mathcal X,\ N\equiv n} A_H(N)$ is
$$
 \frac12\sum_{D,u}\int_{\mathbb T}
 \sum_{0<|h|<H}w_H(h)K_D(u,h,\alpha)
        \sum_m F_m(\alpha)\overline{F_{m+h}(\alpha)}\,d\alpha .       \tag{5}
$$
Indeed $i-j=dh$ and $i+dm\equiv n\bmod W$. Interchanging the two rows gives the factor $1/2$.

On the arc $\alpha=r/q+\beta$ of §3 replace $K_D$ for $h\ne0$ by
$$
 \frac{\kappa D}{W}\,\mathbf1_{q\mid Wh}\,
 e(-uhr/q)\,\mathbf1_{|\beta|\le1/(DH)}.                           \tag{6}
$$
Use zero off the arcs. We prove that the total error in (5) is $o(\delta X M)$.

Outside the arcs the geometric progression is $O(P^{a/2})$ since $\|Wh\alpha\|\ge P^{-a/2}$. On an arc with $q\nmid Wh$ the same estimate holds, since $\|Whr/q\|\ge1/q$ and the perturbation is negligible. Here $\|\cdot\|$ denotes distance to the nearest integer. By (3), $\int B\ll_W M$ and $D\ge2P^a$, these errors in total are
$$
 \ll_W \delta X M\, (L/\kappa) P^{-a/2}=o(\delta X M).
$$
This also absorbs rounding errors of size $O(1)$.

In the resonant case $q\mid Wh$, divide the error by $\kappa D$. Apart from rounding and fixed constants the result is bounded simultaneously for every $0<|h|<H$ by
$$
 E_D(\beta)=
 \begin{cases}
 DH|\beta|,& |\beta|\le1/(DH),\\
 \min(1,1/(\kappa D|\beta|)),& |\beta|>1/(DH).
 \end{cases}
$$
The first line uses $|e(x)-1|\le2\pi|x|$ and the second the geometric sum with step $Wh\beta$, of absolute size less than $1/2$. At any given $\beta$ the geometric progression of block sizes gives
$$
 \sum_D E_D(\beta)\ll \frac{1+\log(H/\kappa)}{\kappa}.
$$
The two tails are geometric and the intervening range has this many blocks. By (3) and $DU=X$, at each frequency the discarded part of the integrand summed over all blocks and $u$ is
$\ll_W\delta X(1+\log(H/\kappa))B(\alpha)$.
Equation (4) makes its integral $o(\delta X M)$, since
$$
           (1+\log(H/\kappa))\log L=o(L).
$$
It is important here to sum the frequency errors over the blocks **before** integrating the prime energy.

Now insert $h=0$ in the replacement (6) only. Its total cost is
$$
 \ll_W \sum_D\kappa D\,(\delta U/L)\int_{\mathfrak A}B
 \ll_W \delta X P\log L/L^2=o(\delta X M)
$$
by the first bound of (3). This is feasible because the added diagonal is confined to the small arcs.

On each retained arc the resulting sum over $h,m$ is nonnegative. In fact $q\mid Wh$ restricts the two $m$-indices to the same class modulo $q/(q,W)$. Absorb the phase into $F_m e(umr/q)$, and use that $w_H(m'-m)$ is the normalized overlap of two intervals of length $H$. Each class contributes an integral of a square. We may therefore discard everything except the centers $r/q=j/W$, $0\le j<W$, with $|\beta|\le A/P$ for any fixed $A>0$. All these smaller arcs are retained in (6) because $DH\le P^b H=o(P)$.

## 5. The zero and small rational frequencies

At a retained center $j/W$, summing $F_m e(umj/W)$ over the residue restriction gives the constant phase $e(nj/W)$. Put $c_m=b_m\mathbf1_{(n-um,W)=1}$. Uniformly for $|\beta|\le A/P$ the prime number theorem in fixed progressions and partial summation give
$$
 e(umj/W)F_m(j/W+\beta)
 =e(nj/W)\frac{M}{\varphi(W)}c_m
       \left(\int_0^1 e(P\beta t)\,dt+o_{A,W}(1)\right).
$$
For a nonunit class there are no prime indices above $Y$ for large $P$. By (3) the total error after substitution in (5) with (6) is $o_{A,W}(\delta X M)$, since $\sum_D\kappa D\delta U\ll\delta XL$ and $M^2/P=M/L$. The $W$ centers cancel the factor $1/W$ in (6). Put
$$
 R_A=\int_{-A}^A\left|\int_0^1 e(y t)\,dt\right|^2dy,\qquad R_A\longrightarrow1
$$
by Plancherel. Consequently the unnormalized sum is at least
$$
 \frac{R_A M^2}{2P\varphi(W)^2}
 \sum_{D,u}\kappa D\sum_{m,m'} c_m c_{m'} w_H(m'-m)
       -o_{A,W}(\delta X M).                                      \tag{7}
$$
For $B_{D,u}=\sum_m c_m$, the inner sum is at least $H B_{D,u}^2/(\Delta U+H)$, by integrating a sliding count squared and using Cauchy on its support of length $\le\Delta U+H$.

We need only the following first-moment calculation and Cauchy, with
$$
 \lambda_u=\frac{\#\{s\bmod W:(s,W)=(n-us,W)=1\}}{\varphi(W)}.
$$
Uniformly in the stated range, for each $u$,
$$
 \sum_D \frac{\kappa D}{X}\frac{ B_{D,u}^2}{\Delta U+H}
 \ge \frac{\delta}{L}\left(\lambda_u^2\int_a^b g(k-x)^2\,dx-o(1)\right).       \tag{8}
$$
To verify this, group $D$ by $\log_P D\in[s,t]$ for a fixed interval in $[a,b]$, with disjoint endpoints in a partition. On such a group
$$
 \begin{aligned}
 \sum_D\frac{\kappa D}{X}(\Delta U+H)&=(t-s+o(1))\delta L,\\
 \sum_D\frac{\kappa D}{X} B_{D,u}
   &=\delta\left(\lambda_u \int_s^t g(k-x)\,dx+o(1)\right).
 \end{aligned}                                                    \tag{9}
$$
The first follows by counting geometric blocks. For the second, reverse the order of summation. For an interior $m$ the geometric sum of $\kappa D/X$ over $X/m\le D\le(1+\Delta)X/m$ is $(\Delta+O(\kappa))/m$. The endpoints of the whole block group affect only strips of exponent width $O(1/L)$ and cost $o(\delta)$ by the following harmonic limit.

The reciprocal measure of primes $\sqrt{2P}<q\le P$ in a fixed unit class modulo $W$, on the scale $x=\log_P q$, converges to $dx/(\varphi(W)x)$ on $[1/2,1]$. Apply this twice to $m=qr$. Equal primes have negligible reciprocal weight, the order $q<r$ divides the symmetric integral by two, and the product class is uniform on units. The density of the sum $v$ of the exponents on the ordered triangle is
$$
 \int_{\max(1/2,v-1)}^{v/2}\frac{dy}{y(v-y)}=g(v).
$$
This proves the second line of (9), including the endpoint assertion since the limiting measure has no atoms. The convergence is uniform for moving endpoints by monotonicity and continuity of the limiting distribution. In particular no estimate on primes in intervals of relative size $\delta$ is needed. Apply Cauchy to (9) on each group, sum and refine the fixed partition. Uniform continuity of $g$ proves (8).

Insert (8) into (7) and normalize by $M\delta X/W$, asymptotic to $M$ times the size of the class. The resulting lower bound, on letting $A\to\infty$, is
$$
 \frac{H}{2L^2}\frac{W}{\varphi(W)^2}\sum_{u\bmod W}\lambda_u^2
                  \int_a^b g(k-x)^2\,dx-o(1).
$$
At $p\mid W$ with $p\mid n$, the local $\lambda_u$ is one for nonzero $u$ and zero at $u=0$. Thus the local factor of $(W/\varphi(W)^2)\sum_u\lambda_u^2$ is $p/(p-1)$, cancelled by $\rho_n$. At $p\nmid n$ the local $\lambda_u$ is one for $u=0$ and $(p-2)/(p-1)$ otherwise. The factor is
$$
 \frac{p}{(p-1)^2}\left(1+\frac{(p-2)^2}{p-1}\right)=1+\frac1{(p-1)^3}.
$$
This proves (2).

## 6. Restoring the true horizon

Put $T_R(N)=\rho_n/\rho(N)=\prod_{p\mid N,\ p>R}(1-1/p)^{-1}$. Uniformly over the finitely many classes $n$ for fixed $R$,
$$
 \mathbb E_{N\in\mathcal X,\ N\equiv n\bmod W}\big(T_R(N)-1\big)
           \ll 1/R+o_R(1).
$$
Indeed expand on squarefree divisors $v>1$ of $N$ with all prime factors above $R$, with coefficient $1/\varphi(v)$. Each such divisor occurs in a fraction $1/v+O(W/(\delta X))$ of the class by the Chinese remainder theorem. The product for the main terms minus one is at most $\prod_{p>R}(1+1/(p(p-1)))-1\ll1/R$. The sum of coefficients up to $2X$ is $O(1+\log X)$ by the Euler product and Mertens. The error therefore tends to zero.

For $T_R(N)\le1/(1-\eta)$ we have $H_N\ge H$. On the other heights $T_R\le (T_R-1)/\eta$. The fixed-shift bound of [four forms](chatgpt-2026-12-19-four-forms.md) (1) gives $A_H(N)\ll H/(\rho(N)L^2)\ll T_R(N)$. For clarity, for each positive even $h\le4L^2$ the count divided by $M$ is at most an absolute constant times
$$
 \frac1{\rho(N)L^2}\prod_{p>2,\ p\mid h}(1-1/p)^{-2}.
$$
This follows directly by comparing the local factors there, and the product has bounded mean by squarefree divisor expansion. The estimate applies also at $\log_P N=k+O(1/L)$, including the upper endpoint. Thus the loss in passing from (2) to the true horizon is $O(1/(R\eta))+o_{R,\eta}(1)$ with an absolute constant.

Average first over all even classes. For an odd $p\le R$ the factor of $C_n^{(W)}$ averages to $1+1/(p(p-1)^2)$. Let $P$ tend to infinity, then $R$ to infinity and $\eta$ to zero. This proves the all-height mean statement. Alternatively take the single class $n=2\bmod W$. It has $C_n^{(W)}\to C_*$. For a given $\epsilon>0$ choose $\eta$ sufficiently small, then $R$ sufficiently large and fixed, to give mean $>F(k)-\epsilon/2$ on this class for sufficiently large $P$.

To deduce (1), the upper bound (2) of the four-form note on this cofactor interval gives
$$
 A(N,P)\le 512\cdot1.152\,\big(.501^{-3}-.99999^{-3}\big)+o(1)<4101 .
$$
The bound also applies with the strengthened cutoffs. The class $2\bmod W$ has size asymptotic to $\delta X/W$, so the mean lower bound on this class forces a positive proportion of $\delta X$ above $F(k)-\epsilon$. The all-even mean also gives a less sharp threshold with an explicit proportion. More than $10^{-7}$ of even heights in the interval have $A(N,P)>.300005$ for sufficiently large $P$, since $.300005+4101\cdot10^{-7}<.30042$.

## 7. Numerical margins and interpretation

The derivative of $\int_a^b g(k-x)^2\,dx$ is $g(k-a)^2-g(k-b)^2$. On the given range the former term decreases, the latter increases, and the difference is already negative at $5/3$. The minimum is at $1.68$. The [checker](../../scripts/mean_obstruction_20261219.py) uses lower sums on a mesh of step $1/300000$, split at $3/2$, and positive local factors through $97$. It gives lower bounds $.3132039$ and $.3004275$ for the two comparisons. For the logarithm it uses 16 terms of the odd series in $(x-1)/(x+1)\in[0,1/3]$. In units $10^{-12}$ the rounded-down square and each odd power lose less than two units by induction, each summand loses less than five and the series tail is below one. The same script checks the local identities by full enumeration for $W=30$.

The argument rules out the universal $.300$ upper bound even at the very start of the range. It does not produce a counterexample to the support assertion. The lower bound for a hypothetical counterexample must be compared with an upper bound on the same family, or with a larger uniform threshold. A mean lower bound gives no upper control on the maximum at a fixed height.

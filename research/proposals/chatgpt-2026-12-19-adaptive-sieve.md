# A tilted Selberg square for the critical band

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II
- **Status** Proposed analytic argument for review. It allows an isolated exceptional height.
- **Inputs** [Shifted sieve](chatgpt-2026-12-19-shifted-sieve.md) §§2–3 and [all moduli](chatgpt-2026-12-19-all-moduli.md).
- **Checks** [Integer interval sums](../../scripts/adaptive_sieve_20261219.cpp)

For the prime $p$ immediately preceding $P$, let $N=pb+u$ be even in $[P^{5/3},P^{1.68}]$. Assume the all-moduli estimate (1) at this specific height, with $A=20$ and cutoff $p^{.91072}$. Then
$$
         V(N)>.0008\,p/\log p
$$
for sufficiently large $p$, where $V$ counts odd primes $i\le p$ with some prime $r\ge P$ dividing $N-i$. Consequently, for each prescribed $p,u$ at most $p^{.59072+o(1)}$ quotients in this band can fail this conclusion. Indeed the exception bound is $Bp^{-.08928+o(1)}$ per dyad and $b\ll p^{.68}$. No single-prime upper profile is used here.

## 1. Parameters and cofactor costs

Keep $K',L$ and $e=\max(.32,2-K')$ from the shifted sieve, choosing $a$ by any applicable row.

| $e_0$ | $e_1$ | $a$ |
|---:|---:|---:|
| $.320$ | $.321$ | $.2790$ |
| $.321$ | $.323$ | $.2782$ |
| $.323$ | $.327$ | $.2765$ |
| $.327$ | $1/3$ | $.2731$ |

Here $e_0\le e\le e_1$, $g=1-a$, $\delta=ae\ge.08928$, $\theta=1-\delta$, $D=p^\theta$. We have $K'=2-e+O(1/L)$ and $2\theta>K'$ eventually. Follow §§2–3 of the shifted sieve, retaining its cutoff
$$
 z_k=p^{e(g-x)/2}/L^2,\qquad \log_p k=K'-1+ex .
$$
Throughout $0\le x\le a$ replace the charge by $C(x)=1-e_0x$, an upper bound for $1-ex$. On the negligible strip $x<0$ retain the original charge and square, without discounts. The upper weight is used from the outset, so no comparison of two recurrences is needed. A lower cofactor $k/\ell$ in the recurrence always has coordinate $y=x-v\ge0$, with $v=\log_p\ell/e$. Put $c=.84$.

## 2. The tilt on the diagonalized sieve

For this section use $y$ as the coordinate of a generic cofactor $k$. Put $z=z_k$ and $u_y=2(a-y)/(g-y)$. In the Selberg diagonalization use the probability measure
$$
   \mathbb P_k(j)=w_k(j)/G_k(z)
$$
on squarefree $j\le z$ coprime to $N$, with the local weights of (7) of the all-moduli note. Define
$$
 B(j)=\sum_{\ell\mid j,\ \ell\ \mathrm{prime},\ \log_z\ell\le u_y}\log_z\ell,
 \qquad Y(j)=1+c(\mathbb E_k B-B(j)).
$$
Both $B$ and $Y$ are uniformly bounded since $0\le B\le1$. Specify $\lambda_{k,d}$ by replacing the diagonal coordinates $\mu(j)w_k(j)/G_k(z)$ by $\mu(j)Y(j)w_k(j)/G_k(z)$ in the inversion for the Selberg square. Explicitly,
$$
 \lambda_{k,d}g_k(d)
     =\frac{\mu(d)}{G_k(z)}\sum_{d\mid j,\ j\le z} w_k(j)Y(j),
$$
on the allowed squarefree support, and $\lambda_{k,d}=0$ otherwise. Here $g_k(d)=\varphi(k)/\varphi(kd)$ on the support and the sum uses only allowed $j$. We still have $\lambda_{k,1}=1$, and $|\lambda_{k,d}|\le1+c$ by comparison with the untilted inversion in §5 of the all-moduli note. Thus the weighted remainder estimate remains valid. The reference quadratic form at this $k$ becomes $\mathbb E_k Y^2/G_k(z)$.

Write $u=u_y$ locally. Then uniformly,
$$
 \mathbb E_k Y^2=J(y)+o(1),\qquad
 J(y)=1+c^2\left(\frac{u^2}2-\frac{u^3}3-\frac{u^4}4
                       +\frac{(2u-1)_+^3}6\right).                  \tag{1}
$$
To verify this, the weighted probability that a specified prime of size $z^s$ divides $j$ is $(1-s+o(1))/\ell$ away from zero and for $\ell\nmid N$. For two distinct such primes one uses $(1-s-t)_+$ and divides by the product of the primes. Indeed remove the specified primes from $j$ and apply the harmonic estimate for $G_k$ in (7) to the remaining range. The same convolution proof gives
$$
 G_k(z^h)/G_k(z)=h+o(1)\qquad(0\le h\le1)
$$
with absolute error uniform also at $h=0$. Excluding multiples of a specified large prime from the remaining range costs $O(1/\ell)$ after normalization. Primes dividing $N$ above $z^\xi$ contribute negligibly for fixed $\xi>0$. Primes below $z^\xi$ contribute $O(\xi)+o(1)$ to the first and second moments, by the bound $\mathbb P_k(\ell\mid j)\ll1/\ell$, Mertens and $B\le1$. Hence Mertens gives
$$
 \mathbb E_k B=u-u^2/2+o(1),\qquad
 \mathbb E_k B^2=\int_0^u s(1-s)\,ds+
       \int_0^u\int_0^u (1-s-t)_+\,ds\,dt+o(1).
$$
The variance yields (1).

For a shift $0\le y<x\le a$ define
$$
 s=\frac{2(x-y)}{g-y},\qquad u=u_y,\qquad
 F(s,u)=1+c\left(1-s-\frac{u^2}2+\frac{(u+s-1)_+^2}{2s}\right),\qquad
 R(x,y)=sF(s,u)
$$
with the last fraction zero at $s=0$. The cutoff in $B$ needs a minor endpoint convention. In its definition replace $u_y$ by $\min(1,u_y+L^{-1/2})$ so that the actual prime with $\log_p\ell=e(x-y)$ is included whenever $x\le a$, even with the logarithmic shortening of $z$. This change leaves (1) and all the displayed limits unchanged.

For every selected shift with $x-y\ge\eta>0$, the tilted coefficient at the lower cofactor, here denoted by $k$, satisfies
$$
                      1+\lambda_{k,\ell}=R(x,y)+o(1).             \tag{2}
$$
Indeed $\log_z\ell=s+o(1)$ and $s\le u<.8$. The sum defining $-\lambda_{k,\ell}$ is the mean of $Y(j)\mathbf1_{\ell\mid j}$ divided by $g_k(\ell)$. The constant part contributes $(1-s)(1+c(u-u^2/2))$. The specified prime in $B$ subtracts $cs(1-s)$, and the other primes subtract $c\int_0^u(1-s-t)_+\,dt$. The same moment estimates, now with one prime specified, justify these limits. Simplifying gives (2).

## 3. A cubic cap on the total discount

Use $Z_k$, $P_{k,\ell}$ and the recurrence for $W(k)$ of the shifted sieve, now with these coefficients and $C(x)=1-e_0x$. Equation (2) of the shifted sieve still holds since the squares are nonnegative and the top prime is unique. Define
$$
 S_k=\sum_\ell P_{k,\ell} C(x-v)/C(x),\qquad
 T_k=\sum_\ell P_{k,\ell} C(x-v) S_{k/\ell}/C(x),
$$
where at each stage the selected primes at that cofactor are used. Since $C(x)-W(k)\le C(x)S_k$,
$$
    W(k)\le C(x)\big(1-S_k+(S_k-1)_+ + T_k\big).
$$
For $1<r\le1.5$ and $d=r(3-2r)$ we have for all $S\ge0$
$$
         (S-1)_+\le S(S-d)^2/(4r^3(r-1)).
$$
For $S\ge1$ the difference of the numerators is $(S-r)^2(S+4r(r-1))$ by expansion. The right side is nonnegative everywhere.

For $j=1,2,3$ define
$$
 b(x,y)=R(x,y)^2 C(y)/C(x),\qquad
 h_j(x)=\int_0^x b(x,y)^j\frac{dy}{x-y},\qquad
 T(x)=\int_0^x b(x,y)h_1(y)\frac{dy}{x-y}.
$$
In the harmonic cofactor mean of the shifted sieve the first three raw moments of $S_k$ and the mean of $T_k$ are given, at coordinate $x$, by
$$
       m_1=h_1,\qquad m_2=h_1^2+h_2,\qquad
       m_3=h_1^3+3h_1h_2+h_3,\qquad T(x),
$$
in the sense of integration against any fixed piecewise continuous function of $x$ after taking the limits. Indeed expand the ordered prime sums. Equal-prime terms in $S_k^j$ require divisibility by just one prime, giving the indicated partitions of the moments. In $T_k$ a repeated prime requires divisibility by its square and costs $o(1)$. The distinct-prime argument of §3 of the shifted sieve works for three specified primes as well, since the remaining integer has lower endpoint $\gg p^{2/3-3a/3}$, above $p^{.38}$. This suffices for the harmonic mean proof with the same $p^{.1}$ truncation. First take $p$ to infinity at fixed $\eta$ then let $\eta$ decrease to zero. The kernels are integrable since $R(x,y)=O(x-y)$ uniformly. All limits apply also along subsequences on which $e$ converges within its chosen cell.

## 4. Verifiable upper bound

Let $\mathcal R=\{1.25,1.26,\ldots,1.50\}$. Applying the preceding majorant with $r$ chosen separately on each of 4096 equal cells in $x$, we obtain as an upper bound for the normalized log mass of top primes the following integral up to $o(1)$,
$$
 2\int_0^a \frac{J(x)C(x)}{g-x}
     \left(1-m_1(x)+T(x)+
     \frac{m_3(x)-2d m_2(x)+d^2 m_1(x)}{4r^3(r-1)}\right)dx.        \tag{3}
$$
Here $J(x)$ multiplies the main term by (1). The bound on the small-prime mass is unchanged. The gain available for witnesses is at least $1-ge_1$ minus (3), up to $o(1)$.

The checker upper-bounds (3) using integer arithmetic in units of $10^{-8}$. For each outer cell it minimizes the upper bound on the cubic term over $\mathcal R$, a permissible choice since the majorant holds for every $r$. It partitions $0\le y\le x$ using the same mesh, including the diagonal square for upper sums and taking zero there for lower sums. The inequalities used for the kernels follow from $s$ increasing in $x$ and decreasing in $y$, $u_y$ decreasing in $y$, and $F$ positive and nonincreasing in both arguments on $[0,.8]^2$ by differentiation. The factor $C(y)/C(x)$ is $1+e_0(x-y)/(1-e_0x)$. Compute $b/(x-y)$ as $2sF^2 C(y)/((g-y)C(x))$, including the zero limit on the diagonal. The upper bound on $T$ uses the already computed upper sums on $h_1$ for cells through the current one. For the last cell of $e$, the checker rounds $1/3$ upward.

The four resulting gains exceed $.0016$. Since $K'\le2$ eventually, this proves the claimed witness count. At a bad height the same tilt and the new $W(k)$ can be used for the two halves in [balanced rows](chatgpt-2026-12-19-balanced-rows.md) §4. The common signed discrepancy exceeds $.0015$ times the size of each half and uses moduli at most $p^{.91072}$. Indeed the estimates for (3) apply directly to the reference terms of the expanded squares. Their grouped coefficients remain $O(\tau(s)^2)$ by the uniform bound on $\lambda_{k,d}$. Neither this necessary condition nor the exceptional-set estimate excludes every quotient.

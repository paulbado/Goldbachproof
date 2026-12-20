# Local bound by subdivision of reciprocal frequencies

**Wall II · 20 December 2026 · proposed proof for review**

Use the notation and ratio argument of the [pointwise estimate](chatgpt-2026-12-20-ds-arcs.md), now with **any fixed** $0<\kappa<1/12$, $R=P^\kappa$, and Vaughan parameter $U=P^{1/6}$. Write $F_P(y)$ for the maximum absolute prefix on the left below. Then for any interval $\mathcal J$ of length at most $P$ in $[P^{5/3}/2,2P^2]$,
$$
       \sum_{y\in\mathcal J\cap\mathbb Z}
            \max_{\sqrt P\le t\le P}
              \left|\sum_{\sqrt P<q\le t}x_q(y)\right|^2
                  \ll P^{1-\kappa+o(1)}.            \tag{1}
$$
As in [the local estimate](chatgpt-2026-12-20-b-local.md), Fourier inversion for prefixes costs logarithms, and its §1 gives the desired bound for the minor part using Parseval and the linear Vaughan estimate at this cutoff. The same proof applies on the stated enlarged height range since even after enlarging by $P^{1+\epsilon}$ the arguments of the truncated divisor weight are nonzero and $O(P^2)$ for small $\epsilon$. Here we prove the required estimate for the major part.

## 1. Reciprocal sum on a frequency interval

Fix the same dyadic parameters $Q=P^\nu$, one sign of $u$, $|u|\asymp U_0=P^\sigma$ and $d=P^\mu$ as in §1 of the pointwise estimate. Thus $0\le\mu\le\kappa$, $0\le\sigma\le\nu-1+\kappa+o(1)$, $\nu\le1$. Fix a small $\epsilon>0$ and partition the **displacements** $u/(dq)$ into half-open intervals $I_j=[jP^{-1+\epsilon},(j+1)P^{-1+\epsilon})$ for integer $j$. Define $V_{a,d,j}(\ell)$ by restricting $V_{a,d}(\ell)$ from that note to displacements in $I_j$. Uniformly for all $j,d$, all $|\ell|\le2P$ and $P^{5/3}/3\le y\le3P^2$ we claim
$$
          \sum_a^* |V_{a,d,j}(\ell)|^2
                   \ll P^{-\kappa+O(\epsilon)+o(1)}.               \tag{2}
$$

Use the parameters
$$
    J=\max(1,P^{1-\epsilon}U_0/(dQ)),\qquad
    \rho=\max(0,1+\sigma-\mu-\nu),\qquad D=P^{\kappa+\mu}.
$$
Then $J=P^{\rho+O(\epsilon)}$, $\rho\le \kappa-\mu+o(1)$, so $DJ\le P^{2\kappa+o(1)}=o(U)$. The condition $u/(dq)\in I_j$ restricts $q$ at fixed $u$ to an interval of length $O(Q/J)$ by the derivative bound on $q\asymp Q$. In particular in the type I estimate the term $dU^2\sqrt F/Q$ gains a factor $1/J$ from the short interval version of the second derivative bound. More explicitly, for a fixed short factor $m\le U^2$ the length in progression coordinates is $O(Q/(mdJ))$, with $Q/(mdJ)\gg1$. The second derivative still has size $\asymp F/(Q/(md))^2$ with $F=|(y-\ell)/d|U_0/Q$. After squaring and summing over $a$, the two exponents in the type I bound are at most
$$
 \begin{aligned}
    3\sigma+8/3-3\nu-2\rho &\le 3\kappa-1/3+o(1),\\
    \sigma+\nu-5/3 &\le \kappa-2/3+o(1),
 \end{aligned}
$$
up to $O(\epsilon)+o(1)$. Both have the required saving. Higher prime powers are negligible as in the pointwise estimate.

For the type II terms retain exactly the same bins for $n/u$, of length $D/U_0$. At each fixed $m$ the condition $u/(dmn)\in I_j$ restricts $n/u$ to an interval of length $O(B/(JU_0))$. This follows from $|n/u|\asymp B/U_0$ by differentiation of the reciprocal function. Therefore at most $O(B/(DJ))$ bins are active for each $m$, independently of $a$. Cauchy on the active pairs $(m,\text{bin})$ now gains a factor $1/J$ compared with the pointwise proof. After summing over $a$ the same condition $d\mid k$ holds for the determinant $k=un'-u'n$.

At fixed $n,u,n',u'$ the inner $m$ sum is further restricted to an interval of length $O(M/J)$. The case $k=0$ thus gains a second factor $1/J$. For $k\ne0$ the second derivative estimate after removing coprimality by Möbius inversion now gives the normalized bound
$$
           \ll P^{o(1)}
            \left(\frac{\sqrt G}{MJ}+\frac1{\sqrt G}\right),
          \qquad G=F|k|/(B U_0).
$$
Indeed on multiples of $f\mid d$ the interval has length $O(M/(Jf))$ and $M/(Jf)\gg1$. The phase has the same second derivative as before. The extra interval cutoffs preserve bounded total variation. Applying the determinant count from the pointwise note yields
$$
   \frac{\sum_a^*|\mathcal T_a|^2}{Q^2}
       \ll \frac{P^{o(1)}U_0^2}{d}
          \left(\frac d{D U_0 J^2}
               +\frac{\sqrt{FD}}{J^2 Q^{3/4}}
               +\frac{Q^{1/4}}{J\sqrt{FD}}\right).
$$
The upper exponents on the right are, up to $O(\epsilon)+o(1)$,
$$
 \begin{aligned}
     &\sigma-\kappa-\mu-2\rho\le-\kappa,\\
     &\tfrac52\sigma-\mu+\tfrac12\kappa+1-\tfrac54\nu-2\rho
             \le 2\kappa-\tfrac14,\\
     &\tfrac32\sigma-\mu-\tfrac12\kappa+\tfrac34\nu-\tfrac56-\rho
             \le-1/12 .
 \end{aligned}
$$
For the second and third bounds use $\mu+\rho\ge1+\sigma-\nu$. The second is then at most $3\sigma/2+\kappa/2-\nu/4$, so use $\nu\ge1+\sigma-\kappa-o(1)$. This proves (2).

## 2. Using separation twice

Fix a parity of $j$ and index the vectors by $\lambda=(a,d,j)$, one for every occupied frequency interval and center. Put
$$
       v_\lambda(\ell)=\psi(\ell/P)e(-a\ell/d)V_{a,d,j}(\ell),
       \qquad Z_\lambda(y)=P^{-1}\sum_{\ell\in I}v_\lambda(\ell),
$$
where $\psi$ is the smooth cutoff from §3 of the pointwise estimate. The dependence of $v_\lambda$ on $y$ is suppressed. In $\ell$, distinct vectors have frequencies separated by $\gg P^{-1+\epsilon}$. For distinct centers this follows from separation $\gg R^{-2}$ and displacements $O(R/P)$. At the same center, intervals of the chosen parity leave a gap of at least their length. Thus each off-diagonal entry of the Gram matrix is $O_{A,\epsilon}(P^{-A})$ for any fixed $A$ by expanding the sums and applying Poisson summation against $|\psi(\ell/P)|^2$. All coefficient masses and counts are polynomial. By (2) the diagonal entries are $\ll P^{1-\kappa+O(\epsilon)+o(1)}$. Hence the Gram operator has the same bound, and Bessel applied to the indicator of $I$ gives
$$
               \sum_\lambda |Z_\lambda(y)|^2
                       \ll P^{-\kappa+O(\epsilon)+o(1)}.            \tag{3}
$$

Majorize the interval $\mathcal J$ by a nonnegative smooth function of scale $P$ supported in $[P^{5/3}/3,3P^2]$. Expand the weighted squared norm of $\sum_\lambda e(ya/d)Z_\lambda(y)$ over integer $y$. Off-diagonal terms between different $\lambda$ are again negligible by Poisson summation because the frequencies in $y$ have exactly the same separation. The diagonal is bounded by summing (3) over the support. This proves the desired squared bound $P^{1-\kappa+O(\epsilon)+o(1)}$ for each parity, sign and pair of blocks. Sum by the triangle inequality, then use the arbitrariness of $\epsilon$. This proves (1).

As the left side of (1) is independent of the cutoff we may take the infimum of the upper exponents over fixed $\kappa<1/12$. We conclude
$$
 \sum_{y\in\mathcal J\cap\mathbb Z} F_P(y)^2\ll P^{11/12+o(1)}.
$$
The number of crossings in such an interval has the same upper exponent since each contributes at least $1/L^2$ to this sum.

## 3. The exact dilated statistic at one late crossing

At a crossing $N\in E$ define $D_{s,N}, T_N$ as in the [individual dilation note](chatgpt-2026-12-20-ds-heights.md). Let $t=t(N)$, $A=P/t$ and $H=H_N^*=A^2/L^{12}$. For every admissible step, the full contribution from the equal-modulus diagonal costs $O(HL^2/t)$ by $|x_q(y)|\ll L/q$. The absolute cost of the other frequency deletions is $O(H^2 L^3/P)$ by §3 of the [definition](chatgpt-2026-12-20-b-dilated.md) with the multiplier bounded by $H$. For $t\ge P^{3/4}$ both costs tend uniformly to zero, even at the endpoint. The extra shifts in the original square are nonnegative. Thus
$$
  D_{s,N}\ge T_N^2-o(1)\qquad(t\ge P^{3/4},\ s\in\mathscr S).
$$

Now take $11/12<\rho<1$, $S=P^\rho$, and average over admissible integers in $[S,2S]$. Their count is $\gg S$ by the union bound, Mertens and $\pi(2S)=o(S)$. For a fixed $0<\delta<.996-23/24$, uniformly at every prescribed crossing with $t\ge P^{23/24+\delta}$, we obtain
$$
 \mathbb E_s|D_{s,N}-T_N^2|
      \ll L^{-6}+P^{11/12-\rho+o(1)}+P^{-2\delta+o(1)}.
$$
Indeed only the extra shifts remain to bound. At every integer $y$ one has
$$
 \left|\sum_{q\in R_N'}x_q(y)\right|
 \le 2F_P(y)+O(tL^3/P)
$$
since the number of omitted columns above $t$ is $O(1+t^2L^2/P)$ by collisions, and each costs $O(L/t)$. The squared error summed with $w_H(a)$ costs $O(H(tL^3/P)^2)=O(L^{-6})$. On $U\le|a|<2U$ with $1\le U\le N/(8S)$ group $m=sa$. Its multiplicity is $P^{o(1)}$ by the divisor bound. Since $|m|\le 4SU\le N/2$, subdividing the interval of shifts into intervals of length $P$ bounds the mean weighted contribution of the prefix squares by
$$
 \ll P^{o(1)} \min(1,H^2/U^2)
       \left(P^{11/12}/S+U P^{-1/12}\right).
$$
Sum geometrically with a logarithmic loss and use $H\le P^{1/12-2\delta}$. The remaining tail costs $O(L^2 H^2 S/N)$ by counting integers and quadratic decay, negligible in this range. This proves the comparison at the prescribed height. The good short steps may depend on that height. The comparison alone gives no upper bound below $4/9$ for a failed height.

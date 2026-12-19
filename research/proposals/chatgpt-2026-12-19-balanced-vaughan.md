# A balanced bilinear test on an interior interval of prime moduli

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Reduction for independent review. The bilinear upper bound is open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md), especially §§2–3. The decomposition below is the elementary Vaughan identity.
- **Checks** [Rational margins and finite convolution identities](../../scripts/balanced_vaughan_20261219.py)

## 1. One test with two separated weights

Let $P$ tend to infinity, $L=\log P$, $N=P^K$ even, $5/3\le K\le2$. All sums over $q,p,\ell$ below are over primes. Set $t_q=\log_P q$, $a=.501$, $\kappa=.0001$, $U=P^\beta$, and use the following parameters.

| Height range | $c$ | $\beta$ |
|---|---:|---:|
| $5/3\le K\le1.68$ | $.909$ | $.25$ |
| $1.68<K\le1.97$ | $.909$ | $.20$ |
| $1.97<K\le2$ | $.899$ | $.20$ |

Fix a smooth $0\le V\le1$ supported in $(0,1)$ and equal to one on $[.0001,.9999]$. Define
$$
 E(i)=\sum_{P^a<q\le P^c}t_q\left(\mathbf1_{q\mid N-i}-1/q\right),\qquad
 W=\frac1P\sum_{2<\ell\le P}\sum_{q>P,\ q\mid N-\ell}\log q .
$$
For integers $m\ge U$ write
$$
 \begin{aligned}
 A(m)&=\mathbf1_{m\ge UP^\kappa}\,\mu(m)
              \sum_{p\mid m,\ m/U<p<U}t_p,\\
 B(m)&=-\sum_{d\mid m,\ d<U}\mu(d),\qquad
 J(n)=\mathbf1_{n\ \mathrm{prime}}\log_P n .
 \end{aligned}
$$
The first term below uses a free integer variable and the second a prime variable.
$$
 \mathcal T=\frac LP\sum_{m,n\ge U}V(mn/P)
         \big(A(m)+B(m)J(n)\big) E(mn).
$$
Both variables lie between $P^\beta$ and $P^{1-\beta}$ on the support. Also $|A|\le2\beta$, $|B(m)|\le\tau_0(m)$ for the divisor function $\tau_0$, and the free term has $m<U^2$.

**Proposition.** Uniformly over these heights, for all sufficiently large $P$,
$$
                       W+\mathcal T>.009 .                         \tag{1}
$$
There is a strict limiting margin. Thus an upper estimate $\mathcal T\le .009+o(1)$ would force a positive proportion of prime witnesses. If all odd prime rows are smooth, at least one of the two separated terms in $\mathcal T$ must exceed $.0045$. The test keeps the same $N$ and uses no averaging in the height. The [moving cutoff test](chatgpt-2026-12-19-composite-log.md) uses positive composite counts. Here the weights are signed and the two factors are more balanced.

## 2. Centering and trimming the modulus range

Let $E_0$ extend the $q$ range in $E$ to $\sqrt P<q\le P$. By the small-prime and higher-power calculation for prime indices in §2 of the semiprime note and the prime number theorem,
$$
                 P^{-1}\sum_{i\le P}\Lambda(i)E_0(i)
                         =K-1-W+o(1).                              \tag{2}
$$
Indeed the prime indices have total log mass $(K+o(1))P$ in their complements, with $(1/2+o(1))P$ through the square root. The reciprocal centering on the remaining interval subtracts another $(1/2+o(1))P$. Inserting $\log \ell/L$ changes the normalized sums by $o(1)$ since each row has bounded mass and primes below $P/L^2$ are negligible. Prime powers of exponent at least two in the index variable cost $o(1)$ as well.

For prime indices the upper cost per unit $dt$ is $2/d_F(K,t)$ for $1/2\le t\le1$, with $d_F=\max(1-t,(6-K-3t)/6)$, by §3 of the semiprime note. Indeed omit primes through $P^{1/6}$ at negligible cost and sift with exponent $(d_F-\eta)/3$, then let $\eta\downarrow0$. Where $d_F/3>.14$ this uses the same proof with the larger sifting cutoff, since the ratio of the level exponent to the cutoff exponent is three, $C(3)=2$, and the sifting cutoff is below $q$. The terminal strip is covered by the two-variable bound in that note. The crossover is at $K/3\in(a,c)$, so the two removed parts of (2) have total **upper** contribution at most
$$
 H=2\log\frac{1/2}{1-a}-(a-1/2)
      +4\log\left(1+\frac{3(1-c)}{3-K}\right)-(1-c)
$$
up to $o(1)$. The negative terms are from the reciprocal centering. On replacing the surviving sum by its smooth version, the loss is at most $.0005+o(1)$ by the prime number theorem on the two boundary strips and $|E(i)|\le 2+.5+o(1)$ for $1\le i\le P$. Consequently
$$
 W+\frac1P\sum_{i\ge1}\Lambda(i)V(i/P)E(i)
              \ge K-1-H-.0005-o(1) .                              \tag{3}
$$
For fixed $c$ the right side before $o(1)$ increases with $K$ on each of the indicated intervals. The derivative equals $1-12(1-c)/((3-K)(3-K+3(1-c)))$. The checker obtains strict lower bounds $.009074$, $.015546$, $.036003$ respectively by outward bounds on the logarithms.

## 3. Removing the short divisors

For any fixed smooth $V_0$ supported in $(0,1)$, and coefficients $|b_d|\le P^{o(1)}$, we need
$$
  \sum_{d\le UP^\kappa} b_d\sum_{j\ge1}V_0(dj/P)E(dj)
                \ll P^{1-\delta}                                 \tag{4}
$$
for some fixed $\delta>0$. No factorability assumption is required in (4). For each dyad $q\asymp P^t$, $a\le t\le c$, the absolute level $(5-K-2t)/6$ in §3 of the semiprime note exceeds $\beta+\kappa$ by more than $.0002$. One may start the dyads at $P^a$ and truncate the last one. Here is the precise adaptation. For $q>d$ insert the progression $j\equiv N\bar d\bmod q$, now on **all** integers. The zero mode cancels $1/q$ times the integral, and replacing the subtracted full sum in $j$ by its integral has negligible Poisson error. The remaining phase is $e(hN\bar d/q)$ with $e(x)=\exp(2\pi i x)$ and no parity factor. Neither squarefreeness nor oddness of $d$ is needed.

On a divisor block $d\asymp R$ and modulus block $q\asymp Q=P^t$, separate smooth weights and keep $0<|h|\le H_0=10P^\xi RQ/P$ as there. Cauchy in $q$ permits extension to all integers after taking the square, including with initial restrictions to a partial block. The zero determinant costs $P^{O(\xi)+o(1)}\sqrt{PQ}$. For nonzero determinant $k$ the modulus is $[d_1,d_2]\ll R^2$ and $|k|\ll H_0 R$. Estimate (6) of that note is unchanged with $N/2$ replaced by $N$, since $K-t-2(\beta+\kappa)>0$ with fixed slack. The off-diagonal part of the square divided by $P^2$ costs at most
$$
 P^{O(\xi)+o(1)}H_0^2\sqrt{NH_0R/Q}/Q.
$$
The exponent before the frequency losses is at most $3(\beta+\kappa)+t+(K-5)/2<-.0006$. Taking $\xi$ sufficiently small gives (4). This proof also applies when $V_0$ is $V$ multiplied by $\log x$.

## 4. The remaining balanced forms

Use Dirichlet convolution, $\mathbf1(n)=1$ and $\delta_1(n)=\mathbf1_{n=1}$. Let $\mu_<,\Lambda_<$ denote the restrictions to integers below $U$ and $\Lambda_\ge=\Lambda-\Lambda_<$. Then
$$
 \Lambda=\Lambda_<+\mu_<*\log
       -\mu_<*\Lambda_<*\mathbf1
       +(\delta_1-\mu_<*\mathbf1)*\Lambda_\ge .                    \tag{5}
$$
This follows from $\log=\mathbf1*\Lambda$. In (3) the first term vanishes on the support. The second is covered by (4) using $\log j=\log(P/d)+\log(dj/P)$. In the third term group $m$ from $\mu_<*\Lambda_<$ and remove $m< UP^\kappa$ by (4). The remaining $m<U^2$ force the other variable $n\ge U$ since the weight has compact support away from zero and $3\beta<1$.

For each surviving factorization $m=db$ with $d,b<U$ we have $b>P^\kappa$. Occurrences of $b=p^j$ with $j\ge2$ can be discarded at cost $o(P)$ before normalization. Indeed
$$
  \sum_{p^j>P^\kappa,\ j\ge2}\frac1{p^j}\ll P^{-\kappa/2}.
$$
For $p>P^{\kappa/2}$ sum the geometric tail starting at two. For smaller bases sum from the first power exceeding the threshold. This gives the required saving even after the divisor bound on multiplicities and logarithmic weights. Also discard $p\mid d$ when $b=p$, by the same argument with $p^2\mid mn$. Now $\mu(d)=-\mu(m)$ and the normalized coefficient of the third term is exactly $A(m)$ up to the discarded contributions. The same negligible-square estimate covers extra terms in the formula for $A$.

The first factor in the last convolution vanishes below $U$ and is exactly $B(m)$ for $m\ge U$. Replacing $\Lambda_\ge(n)$ by its prime part costs $o(P)$ by the preceding prime-power estimate. Thus
$$
             \frac1P\sum_i\Lambda(i)V(i/P)E(i)=\mathcal T+o(1).
$$
Together with (3) this proves (1). A pointwise upper bound for the remaining signed correlation is still required.

# A single discrepancy test with a free cofactor

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Reduction for independent review. The required pointwise bound is open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md), §§2–3, and [Ford, *Sieve Methods*, part VII, Theorem LS](https://ford126.web.illinois.edu/Sieve_methods_notes_part6.pdf). The signed variant uses [Iwaniec, Theorem 1 and the sentence after (9)](https://bibliotekanauki.pl/articles/1393119.pdf).
- **Checks** [Rational margins and aggregation](../../scripts/free_cofactor_test_20261219.py)

## Statement

Let $P$ tend to infinity, $L=\log P$, $N=P^K$ even and $5/3\le K\le2$. Fix smooth $0\le V\le1$ supported in $(0,1)$ and equal to one on $[.0001,.9999]$. Use $a=.5001$, $c=.9999$, $t_q=\log_P q$, with $q,\ell$ prime. Define
$$
 \begin{aligned}
 W&=\frac1P\sum_{2<\ell\le P}\sum_{q>P,\ q\mid N-\ell}\log q,\\
 E(i)&=\sum_{P^a<q\le P^c}t_q(\mathbf1_{q\mid N-i}-1/q),\\
 R_d&=\sum_{n\ge1} V(dn/P)E(dn).
 \end{aligned}
$$
Write $\mathcal P(z)=\prod_{p<z,\ p\ \mathrm{prime}}p$. For $\theta=.86$ or $.88$ let $D=P^\theta$, $z=D^{1/3}$, and
$$
 \mathcal R_\theta=\frac LP
        \sum_{\substack{P^{.166}<d\le D\\d\mid\mathcal P(z)}}|R_d| .
$$
Then at every such height for sufficiently large $P$,
$$
 \boxed{\qquad W+\mathcal R_{.86}>.0026,\qquad
                W+\mathcal R_{.88}>.029.\qquad}                     \tag{1}
$$
Thus either upper estimate on the corresponding remainder at the displayed threshold up to $o(1)$ would force a positive proportion of prime witnesses. In $R_d$ the integer $n$ is unrestricted. For the first test $n\gg_V P^{.14}$ and $n<P^{.834}$. All $d$ are squarefree, and their prime factors are less than $P^{.86/3}$ in that test. The absolute value is taken **after** summing over all prime moduli and the free variable. This is equivalently the supremum over a single sequence of real coefficients $|b_d|\le1$ on the indicated support of $(L/P)\sum_d b_d R_d$.

## Proof

Use the combined nonnegative sequence
$$
 A_i=V(i/P)\sum_{P^a<q\le P^c} t_q\mathbf1_{q\mid N-i},\qquad
 X=P\int V\sum_{P^a<q\le P^c} t_q/q .
$$
For $d\le D$ write the density identity $\sum_{d\mid i}A_i=X/d+r_d$. Here $r_d=R_d+O_V(1)$ by ordinary summation of the smooth weight. This error is harmless even after summing over all $d$ with divisor weights $P^{o(1)}$ because $\theta<1$. The sieve local density is $g(p)=1/p$, with the dimension-one product condition furnished by Mertens. No prior smallness of $r_d$ is assumed.

The standard upper linear sieve with $s=\log D/\log z=3$ gives
$$
 \frac LP\sum_{(i,\mathcal P(z))=1} A_i
 \le \frac{2(c-a)}{\theta}+
       \frac LP\sum_{d\le D,\ d\mid\mathcal P(z)}|r_d|+o(1),         \tag{2}
$$
since $3F(3)=2e^\gamma$, $X/P\le c-a+o(1)$, and the prime product is asymptotic to $e^{-\gamma}/\log z$. One may approximate the aggregate weights by rational multiplicities and take a limit. Importantly, it is this combined sequence to which the sieve is applied.

The contribution to (2) from $d\le P^{.166}$ is $o(1)$. To see this take coefficients of absolute value at most one, in particular the signs of the combined discrepancies, and apply the absolute completion in §3 of the semiprime note. In a dyad $q\asymp P^t$, $a\le t\le c$, the available level $(5-K-2t)/6$ exceeds $.166$ by more than $.0006$. In detail, $q>d$, and Poisson on $n\equiv N\bar d\bmod q$ cancels the zero mode against the reciprocal mean up to negligible error by Poisson on the full $n$ sum. The phase of the nonzero modes is $e(hN\bar d/q)$ without a parity factor, where $e(x)=\exp(2\pi i x)$. On blocks $d\asymp Y$, $q\asymp Q$ take $0<|h|\le H=10P^\xi YQ/P$. The zero determinant after Cauchy in $q$ costs $P^{O(\xi)+o(1)}\sqrt{PQ}$. Formula (6) of the semiprime note for the other determinants applies since $K-t-2(.166)>0$ with fixed slack. Their contribution to the square divided by $P^2$ is bounded by
$$
 P^{O(\xi)+o(1)} H^2\sqrt{NHY/Q}/Q .
$$
The exponent before frequency losses is at most $3(.166)+t+(K-5)/2<-.0018$, while $t\le.9999$. Taking $\xi$ small enough saves a fixed power. Restrictions to part of a $q$ dyad are allowed before Cauchy. This proves the deletion uniformly.

For the lower comparison, keep just the odd prime indices on the left of (2). They all exceed $z$ on the support for sufficiently large $P$. By §2 of the semiprime note the log mass from $\sqrt P<q\le P$ on odd prime indices, divided by $P$, is $K-1/2-W+o(1)$. Smoothing loses at most $.0004+o(1)$ because there is mass at most two per row in log base $P$ and the total width of the boundary strips is $.0002$.

The cost density of prime rows per unit $dt$ in §3 of the semiprime note is at most $2/d_F(K,t)$ where $d_F=\max(1-t,(6-K-3t)/6)$. For this bound omit primes through $P^{1/6}$ at negligible cost and use sieve cutoff exponent $(d_F-\eta)/3$ with $\eta\downarrow0$. When $d_F/3>.14$ the same proof applies because the exponent ratio is three and the sifting cutoff stays below $q$. The terminal strip uses the two-variable estimate there. The two removed ranges at the ends therefore cost at most
$$
           2\log\frac{1/2}{1-a}
           +4\log\left(1+\frac{3(1-c)}{3-K}\right)+o(1)
$$
since $a<K/3<c$. We conclude that
$$
 W+\mathcal R_\theta\ge K-1/2-.0004-
           2\log\frac{1/2}{1-a}
           -4\log\left(1+\frac{3(1-c)}{3-K}\right)
           -\frac{2(c-a)}{\theta}-o(1).                            \tag{3}
$$
The finite expression increases with $K$, since its derivative is $1-12(1-c)/((3-K)(3-K+3(1-c)))>0$. At $K=5/3$ the checker bounds the two expressions from below by $.002641$ and $.029057$ respectively.

## A signed alternative with a prescribed split

Apply Iwaniec's upper linear sieve in (2) at the same level with any prescribed $M_1M_2=D$, $M_1,M_2>1$. Fix the sieve tolerance sufficiently small compared with both strict margins in (3). The extra main-term loss is then smaller than these margins for all large $P$. In place of $\mathcal R_\theta$ in (1) one may therefore use
$$
 \frac LP\sum_{j\le J}
   \sum_{\substack{r\le M_1,\ s\le M_2\\ rs\mid\mathcal P(z),\ rs>P^{.166}}}
         \alpha_{j,r}\beta_{j,s} R_{rs}
$$
for the coefficients given by that theorem. Here $J$ depends only on the fixed tolerance, both sets of coefficients have modulus at most one, and they are independent of the sequence being sifted. The short-divisor argument absorbs their combined divisor bound. In particular $M_1=M_2=P^{.43}$ is available for the first test. This gives a signed alternative to controlling every divisor error in absolute value. Neither form of the remaining large-divisor estimate is proved here.

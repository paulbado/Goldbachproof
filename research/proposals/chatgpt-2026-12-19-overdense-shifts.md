# Common quotient gaps on cofactors with excess at one height

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Necessary conditions for independent review. Individual exceptional heights remain open.
- **Checks** [Rational margins](../../scripts/overdense_shifts_20261219.py)
- **Inputs** [Cofactor selection](chatgpt-2026-12-19-cofactor-selection.md), [ordinary comparison](chatgpt-2026-12-19-adjacent-model.md), [four-form bound](chatgpt-2026-12-19-shift-anticoncentration.md) §2 and [paired rows](chatgpt-2026-12-19-paired-rows.md).

Let $N=P^K$ be even, $5/3\le K\le1.68$, $L=\log P$, $M=P/L$, $\rho=\varphi(N)/N$, $Z=\rho L^2$. Use the cofactor lists and the family $C$ of the cofactor selection note. Write
$$
 e=.00001,\quad y=.499,\quad a=.954,\quad
 x_b=\log_P b,\quad v_b=K-a-x_b,\quad
 S_b=\mathfrak S(Nb),\quad \nu_b=\frac{S_b}{bL},\quad
 \alpha_b=\rho S_b,\quad g_b=g(K-x_b).
$$
Throughout, $e\le x_b\le y$, $(b,N)=1$, and $g$ is (2) of cofactor selection. A list at $b$ has $B_b(C)$ entries $m=qr$ in increasing order, $\sqrt P<q<r\le P$ prime and $i=N-bm\in C$. Put $R_b=B_b(C)/(M\nu_b)$ and $\nu(E)=\sum_{b\in E}\nu_b$.

## 1. Statement

Suppose that for every odd prime $i\le P$ all prime divisors of $N-i$ are at most $P$. For each line of the following table and all sufficiently large $P$, the set
$$
 E=\{b:x_b>t,\quad \alpha_b\le4,\quad R_b\ge\lambda g_b\}
$$
has $\nu(E)>m_0$.

| $\lambda$ | $t$ | $m_0$ |
|---:|---:|---:|
| 1.838 | .00001 | .000001 |
| 1.82 | .0008 | .00002 |
| 1.75 | .004 | .00002 |
| 1.50 | .0149 | .00003 |
| 1.25 | .025 | .00005 |
| 1.10 | .0308 | .00003 |
| 1.01 | .0341 | .00004 |

For $\sigma=36$ put $\kappa=\lambda-.238$. For $\sigma=8$ put $\kappa=\lambda-.90$. Let $e_{b,h}$ count the consecutive pairs $m,m+h$ in the list with both prime indices exceeding $P^{.999998}$. For **each** $b\in E$ more than $10^{-8}Z$ distinct positive even integers $h<\sigma Z$ satisfy
$$
                 e_{b,h}\ge \kappa\frac{4g_b\nu_b M}{\sigma Z}.       \tag{1}
$$
The normalization uses $\sum_{0<h<\sigma Z,\ 2\mid h}(1-h/(\sigma Z))=\sigma Z/4+O(1)$. The comparison in (1) is with distributing the ordinary list budget $g_b\nu_b M$ uniformly under this weight. No asymptotic formula at a specified gap is assumed.

More than $5\cdot10^{-9}Z$ shifts each satisfy (1) on a set of cofactors in $E$ of mass at least $10^{-8}\nu(E)/36$. Moreover for any fixed $0<d<t$ one can choose
$$
 \left\lfloor\frac{(t-d)L}{24}\right\rfloor
$$
distinct shifts **simultaneously** satisfying (1) at more than $P^d$ common cofactors in $E$. Restrict to $\lfloor P^d\rfloor+1$ such cofactors. In each cofactor and shift cell one may choose more than $P^{1/2-d}$ pairs with all six primes per pair distinct across the whole selection. For instance the fifth line allows $d=.024$, exponent $.476$ for the number of pairs per cell and $\kappa=1.012$ at horizon $36Z$.

The excess restriction separates these configurations from ordinary heights. Indeed let $R_b(I)$ use all odd prime indices. If the same mass bound holds using $R_b(I)$ in place of $R_b$, then
$$
 \sum_b\nu_b(R_b(I)-g_b)^2>m_0(\lambda-1)^2(.229)^2 .
$$
By [individual cofactor mean square](chatgpt-2026-12-19-gcd-mean.md) (1), this happens for at most $O_A(XL^{-A})$ heights in a dyadic interval in the band at fixed $P$, for any fixed $A$. Only this last comparison uses a mean over heights.

## 2. The excess budget

Put $K_0=5/3$, $K_1=1.68$ and $f(s)=(s-a)g(s)$. The signed lower estimate $B_0$ before paying for spans in cofactor selection §6A, and the ordinary integral $W$, satisfy
$$
 \begin{aligned}
 \sum_b v_b\nu_b R_b &\ge B_0(K)-o(1)
          \ge .158616-.09(K_1-K)-o(1),\\
 \sum_b v_b\nu_b g_b &= W(K)+o(1),\qquad
 W(K)=\int_e^y f(K-x)\,dx\le .086295-.10(K_1-K).
 \end{aligned}                                                     \tag{2}
$$
For the first inequality use the chord between the endpoints of the concave lower estimate. The checker adds back $((K-a)y-y^2/2)/36$ in the two endpoint calculations. For the second use the singular harmonic estimate of [small parts](chatgpt-2026-12-19-cofactor-cdf.md) (4). The checker uses the ordinary comparison upper sum at $K_1$ and the lower bound $.10$ for $W'(K)=f(K-e)-f(K-y)$. The endpoint inequalities give $g_b>.229$ throughout, since $g$ increases up to $3/2$ and then decreases.

On $e\le x_b\le t$ the upper density in cofactor selection (1) for $c=1$ is at most $12.5g_b$. On the whole interval the weighted upper density is below $4.262$ by (12) there. The sum of positive excesses in that result permits selection depending on the lists. Consequently for $E'$ defined as $E$ without the restriction $\alpha_b\le4$,
$$
 4.262\nu(E')\ge .158616-.086295\lambda
           -(12.5-\lambda)\int_e^t f(K_0-x)\,dx-o(1).                \tag{3}
$$
Indeed subtract $\lambda W(K)$ in (2), discard the nonpositive terms at $x_b>t$ and use that $f$ decreases on $[3/2,K_1]$ as in cofactor selection §6B. The integral in (3) is bounded above by right endpoint sums of mesh $1/300000$.

Here are uniform local bounds for trimming $E'$. For an odd prime $p$ write $a_p=1-(p-1)^{-2}$, $b_p=(p-1)/(p-2)$. Then
$$
 \alpha_b=\prod_{p\nmid N}a_p\prod_{p\mid b}b_p
       \ge\prod_{p>2}a_p>.65.
$$
The equality follows by cancellation at primes dividing $N$. Also
$$
 \sum_b\nu_b\alpha_b^{24}
 \le y\prod_{p>2}a_p^{25}\left(1+\frac{b_p^{25}-1}{p}\right)+o(1).
                                                                    \tag{4}
$$
To see this, sum $\alpha_b^{25}/(\rho bL)$ over the enlarged range $1\le b\le P^y$, $(b,N)=1$. Expand the second product to the power 25 on squarefree divisors, with local coefficients $b_p^{25}-1$. Use the uniform coprime harmonic estimate from small parts §2 on the remaining factor. The total of the divisor coefficients divided by the divisor is bounded since $b_p^{25}-1=O(1/p)$. The main term is bounded by using $yL$ for the logarithm. The local factors at omitted primes are at least one, by Jensen applied to $a_pb_p$ with probability $1/p$ and $a_p$ otherwise, whose mean is one. This proves (4). The checker bounds (4) divided by $4^{24}$ by less than $3\cdot10^{-8}$, proving the table from (3).

## 3. Local factors at a fixed cofactor

Keep $b$ fixed and $h$ positive even with $h< H=\sigma Z$. Let $S(b,h)$ denote the singular product of the four forms
$$
              m,\quad m+h,\quad N-bm,\quad N-b(m+h).
$$
At $p$ its factor is $(1-r_p/p)(1-1/p)^{-4}$, with $r_p$ the number of forbidden residues. One has
$$
 \frac{S(b,h)}{S_b^2}\le 2\Phi_b(h),\qquad
 \Phi_b(h)=\prod_{p\mid h,\ p>2}\frac p{p-2}
       \prod_{p\mid N^2-b^2h^2,\ p\nmid Nb}\frac p{p-1}.             \tag{5}
$$
Indeed the two unshifted forms have one root at $p\mid Nb$ and two otherwise. If their root set is disjoint from its translate, the local ratio is at most one. If $p\mid h$ it is at most $p/(p-2)$ for odd $p$, with exact factor two at $p=2$. In the remaining overlap case $p\nmid Nb$ and $bh\equiv\pm N\pmod p$. The ratio is $p(p-3)/(p-2)^2\le p/(p-1)$.

Uniformly in $N,b$ one has
$$
 \frac2H\sum_{0<h<H,\ 2\mid h}\Phi_b(h)^{30}
 \le\prod_{p>2}\left(1+\frac{(p/(p-2))^{30}-1+2((p/(p-1))^{30}-1)}{p}\right)+o(1)
 <2\cdot10^{28}.                                                    \tag{6}
$$
The primes above $H$ contribute $1+o(1)$ uniformly since $N^2-b^2h^2$ is nonzero of logarithm $O(L)$, and $L/(H\log H)=o(1)$ by $1/\rho\ll1+\log L$. For the remaining odd primes expand the products into their exceptional residue classes. The class zero and the two possible classes $\pm N/b$ are disjoint at primes where the latter are present. By the Chinese remainder theorem each combination contributes $H/(2j)+O(1)$ for the product $j$ of the chosen primes. The sum of the error coefficients is at most $\prod_{2<p\le H}(1+O(1/p))\ll(1+\log H)^{O(1)}=o(H)$. This proves (6).

For the numerical products in (4) and (6) the checker multiplies out odd primes up to $W_*=1024$. By Bernoulli's inequality the logarithms of the tails are at most $25/(W_*-26)$ and $120/(W_*-60)$ respectively, using $\sum_{n>W_*} n^{-2}\le 1/W_*$. For the lower product in the bound for $\alpha_b$, the tail is at least $1-1/(W_*-1)$.

## 4. Many shifts on each selected cofactor

Set $Y=P/b$ and $z_{b,h}=Ze_{b,h}/(\nu_bM)$. The fixed-cofactor Selberg square from §2 of shift anti-concentration gives
$$
 e_{b,h}\le (384+o(1))S(b,h)Y/(\log Y)^4+o(Y/L^4).
$$
All indices counted exceed the sieve level and $Y\ge P^{.501}$. The errors are uniform before averaging, by the same square with fixed small slack and fixed sufficiently large cutoff on the small primes. If the product vanishes, there are no counted pairs. Using (5), $\Phi_b(h)\ge1$ and $\alpha_b\le4$ gives for large $P$
$$
 z_{b,h}\le 50000\Phi_b(h),
$$
since $2\cdot384\cdot4/(1-y)^4<50000$.

The gap sum in a list is at most $P/b$. Removing edges touching an index at most $P^{.999998}$ costs at most $2(1+P^{.999998}/b)=o(\nu_b M)$ edges, uniformly at each $b$, since the indices are in one class modulo $b$. Therefore
$$
 \frac1Z\sum_{0<h<H,\ 2\mid h}(1-h/H)z_{b,h}
     \ge R_b-\frac1{\sigma\alpha_b}-o(1).
$$
The shifts failing (1) contribute at most $\kappa g_b$ by the decreasing triangular weight. Thus for each $b\in E$, with $D_b$ the set of shifts satisfying (1),
$$
 \frac1Z\sum_{h\in D_b}z_{b,h}
  \ge (\lambda-\kappa)g_b-\frac1{\sigma\alpha_b}-o(1)>.011 .
$$
Hölder and (6) now imply
$$
 (.011/50000)^{30}< (|D_b|/Z)^{29}\frac\sigma2\cdot2\cdot10^{28}.
$$
This gives $|D_b|>\delta Z$ with $\delta=10^{-8}$ in both cases.

## 5. Simultaneous choices

The sum over shifts of $\nu\{b\in E:h\in D_b\}$ exceeds $\delta Z\nu(E)$. Shifts carrying less than $\delta\nu(E)/36$ contribute at most half this lower bound since there are at most $18Z$ shifts. This proves the first common-shift assertion.

For the rectangle take $r=\lfloor(t-d)L/24\rfloor$. Choose a uniform $r$-element subset of the positive even shifts below $H$. Since $r=o(Z)$, for each $b\in E$ the probability that all chosen shifts lie in $D_b$ is at least $(\delta/36)^r$. Some choice thus has common neighborhood of mass at least $m_0(\delta/36)^r\ge m_0P^{-23(t-d)/24}$, using $\log(36/\delta)<23$. Each cofactor there has $\nu_b\le4P^{-t}/(\rho L)$. The number of common cofactors exceeds $P^d$ for large $P$.

In every selected cell (1) gives $\gg P/(bL^4)$ possible starts. Within a pair the four quotient primes are distinct because any common factor would divide $h<\sqrt P$. The two index primes exceed all quotient primes. A used quotient prime $p>P^{.500001}$ excludes at most $2(1+P/(bp))\ll P^{.499999}/b$ starts in the next cell. Choose $\lfloor P^{1/2-d}\rfloor+1$ pairs in each of the retained cells successively. At any stage $O(LP^{1/2})$ primes have been used. The total loss per cell is $O(LP^{.999999}/b)=o(P/(bL^4))$, so the choice succeeds. Repeating an index would repeat its quotient product by uniqueness of the cofactor below $\sqrt P$, already prevented. The gcd of the two rows is exactly $b$.

The fixed-cofactor bound permits these configurations. The unresolved step is to exclude an individual height with the stated excess and common shifts.

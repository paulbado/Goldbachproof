# Positive marks on three through ten factors by a conditional bilinear sieve

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Analytic reduction for independent review. The pointwise upper bound is open.
- **Inputs** [Marked indices](chatgpt-2026-12-19-marked-indices.md), [semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §3, and [Iwaniec, Theorem 1, (8)–(9)](https://bibliotekanauki.pl/articles/1393119.pdf).
- **Checks** [Integer enclosures and the choice of endpoints](../../scripts/ten_factor_marks_20261219.py)

## 1. Statement and cutoffs

Take the notation $P,N=P^K,L,M,t_q,W$ and the centered excess $\mathcal X$ of the marked indices note. Thus $5/3\le K\le2$ and $W$ is the normalized logarithmic mass above $P$ on odd prime indices. For $1/2<t\le1$ use right endpoints $K_+=k/300$, $t_+=j/1000$, including $K=5/3$ in the first cell. Set
$$
 w=1-t_+,\quad a=(5-K_+-2t_+)/6,\quad d=\max(w,a),\quad
 f=a+w/6,\qquad r=f-w .
$$
The starting exponent $h$ and the breakpoint $v$ are
$$
 (h,v)=
 \begin{cases}
 (.027,.140)&K_+\le1.8,\\
 (.022,.095)&K_+>1.8.
 \end{cases}
 \qquad
 z(u)=\begin{cases} h&u\le v,\\ .015&u>v.\end{cases}
$$
Choose the upper endpoint $y=y(k,j)$ by the fixed finite rule of §3 below. It lies between $1/9$ and $.47$. For $P^{.99}<i\le P$ with $\Omega(i)\le10$, let $B_{10}(i;K,t)$ count the distinct primes $p\mid i$ with
$$
         h<u=\log_P p\le y,\qquad P^{z(u)}<P^-(i/p)<p .
$$
Use zero otherwise. All these indices have at least three prime factors, as $p^2<P^{.94}<i$. Every prime factor exceeds $P^{.015}$.

**Proposition.** Uniformly throughout the band, for sufficiently large $P$,
$$
 W+\mathcal X(B_{10})>.022,\qquad
 \mathcal X(B_{10})=\frac1M\sum_{\sqrt P<q\le P}t_q\sum_{i\le P}
 B_{10}(i;K,t_q)\left(\mathbf1_{q\mid N-i}-1/q\right).           \tag{1}
$$
This removes indices with eleven factors from the earlier positive test, with a different choice of marks. It does not isolate the triple products.

## 2. Lower sieve after prescribing an index factor

Divide $(h,y]$ into cells of width $1/1000$. For a cell with right endpoint $U$, write $z=z(U)$ and use the limiting level $\ell$ **on the remaining integer $m=i/p$** given by
$$
 \ell(U)=
 \begin{cases}
 \max(w,f)-U,&U\le\max(w,r),\\
 \max(d-U,6(a-U)/5),&U>\max(w,r).
 \end{cases}                                                     \tag{2}
$$
Only cells with $\ell>2z$ are used. This level is nonincreasing in $U$. Indeed $6a=6f-w$, so when $U>r$ the interpolated level $6(a-U)/5$ is at most $f-U$.

The elementary or absolute level $d-U$ follows by the prescribed-prime argument of the marked indices note. We justify any improvement in (2). First work on $t$ intervals bounded away from one. Use a fixed smooth nonnegative minorant for the index interval $[0,P]$ after rescaling, with integral arbitrarily close to one. For each fixed prime $p$ in the cell apply Iwaniec's lower linear sieve to the sequence on $m$, summed over the prime moduli in a dyad, with the weight on $pm$ and with the usual $\log q$ factor. Its continuous main term per modulus is $P\int W_0/(pq)$, where $W_0$ is the rescaled minorant. The density at $b\mid m$ on sieve divisors is $1/b$, since every prime below the cutoff $P^z$ and $p$ itself are smaller than $q$. The prime-power and product conditions follow as in §3 of semiprime indices. Real weights may be handled by approximation by scaled multiplicities, or by applying the result to level sets and integrating, since the coefficients do not depend on the sequence.

Write $R,S$ for **total** length exponents after incorporating $p$ into one side of the bilinear remainder, so $R+S=U+\ell$. Use these assignments when they improve the absolute level.

- If $U\le\max(w,r)$ and $f>d$, take $R=r,S=w$ and place $p$ on a side of size at least $U$.
- For the interpolated choice take $R=U,S=6(a-U)/5$. This has $S\le w$ because $U>r$.

In each improving case $R,S>0$, $S\le w$, $R+S\le f$, and
$$
                    3(R+S)+t_++(K_+-5)/2-S/2=0 .                \tag{3}
$$
When $t_+=1$ there is no improvement over $d$, and one uses the absolute estimate on the compact part of this last cell.

For a rigorous use of limiting exponents take $\eta>0$ sufficiently small for the fixed finite mesh, discard the $p$ strip $U-4\eta<u\le U$ from the lower estimate and use total lengths $P^{R-\eta}$ and $P^{S-\eta}$. Divide the length on the chosen side by $P^{U-4\eta}$ **before** applying Iwaniec's theorem. Both sieve lengths exceed one even when the chosen exponent equals $U$. The conditional level exponent is $\ell+2\eta$ on this smaller $p$ interval, so the sieve cutoff obeys the required square-root constraint. The missing reference mass is $O(\eta)$ per fixed cell in the limit, and only a lower estimate is required. Let $P$ tend to infinity before sending the sieve tolerance, $\eta$ and the loss of integral of the minorant to zero.

By Iwaniec's theorem the bilinear coefficients are independent of the sequence, hence independent of $p$ on this cell. Use the squarefree restriction after his (9). The prime $p>P^z$ can be absorbed into the chosen factor with no new common-factor constraint, since both original sieve divisors are supported on primes below $P^z$. The largest prime of the enlarged factor determines $p$, so the coefficients remain bounded. Summing the signed remainder over $p$ before estimating its absolute value now gives exactly the two lengths used above. This use of a **common** choice of sieve lengths avoids a dependence of the opposite coefficient on $p$.

For completeness the completion argument of §3 of semiprime indices applies on all multiples of the enlarged divisor, with $N$ in the phase and no parity sign. The diagonal saves a power since $t+S-\eta\le1-\eta$. For the nonzero determinant the condition $K-t-2(R+S)\ge 2/9$ follows from $R+S\le f\le (6-K-3t)/6$. By (3) the squared error divided by $P^2$ has exponent at most $-11\eta/2$ before the arbitrarily small Fourier losses. Indeed subtract $\eta$ from each length exponent in the expression on the left of (3). This proves (2). The terminal interval tending to $t=1$ may be restored exactly as in §3 of marked indices using nonnegativity of the mark and the ordinary rough upper bound.

## 3. Prices and finite choice of the upper endpoint

Let $C(s)=s e^{-\gamma} F_{\rm lin}(s)$ and $E(s)=s e^{-\gamma} f_{\rm lin}(s)$ be the two linear sieve functions. The ordinary rough count is $R_0(s)=\sum_{j\ge1} R_j(s)=(C(s)+E(s))/2$, with $R_j$ the fixed multiplicity functions of the marked indices note. These identities follow from the two delay equations. The ratios $C(s)/s$ and $E(s)/s$ respectively decrease and increase by the argument in [composite marginals](chatgpt-2026-12-19-composite-marginals.md) §2.

The initial cutoff $P^h$ costs at most $(C(7)-E(7))/d$ in centered upper mass per unit of $t$, since $d/h\ge7$ and $C-E$ is decreasing. The cost of the prescribed-prime cell $(U-.001,U]$ is bounded above by
$$
      \frac{C(9)/9-E(\ell/z)/(\ell/z)}{z(1000U-1)} .               \tag{4}
$$
Indeed the reference at $p$ per unit of reciprocal prime measure is $R_0((1-u)/z)/(1-u)$, bounded by $C(9)/(9z)$ since $(1-u)/z>9$. The lower sieve gives $E(\ell/z)/\ell$ after integration over the same reciprocal prime measure. Its measure is at most $1/(1000U-1)$. Formula (4) uses the one-sided comparison with the ordinary mass in place of the full sieve gap.

For each $(k,j)$ choose $y$ among the multiples of $.001$ above $h$ and below $.5$ with $y\ge1/9$ and $\ell(y)>2z(y)$, stopping the list at the first failure of the latter level condition. Minimize the certified upper price
$$
       R_0(1/y)+\sum_{h<U\le y}
          \frac{C(9)/9-E(\ell(U)/z(U))/(\ell(U)/z(U))}
               {z(U)(1000U-1)} .                                 \tag{5}
$$
Use the integer upper bounds of the checker to compare prices, with ties resolved by smaller $y$. The endpoint is recorded in its dictionary $\mathrm{ends}[k,j]/1000$. This finite rule only uses the exponents. The check confirms a nonempty list and $y<.47$ everywhere.

## 4. Truncation and lower bound

Without the upper bound on $\Omega(i)$ the exact mark identity (3) of marked indices holds with initial cutoff $P^h$ since $z(u)\le h<u$. The same argument as its (5) subtracts the price (5) and the initial cost from $K-1/2$, integrated over the $t$ cells. A discarded mark has $i=pm$ with $h<u<.5$, $P^-(m)>P^{z(u)}$ and $\Omega(m)\ge10$. Enlarge to all such pairs independently of $t$. They cost at most
$$
 (K_+-1/2)\int_h^{1/2}
       \sum_{j\ge10}R_j\left(\frac{1-u}{z(u)}\right)
                         \frac{du}{u(1-u)}+o(1).                  \tag{6}
$$
This is exactly the small-prime subtraction of §5 of marked indices. Both factor lengths exceed a fixed power, $z$ is constant on either side of $v$, and each product is counted with bounded multiplicity since $p>P^{.022}$. The nonprincipal large sieve estimate there therefore applies with the same power savings. The reciprocal contribution to the discarded excess can only reduce the loss.

The checker rounds the argument in (6) up on a grid of width $1/2000$ and bounds $R_j$ using right values and left denominators. For (5) it uses mesh $1/40000$ for the delay equations, upper values for $C$ and $R_0$ and lower values for $E$. It rounds $\ell/z$ down, clipping at $9$ by monotonicity of $E(s)/s$. The initial cost is bounded with $C(7)$ rounded up and $E(7)$ rounded down. Using the lower height endpoint in the positive term and the upper endpoint in (6), the certified minimum lower bounds before the vanishing errors are $.0223134$ through $K=1.8$ and $.0272697$ for larger heights. This proves (1). It does not rule out a counterexample concentrated on the remaining marked types.

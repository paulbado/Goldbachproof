# Two prime-count tests on the same row, with deficits through nine factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. No individual height is excluded.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md) §§2–3, [marked indices](chatgpt-2026-12-19-marked-indices.md) §§3–4, the arbitrary subsets of [common moduli](chatgpt-2026-12-19-common-moduli.md) §2 and the [rough-count recurrence](chatgpt-2026-12-19-large-factor-indices.md) §3.
- **Checks** [Rational sieve gap, tails and endpoint comparisons](../../scripts/unweighted_prime_pairs_20261219.py)

## 1. The paired condition

Write $N=P^K$ even, $5/3\le K\le2$, $L=\log P$, $M=P/L$. Let $\ell$ range over the odd primes through $P$, and $q,r$ over primes in $(\sqrt P,P]$. Use $t_q=\log_P q$, $\nu_q=t_q/q$ and
$$
 m_q=\frac qM\sum_{\ell:\ q\mid N-\ell}1,\qquad
 W=\frac1M\sum_\ell\sum_{p>P,\ p\mid N-\ell,\ p\text{ prime}}\log_P p .
$$
Take $z(t)=.035$ for $t\le.8$, $.030$ for $.8<t\le.9$, and $.025$ for $.9<t\le1$. Define the deficit and the combined score
$$
 D_q^*=\frac qM\sum_{\substack{1<i\le P,\ P^-(i)>P^{z(t_q)}\\2\le\Omega(i)\le9}}
       \left(\frac1q-\mathbf1_{q\mid N-i}\right),\qquad
 J_q=\min(m_q,1+D_q^*) .
$$
Prime factors are counted with multiplicity. For $c\ge u>0$, let $R(c,u)$ be the number of $\ell$ for which **two distinct** primes $q,r$ divide $N-\ell$ and satisfy $J_q>c$, $J_r>u$.

**Proposition.** For every line of the table, if $K_0\le K\le2$ and $W=0$, one has $R(c,u)>\delta M$ for sufficiently large $P$.

| $K_0$ | $c$ | $u$ | $\delta$ |
|---:|---:|---:|---:|
| $5/3$ | 1.02 | .46 | .009 |
| 1.70 | 1.02 | .56 | .007 |
| 1.75 | 1.02 | .70 | .004 |
| 1.80 | 1.02 | .83 | .004 |
| 1.85 | 1.02 | .95 | .006 |
| 1.86 | 1.02 | .98 | .004 |
| 1.87 | 1.01 | 1.01 | .003 |
| 1.90 | 1.05 | 1.05 | .012 |
| 1.92 | 1.10 | 1.10 | .010 |
| 1.96 | 1.20 | 1.20 | .004 |
| 1.99 | 1.25 | 1.25 | .008 |

Thus from $K=1.87$ onward both moduli have an excess in the unweighted prime count and a positive deficit on the indicated composite indices. On the first line the second prime count need only exceed $.46M/r$, and its deficit may be negative. A pair cannot be repeated on two different rows since $qr>P$.

## 2. A one-sided estimate for every subset

For any subset $Q$ of moduli the following two upper bounds hold with uniform additive errors, even when $Q$ depends on the counts:
$$
 \begin{aligned}
 \sum_{q\in Q}\nu_q(m_q-1-D_q^*)&\le e+o(1),\qquad e=.0016,\\
 \sum_{q\in Q,\ t_q\ge.8}\nu_q\big(m_q-G(t_q)\big)&\le o(1),
                 \qquad G(t)=\frac{12}{5-K-2t}.
 \end{aligned}                                                    \tag{1}
$$
For the second bound the absolute completion level $d=(5-K-2t)/6$ satisfies $1/6\le d<.29$ on this range. Use the upper sieve of semiprime indices §3 with exponent $.12$ on the index. It covers all sufficiently large prime indices and gives $2/d$ since $d/.12<3$. Small prime indices cost $o(M)$ over all moduli by bounded logarithmic mass. Work on fixed fine subintervals with the infimum level, then let the mesh tend to zero.

In the first bound first include all $\Omega(i)\ge2$ in the deficit. Up to $o(1)$ the left side is the centered excess of **all** $P^z$-rough indices, since the omitted prime indices below $P^z$ cost $o(M)$, and the prime reference is $1+o(1)$ after normalization. On each of the three exponent intervals with right endpoint $y$ use the absolute level $d=(3-2y)/6=20z/3$. This is available throughout by $K\le2$. Apply the upper and lower linear sieves to the actual and reciprocal sequences as in marked indices §3. The price per unit of $\nu_q$ is at most $2\rho(17/3)/d$, by the linear sieve gap at $d/z=20/3$, with $\rho$ Dickman's function.

For both estimates insert $\mathbf1_{q\in Q}$ before Cauchy as in common moduli §2. The main terms retain the actual selected reciprocal sums, since only a bound by one for this new coefficient is used in the remainders. Work first up to $t=1-\eta$ and approach the levels from below. In the terminal strip the two-variable bound of semiprime indices §3 for rough indices uses a sieve cutoff $P^{.025}$, no larger than any of our cutoffs, and gives $O(\eta)+o(1)$ after normalizing. Send $\eta$ to zero after the asymptotic limit.

Deleting $\Omega(i)\ge10$ can only increase the first left side by their **reference** mass, since their actual count appears with a positive sign before deletion. It thus costs at most $\sum_{j\ge10}R_j(1/z)$ per unit of reciprocal mass, with the recurrence of large-factor indices §3. Mertens bounds the mass on each whole interval by its length up to $o(1)$. The checker gives
$$
 \sum_{(x,y]}(y-x)
       \left(\frac{2\rho(17/3)}{d}+\sum_{j\ge10}R_j(1/z)\right)<.001528 .
$$
It uses left sums for $s\rho(s)=\int_{s-1}^s\rho(v)\,dv$ and upper rectangles for the $R_j$ recurrence. All terms are rounded upwards.

## 3. Clipping the strong moduli

Put $v=.925$, $\beta=c/u-1$ and
$$
 f(t)=t(1-c/G(t)),\qquad A=f(v),\quad
 h=\max(0,A-\beta(K-1)),\qquad
 E=\frac{(12+c(K-1))(1-v)^2}{2v(3-K)} .
$$
Call $J_q>c$ strong and $J_q\le u$ weak. The second part of (1) implies
$$
 \sum_{q\text{ strong}}\nu_q(m_q-c)
   \le \frac1M\sum_\ell\sum_{q\mid N-\ell,\ q\text{ strong}}\min(t_q,A)+E+o(1).  \tag{2}
$$
Indeed $A>.8$ on each indicated range. Below $.8$ drop the subtraction. Above $.8$, on the strong set the replacement of $t_q(m_q-c)$ by $m_q f(t_q)$ has total excess $o(1)$ or less after division by $q$ and summation, by (1) with the bounded nonnegative multiplier $c/G(t_q)$. Such multipliers follow by integrating over level sets. Now $f$ increases, $f(t)\le t$, and $f(t)-A\le f'(1)(t-v)$ for $t\ge v$. The excess after clipping is at most
$$
        \int_v^1 f'(1)(t-v)G(1)\,dt/v+o(1)=E+o(1)
$$
by the same subset bound and Mertens.

For $J_q\le c$ the positive part of $m_q-c$ is bounded by $(m_q-1-D_q^*)_+$. For weak moduli use instead
$$
              m_q-c=-\beta m_q+(1+\beta)(m_q-u).
$$
Their last positive part is bounded in the same way at threshold $u$. Together the positive errors cost at most $(1+\beta)e+o(1)$ by the first bound of (1) on the single subset where its summand is positive. This argument includes $u=c$.

## 4. Charging a strong modulus without a partner

For each row set $X_\ell=\sum_{p\le\sqrt P}v_p(N-\ell)\log_P p$ over primes and let $w_\ell$ be its contribution to $MW$. By semiprime indices §2, $\sum X_\ell=(1/2+o(1))M$, and rows with a repeated factor above $\sqrt P$ cost $o(M)$. Write
$$
 C_\ell=\sum_{q\mid N-\ell,\ q\text{ strong}}\min(t_q,A)
           -\beta\sum_{q\mid N-\ell,\ q\text{ weak}}t_q .
$$
If the row is not counted by $R(c,u)$, it has no strong modulus or just one. In the latter case every other large modulus through $P$ is weak. Their sum of exponents is at least $K-X_\ell-w_\ell-1-o(1)$ off the repeated-factor exceptions. Consequently in either case
$$
               C_\ell\le h+\beta(X_\ell+w_\ell)+o(1).
$$
On a counted row simply use $C_\ell\le K$. The full logarithmic mass gives $\sum_q\nu_q(m_q-c)=K-(1+c)/2-W+o(1)$. Inserting (2) and the weak charges proves the unconditional tradeoff
$$
 \boxed{(1+\beta)W+(K-h)R(c,u)/M
     \ge K-(1+c+\beta)/2-h-E-(1+\beta)e-o(1).}                      \tag{3}
$$
The right side before vanishing errors exceeds $(K-h)\delta$ throughout each stated range. Indeed the difference increases since the upper slope of $h$ is at most $vc/12$ and $E'\le(12+2c)(1-v)^2/(2v)$. The script verifies the slope and each left endpoint by rational arithmetic. The result is a paired obstruction on a prescribed height, with the symmetric conclusion confined to the upper subrange.

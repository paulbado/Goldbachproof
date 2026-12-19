# Positive marks on three through nine factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Analytic reduction for independent review. Pointwise exclusion remains open.
- **Inputs** [Ten-factor marks](chatgpt-2026-12-19-ten-factor-marks.md), [modulus frequency](chatgpt-2026-12-19-dual-modulus.md) §2, [two original frequencies](chatgpt-2026-12-19-dual-shifts.md) §1 and [marked indices](chatgpt-2026-12-19-marked-indices.md) §§2–5.
- **Checks** [Integer enclosures including numerical parameters](../../scripts/nine_factor_marks_20261219.py), requiring NumPy.

## 1. Result and parameters

Use the notation and centered sign of the ten-factor note. For even $N=P^K$, $5/3\le K\le2$, let $M=P/\log P$, $t_q=\log_P q$ for prime $q$, and $W=M^{-1}\sum_{2<\ell\le P,\ \ell\ \mathrm{prime}}\sum_{q>P,\ q\mid N-\ell}t_q$. Define
$$
 B_9(i;K,t)=
 \#\{p\text{ prime}: p\mid i,\quad h<u=\log_P p\le y,\quad
                  P^{z(u)}<P^-(i/p)<p\}
$$
when $P^{.99}<i\le P$ and $\Omega(i)\le9$, and zero otherwise.

**Proposition.** With the fixed parameters below, uniformly for sufficiently large $P$,
$$
 \boxed{W+\frac1M\sum_{\sqrt P<q\le P}t_q\sum_{i\le P}
        B_9(i;K,t_q)(\mathbf1_{q\mid N-i}-1/q)>.009.}             \tag{1}
$$
The right side can be replaced by $.031$ for $5/3\le K\le1001/600$. Each marked index has $3\le\Omega(i)\le9$ since $p^2\le P^{.94}<i$. If $W=0$ a positive excess on these products is necessary. The estimate does not prove such an excess impossible.

Use cells open on the left and closed on the right, including $K=5/3$ in the first one. Write $[K_-,K_+]$ and $[t_-,t_+]$ for their closures of widths $1/600$ and $1/2000$, with $k=600 K_+$. Take the row of the checker's integer table `PARAMS` for the enclosing $K$ interval of width $1/60$, in increasing order from $5/3$. Divide each entry by $2000$. The first entry gives $h$, and the $47$ entries in that same row give $z(u)$ on successive intervals of width $.01$ from zero. In particular $.0125\le z(u)\le h\le.04$. Choose $y=y(K,t)$ on the grid of width $1/2000$ by §3.

## 2. Conditional levels

Set
$$
 w=1-t_+,\quad a=(5-K_+-2t_+)/6,\quad f=a+w/6,\qquad
 g=\max(0,(2t_- -K_+)/18).
$$
For $0\le s\le w$ define
$$
 \begin{aligned}
 m(s)=\min\Big\{&
 (K_-+1-3t_+-s)/18,\ (2K_-+2-5t_+-2s)/66,\ (K_- -1)/24,\\
 & (5K_- -1-8t_++s)/66,\ (5K_- -1-8t_+-2s-.12)/48\Big\}.
 \end{aligned}
$$
When they improve on $w$, the limiting total levels $a+s/6+g$ and $a+s/6+m(s)$ are available with bilinear factors $r,b$ of length exponents equal to the total minus $s$, and $s$, respectively. For the second use only the improving cases $m(s)>0$. The first follows from the two-frequency estimate if $g>0$ and from ordinary completion otherwise. For ordinary completion and an intermediate split $s$, the off-diagonal exponent is $3(a+s/6)+t_++(K_+-5)/2-s/2=0$ before the level reduction. The second follows from (4) of the modulus frequency estimate, with the last entry of $m(s)$ ensuring its (6) for prime factors of $b$ up to $P^{.04}$. All parameters are conservative on the entire cell. The two-frequency estimate at the actual height and dyad allows a larger $r$ if its gain exceeds $g$. Whenever a level is at most $1-t$ the elementary estimate suffices. All comparisons are limiting ones with an arbitrarily small fixed loss in the lengths. For the **initial** upper sieve at $P^h$ take
$$
                  d=\max(w,f+g,f+m(w)).
$$

For a prescribed $p$ in a cell with right endpoint $U$ of width $1/2000$, we need a level $\ell$ on $i/p$. Use the largest of the following candidates.

1. The elementary level $w-U$.
2. Place $p$ in $r$. For $D(s)=a+s/6+g$ or $D(s)=a+s/6+m(s)$, take
$$
 \ell_D=\min\left(D(w)-U,\
           \min_{(b_0,c,e)}\frac{6(e(a-U)+b_0)}{5e+6c}\right),   \tag{2}
$$
where $D(s)-a-s/6=\min (b_0-cs)/e$ uses the entries just given, or the single triple $(g,0,1)$. Indeed, $D(s)$ increases and $D(s)-s$ decreases. The second argument is the largest $s$ satisfying $D(s)-s\ge U$ when $s$ is allowed to vary on the real line. If it is between $0$ and $w$ take this $s$, so $D(s)-U=s$. If larger take $s=w$. Ignore nonpositive levels. If $m(s)\le0$ at that split, the choice with $g$ already does at least as well.
3. When $U\le w$ place $p$ in $b$, using $s=w$ and level
$$
 f+\delta_p-U,\qquad
 \delta_p=\max\left(0,\min\left(m(w),\frac{K_- -t_+-1+f-U}{5}\right)\right).
$$
For $\delta_p=0$ this uses ordinary completion. Otherwise $p$ fits the first split factor $b_1$ in (5) of the modulus frequency note. In its notation $j_0-r_0-2x=K-t-1+(5-K-2t)/6+w/6-5\delta_p\ge U$. Put $p$ in $b_1$ first. The other prime factors, all of exponent at most $.04$, can be moved there one at a time until what remains fits the second cap. The two caps sum to at least $w+.04$ by our last constraint on $m(w)$, so the first is never exceeded. This verifies the required split even for $U>.04$.

For either placement, use the prescribed-prime argument in §2 of the ten-factor note. In particular, use a common pair of sieve lengths across the $p$ cell and sum over $p$ before estimating the signed remainder. A reduction of both positive total length exponents by $\eta$ and deletion of the last $4\eta$ of the $p$ cell suffice. If $s=0$ use the absolute estimate. The cutoff $P^{z(U)}$ is allowed because only $\ell>2z(U)$ is used, and $d/h\ge5$ for the initial sieve. The enlarged factor has unique largest prime $p$ and the other sieve factors are supported on primes below $p$. These are precisely the squarefree bilinear coefficients of the cited estimates. As before restrict to $t\le1-\tau$ at first, using nonnegativity and the ordinary rough bound for marks on the terminal strip, and the terminal dyad estimate for prime indices. The gains are used on fixed cells only where positive. Equality of a limiting total level with the elementary level presents no issue after shrinking the lengths.

## 3. Retaining the reciprocal term when deleting marks

Use $R,C,E,R_j$ as in the cited notes, so $R=(C+E)/2=\sum_{j\ge1} R_j$. Write $V=\sum_{j\ge9}R_j$ and $T=2000$. For $U$ on the grid above $h$, set
$$
 H_U=\int_{U-1/T}^{U}
   \left[V\left(\frac{1-u}{z(U)}\right)-V\left(\frac{1-u}{u}\right)\right]
       \frac{du}{u(1-u)}.
$$
This is the limiting ordinary mass in units $M$ of pairs $(p,m)$ in this cell with $pm\le P$, $P^{z(U)}<P^-(m)<p$ and $\Omega(m)\ge9$. The subtraction enforces the strict upper limit on the least factor. Equality costs $O(P^{1-h})$ products by counting multiples of $p^2$, up to bounded multiplicity. Both the lower index limit and this equality cost $o(M)$ in every total log mass.

For any choices of endpoints put $y_*=\max_t y(K,t)$. By §5 of marked indices the actual loss on deleting all marks with $\Omega(i)\ge10$ is at most
$$
                 (K_+-1/2)\sum_{h<U\le y_*} H_U+o(1).             \tag{3}
$$
Indeed enlarge over $t$ only, keeping the upper condition $P^-(m)<p$. In the small-modulus subtraction this condition may be imposed by replacing $p$ in the inequality by $P^{u_0}$ with $u_0$ the lower endpoint of its exponent subcell. This gives an inner approximation by independent conditions on $p$ and $m$. Its ordinary mass tends to the desired integral as the subcell width tends to zero by continuity of $V$, so the same lower bound on the small-prime mass applies. Each subcell stays within one constant $z$ sector. Both lengths exceed fixed powers after removing $pm<P/(\log P)^2$, so the same large sieve argument applies. In contrast to the actual loss, the ordinary reciprocal term is known cell by cell and gives back $H_U/2000$ for each retained $t$ cell with $y\ge U$.

It follows by the mark identity and the price calculation in the ten-factor note that the left side of (1) is at least
$$
 K_- -\tfrac12-(K_+-\tfrac12)\sum_{h<U\le y_*}H_U
 -\frac1{2000}\sum_{t\ \mathrm{cells}}\left(\frac{C(d/h)-E(d/h)}{d}+Q(y)\right)-o(1),
$$
where
$$
 Q(y)=R(1/y)+\sum_{h<U\le y}\left(
 \frac{C(9)/9-E(\ell/z(U))/(\ell/z(U))}{z(U)(TU-1)}-H_U\right).
$$
In particular, the reference credit here is confined to the cells where the mark was used.

Choose the least minimizer of the checker's upper bounds on $Q(y)$ among endpoints $1/9\le y\le .47$ satisfying $\ell(U)>2z(U)$ for every $h<U\le y$. The array `ends[k]` gives $2000y$ in increasing order of $t$. This numerical choice does not depend on arithmetic data at $N$.

The script rounds the levels down on a grid of width $1/1800000$. It uses both enclosures of $V$ on mesh $1/5000$ by its defining recurrence, using the right function value and left denominator for upper bounds, and reversing these for lower bounds. For $H_U$ use each numerator and each denominator factor separately in the required direction. The deduction (3) uses upper values and the credit in $Q$ uses lower values. For the sieve functions the mesh is $1/80000$, with arguments in $E(s)/s$ and $C(s)-E(s)$ rounded down and clipped at $9$ by monotonicity. The ordinary reference bound in $Q$ applies since $(1-u)/z(U)>9$. All recurrences round outwards at scale $10^{11}$. The minimum lower bound before vanishing errors is $.00997767658$, attained in the final height cell. The first gives $.03107459191$. This proves (1).

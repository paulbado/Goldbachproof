# Simultaneous excess at every retained cofactor and every marked prime

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Assumptions** The analytic inputs of the paired-row and cofactor notes. Section 4 also uses [the short-cycle constructions](chatgpt-2026-12-19-cofactor-cycles.md).
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Necessary condition on the upper part of the band. No pointwise exclusion.
- **Dependencies** [Paired rows](chatgpt-2026-12-19-paired-rows.md), [small parts](chatgpt-2026-12-19-cofactor-cdf.md) for (4), [cofactor moments](chatgpt-2026-12-19-cofactor-moments.md) for notation, [rational checks](../../scripts/joint_excess_20261219.py).

## Statement

Use the assumptions and final set $C$ of the paired-rows note. Assume $1.812\le K\le2$. Write $L=\log P$, $M=P/L$, $t_y=\log_P y$, $s=.500001$, $b=.999998$ and $\kappa=1.001$. A pair consists of an index $i\in C$ and two of the distinct primes $q,r>\sqrt P$ dividing $N-i$. Its cofactor is $d=(N-i)/(qr)$. A row may supply up to three different unordered pairs.

There is a set of retained pairs and a set $F$ of marked large primes with all the following properties for sufficiently large $P$.

- Every retained pair has at least one endpoint in $F$.
- For $r\in F$ let $k(r)$ count the **distinct indices** on retained pairs incident with $r$. Every such prime satisfies $k(r)>\kappa M/r$, and
$$
 \frac1M\sum_{r\in F} f_K(t_r)\left(k(r)-\frac{\kappa M}{r}\right)>0.0003,
 \qquad
 \frac1L\sum_{r\in F}\frac{\log r}{r}>0.000018.
$$
- For each cofactor $d$ occurring on a retained pair let $A(d)$ count the retained pairs at $d$. These necessarily have distinct indices since a fixed $d$ determines the unordered pair on a given row. **Every** such $d$ satisfies
$$
 A(d)>\lambda\,g(K-t_d)\frac{P\mathfrak S(Nd)}{dL^2}. \tag{1}
$$

Here $f_K$ is the weight of the paired-rows note, $\mathfrak S$ is the singular factor of the small-parts note and $g$ is the unrestricted geometric profile of unordered pairs in the cofactor-moments note,
$$
 g(v)=
 \begin{cases}
 \log(2v-1)/v,&1\le v\le1.5,\\
 -\log(v-1)/v,&1.5\le v\le 2.
 \end{cases}
$$
Use any line in the table with $K\ge K_0$.

| $K_0$ | $\lambda$ |
|---:|---:|
| 1.812 | 1.001 |
| 1.815 | 1.02 |
| 1.82 | 1.05 |
| 1.85 | 1.23 |
| 1.89 | 1.45 |
| 1.90 | 1.50 |
| 1.92 | 1.60 |
| 1.95 | 1.73 |
| 1.97 | 1.81 |
| 2 | 1.90 |

Both comparisons are with the full reference profiles. The cofactor profile has no restriction to marked primes, and $\kappa M/r$ refers to the full index set.

## 1. Distribute each row's weight among its pairs

Set $a=.94$, $z=.75$, $c_K=(a/2)/(3z-K)$. In this range
$$
 f_K(t)=\min(t,a)-a/2+c_K(z-t)_+ .
$$
Begin with all pairs on the rows of $C$. Assign a weight $w(e,r)$ to each endpoint $r$ of each pair $e$.

- On a row with just two large primes, assign $\min(t_r,a)-a/2$.
- On a row with three large primes, assign $f_K(t_r)/2$ to each of the two pairs containing $r$.

The weights are nonnegative and fixed through all subsequent deletions. The total at one prime on one index is at most $f_K(t_r)$. The sum across a row is at most $3/2$. In the row inequality (2) of the paired-rows note the double rows now give equality after truncation at $a$, and the triple rows are unchanged. Hence (3) of that note and the same charges for removed rows give
$$
 \frac1M\sum_{e}\sum_{r\in e}w(e,r)\ge T(K)-.000085-o(1). \tag{2}
$$
Here and below $r\in e$ denotes a prime endpoint. The same argument starts with these weights on all of $C_0$ before restricting to $C$.

Let $v=K-t_d$ for a pair $e$ at $d$. Then $t_r+t_q\le v$. The weight summed over the two endpoints is bounded by
$$
 H_K(v)=\max\left(v-a,\ \frac{v-a+c_K(1/4+(5/4-v)_+)}{2}\right). \tag{3}
$$
For double rows the first term suffices. For triple rows put $u=t_q+t_r$. With both exponents at least $1/2$, convexity gives
$$
 (z-t_q)_+ +(z-t_r)_+\le 1/4+(5/4-u)_+.
$$
To replace $u$ by $v$, note that $0\le v-u=\log_P(N/(N-i))=O(P^{1-K}/L)$. Thus in (3) we allow an additive $O(P^{1-K}/L)$ on the right. This costs $o(1)$ in total after normalization since $|C|\ll M$ and there are at most three pairs per row.

## 2. Deleting small counts on either side

Start with all large primes in $C$ marked. Let $\mathcal A$ denote the current pairs and $F$ the current marks. Use
$$
 B=\frac1M\sum_{e\in\mathcal A}\sum_{r\in e\cap F} w(e,r)
 -\kappa\sum_{r\in F}\frac{f_K(t_r)}r .
$$
Initially $B\ge T(K)-\kappa I(K)-.000085-o(1)$ by (2) and Mertens as in the paired-rows note. Repeatedly perform any applicable operation.

1. Unmark $r$ when $k(r)\le\kappa M/r$. Discard pairs without a marked endpoint.
2. If any represented $d$ fails (1), discard all the pairs at $d$.

The first operation cannot decrease $B$, by the upper bound $f_K(t_r)$ per index at $r$. Each cofactor pays for the second operation at most once. Every such $d$ is coprime to $N$ by the repetition property in the original $C$. Indeed, a common prime would divide the prime index on every row at that $d$, forcing identical indices. Also $1\le d\le P^{K-1}$ and $1\le v\le 2$.

Write $\nu_d=\mathfrak S(Nd)/(dL)$. The entire cost of the second operation is at most
$$
 \lambda \sum_{d\le P^{K-1},\ (d,N)=1}\nu_d\,g(K-t_d)H_K(K-t_d)+o(1)
 =\lambda J_H(K)+o(1),\qquad
 J_H(K)=\int_1^K g(v)H_K(v)\,dv . \tag{4}
$$
This follows from (3) and the uniform mean (4) of the small-parts note by partial summation. The continuous weights have uniformly bounded variation.

Section 3 proves
$$
 T(K)-\kappa I(K)-.000120-\lambda J_H(K)>.0003 . \tag{5}
$$
Consequently $B>.0003$ at termination, even with a reserve for further operations. Each remaining prime has $k(r)>\kappa M/r$, and the asserted weighted excess bounds $B$ from above. The selected-prime estimate in section 3 of the collision note applied to $F$ gives the stated harmonic mass, since $f_K(t_r)\le t_r$ and $.0003/16>.000018$.

## 3. Verification on the continuum of heights

Use $T$ and $I$ as in (3) and the following display of the paired-rows note. For fixed $\lambda$ the left side of (5) is increasing on $[1.812,2]$. Indeed
$$
 \begin{aligned}
 T'&=1-16(1-a-a\log(1/a)),\\
 I'&=c_K'(z\log(2z)-z+1/2),\qquad c_K'\le7.52.
 \end{aligned}
$$
To bound the growth of $J_H$, the upper endpoint contributes at most
$$
 g(K)(K-a)\le(1-a/2)\log(1/.812).
$$
In (3) there is no dependence on $K$ for $v\ge1.41$ because $c_K/4\le.47$. On $1\le v\le1.41$ use $g(v)\le 2(v-1)$ and the Lipschitz bound from (3). The remaining contribution to the slope is at most
$$
 \frac{7.52}{2}\int_1^{1.41}2(v-1)(1/4+(5/4-v)_+)\,dv
 =\frac{7.52}{2}\left(\frac{.41^2}4+\frac{(1/4)^3}3\right).
$$
These bounds also follow directly by differences and integration. The rational checker verifies $T'-\kappa I'-1.90 J_H'>.01$ using the displayed upper bounds.

It remains to verify (5) at the left endpoints. On intervals of length $1/10000$ the maximum of $H_K$ is bounded by its endpoint maximum by convexity. The profile $g$ increases up to $1.5$ and then decreases, so its maximum is also an endpoint value in each cell. The checker multiplies these two upper bounds, rounded upwards to multiples of $10^{-13}$. The logarithms use the odd-power series through degree 21 in $(x-1)/(x+1)$ for $1\le x\le2$, with remainder bounded by the first omitted term times the corresponding geometric factor. All comparisons are rational. The smallest verified left side exceeds $.0005$.

## 4. Optional simultaneous structural conditions

The proof permits an additional normalized charge below $.000035$ in (2)–(5). In particular one can retain every occurrence of each full prime power on many different rows. Write $U$ for the rows carrying at least one current pair. Intersperse the following deletions until they too are inapplicable, with $c=10^{-8}$.

- If a large prime occurs in $U$ on fewer than $cM/r$ rows but has positive count, discard every pair on those rows.
- If $d\le P^b$ divides a positive number of rows in $U$ smaller than $cP/(dL^2)$, discard every pair on those rows.

The extra charge is at most $\frac32c(\log 2+1)+o(1)$ by the same harmonic sums as in the paired-rows note. Every full prime power is at most $P^b$, so each still occurs on many rows in the resulting $U$.

If the strengthened configuration extraction of the companion note on repeated cofactors and short cycles is used, one can further require that **each retained pair with either choice of a marked endpoint** belong to the corresponding configuration of live pairs, all its displayed prime vertices in $F$. Different configurations may overlap.

First discard rows not passing the small-cofactor test in that note, and unmark primes in its thin transition interval. The charge is at most $.000027+16\cdot 10^{-8}+o(1)$. During the iteration, whenever a pair with a selected marked endpoint fails the configuration requirement, record that pair and endpoint and discard its whole row. There are fewer than $10^{-8}M$ such rows in the entire process. Otherwise the extraction on the recorded labels, with their recorded choices, supplies a complete configuration in one range, since that range has at least $5\cdot10^{-9}M$ labels. At the time the earliest of those rows was discarded, all its witness pairs were still live and all displayed prime vertices still marked. This contradicts its recorded failure. The additional charge is at most $1.5\cdot10^{-8}$, within the same reserve.

The inequalities above force both kinds of excess on the same retained pairs. They do not give an upper bound excluding this configuration at a specified $N$.


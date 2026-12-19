# Complete multiplicative grids among deficient rows

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** `1189a8bfe1d13819d3fd810ac5a9c125089bd5db`
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposal for independent review
- **Assumptions** Mertens' theorem, the prime number theorem and Bombieri–Vinogradov with the maximum over reduced classes (Davenport, *Multiplicative Number Theory*, 3rd ed., Chapter 28). The grid extraction itself uses only counting.
- **Dependencies** The upper bound (2) in the [many-deficits note](chatgpt-2026-12-19-many-deficits.md) for the last narrow range. The factorable shift estimate is not needed.

## A pointwise alternative

Fix $0<\epsilon<1/3$. Let $P$ be sufficiently large in terms of $\epsilon$, $P^{5/3}\le N\le P^{2-\epsilon}$ even, $K=\log N/\log P$, $L=\log P$. Write $M_i=N-i$ for odd prime indices $i\le P$. There exist constants $c,\delta>0$ depending only on $\epsilon$ such that at least one of the following holds.

1. At least $cP/L$ rows have a prime divisor greater than $P$.
2. At least $cP/L$ rows can be partitioned into disjoint grids of size $h\times h$, where
$$
 h=\left\lfloor \frac{\delta L}{10\log L}\right\rfloor.
$$
Each grid consists of distinct odd prime indices
$$
 i_{ab}=N-u_a v_b,\qquad 1\le a,b\le h,\qquad
 \gcd\left(\prod_a u_a,\prod_b v_b\right)=1.
$$
The $u_a$ are distinct odd integers, as are the $v_b$, with each $u_a$ and $v_b$ between $P^{K-1+\delta}/2$ and $P^{1-\delta}$. Each prime power dividing a row divides at least $h$ rows of its own grid, including that row. In particular every row is deficient even when tested only against its own grid.

In the second alternative the constructed rows can also be placed in a larger set of rows in which every prime power dividing any one complement occurs on at least $P^{\delta/2}$ rows. Under a bad family hypothesis the first alternative is unavailable.

## Forcing balanced coprime factors

Put
$$
 m=\lceil2/\epsilon\rceil,\qquad
 \beta=(1/2-\epsilon/4)/m,\qquad \gamma=(1/2-\epsilon/8)/m,\qquad
 A=\frac{(\log(\gamma/\beta))^m}{m!},\qquad
 B=\binom{\lceil2/\beta\rceil}{m}.
$$
Let $d$ range over products of $m$ distinct primes in $(P^\beta,P^\gamma]$ not dividing $N$. Each $d\le P^{1/2-\epsilon/8}$. Mertens' theorem gives
$\sum_d 1/\varphi(d)=A+o(1)$, since omitting the $O_\epsilon(1)$ primes dividing $N$ and tuples with repeated entries costs $o(1)$. For $n(d)=\#\{i:d\mid M_i\}$, Bombieri–Vinogradov gives
$$
 \sum_d n(d)=(A+o(1))P/L.
$$
The residue $N\bmod d$ is reduced. Removing the index $2$ costs at most $P^{1/2-\epsilon/8}$. Each $M_i<P^2$ has at most $\lceil2/\beta\rceil$ prime factors above $P^\beta$, so at most $B$ possible choices of $d$. Thus at least $aP/L$ different rows are available with $a=A/(2B)$.

Choose
$$
 \delta=\min(10^{-4},\epsilon/16,a/200),\qquad c=a/16.
$$
Suppose fewer than $cP/L$ rows have a factor greater than $P$ and discard those rows. By (2) of the many-deficits note, the number of rows with a prime factor in $(P^{1-\delta},P]$ is at most
$$
 \left(\frac{20\delta}{1-\delta}+o(1)\right)P/L.
$$
Discard these too. This estimate counts primes in the specified interval on all rows and does not require restricted support.

There are two further negligible exceptions. The number of rows divisible by the square of a prime $q>P^\beta$ is at most
$$
 \sum_{P^\beta<q\le \sqrt N}(1+P/q^2)
 \ll P^{1-\epsilon/2}+P^{1-\beta}=o(P/L).
$$
For each prime $q\le\sqrt N$, consider the least power $q^j>P^{1-\delta}$ with $j\ge2$. Any row divisible by such a power with the same base is divisible by this least one. Thus the number of rows hit by any such power is at most $\sqrt N(1+P^\delta)=o(P/L)$. After these removals there are at least $aP/(2L)$ rows.

Fix one such row and one admissible $d\mid M_i$. Since each prime in $d$ occurs to exponent one, $(d,M_i/d)=1$. Write $s=\log d/L$ and $t_0=K-1+\delta-s>0$. The product $M_i/d$ has exponent $K-s+o(1)>t_0$, where exponents now mean logarithms to base $P$. Treat each full prime power as an indivisible factor. Every factor has exponent at most $1-\delta$.

If a factor of $M_i/d$ has exponent at least $t_0$, choose that factor alone. Otherwise multiply factors of $M_i/d$ until the exponent first reaches $t_0$. The exponent is then less than
$$
 2t_0\le 1-3\epsilon/2+2\delta<1-\delta.
$$
In either case, if needed, append prime factors of $d$ one at a time until the exponent reaches $K-1+\delta$. This is possible by the definition of $t_0$. The final exponent is at most $1-\delta$ because each appended exponent is at most $\gamma\le\epsilon/4$ and $K-1+\delta+\epsilon/4\le1-\delta$. Denote the resulting product by $u$ and put $v=M_i/u$. Then $(u,v)=1$, and since $N/2\le M_i<N$,
$$
 \tfrac12P^{K-1+\delta}\le u,v\le P^{1-\delta}.
$$

## Extracting disjoint grids

Keep just one ordered factorization per surviving index. In the bipartite graph with vertex sets the $u$ and the $v$, an edge determines its prime index $N-uv$ and every label occurs only once. In particular no divisor-function upper bound is needed. Prune vertices of degree below $P^{\delta/2}$ repeatedly. At most $2P^{1-\delta/2}=o(P/L)$ edges are deleted, since the initial graph has at most $2P^{1-\delta}$ vertices. The graph remaining has at least $aP/(3L)$ edges and supplies the larger set in the statement. Every prime power on an edge belongs entirely to one endpoint and divides every other row incident with that endpoint.

We show that any remaining collection of at least $aP/(4L)$ edges contains one complete $h\times h$ grid. Group $u$ into dyadic ranges $[U,2U)$. In each nonempty range
$$
 P^{K-1+\delta}/4\le U\le P^{1-\delta}.
$$
Cut it into at most $1+N/P$ subintervals of length at most $W=PU/N$. Within one subinterval the possible $v$ are confined to an interval of length at most $P/U+NW/U^2=2P/U$, by $N-P\le uv\le N$. Pad the two vertex sets by isolated vertices to sizes $M=\lceil W\rceil+1$ and $R=\lceil2P/U\rceil+1$. Both sizes are $\gg P^\delta$. Each box has capacity $MR\ll P^2/N$. Summed over all $O(L)$ dyadic ranges and all subintervals the total capacity is $O(PL)$. Thus some box has edge density $\rho\gg_\epsilon L^{-2}$.

At least $\rho R/2$ vertices on the second side have degree at least $\rho M/2$. Choose $h$ different vertices uniformly from the first side. As $h\le\rho M/4$, the expected number of common neighbours is at least
$$
 \frac{\rho R}{2}\left(\frac{\rho}{4}\right)^h
 \gg_\epsilon P^\delta L^{-2} P^{-3\delta/10}>h
$$
for sufficiently large $P$. This proves the existence of the grid. Because every cross pair is an edge and each edge was split into coprime factors, the two products of vertex labels are coprime. Delete its $h^2$ edges and repeat until fewer than $aP/(4L)$ edges remain. At least $aP/(12L)>cP/L$ labels have been extracted. The grids are disjoint in indices, though their factors may recur in other grids.

For example, order each pair of endpoints increasingly and write $x=i_{11},y=i_{12},z=i_{21},w=i_{22}$. Every rectangle has four distinct prime labels, and
$$
 (N-x)(N-w)=(N-y)(N-z),\qquad
 x+w-y-z=-(u_2-u_1)(v_2-v_1)\in4\mathbb Z\setminus\{0\}.
$$
The magnitude of this mixed difference is $|xw-yz|/N\le P^2/N$.

## The same phenomenon at ordinary heights

These grids also occur at almost all heights simultaneously with a positive proportion of rows having factors greater than $P$. Fix $P$, take $P^{5/3}\le X\le P^{2-\epsilon}$ and consider even $N\in[X,2X]$ in the band. Use two disjoint sets of primes
$$
 \mathcal R_1=(2\sqrt X,\sqrt X P^{\epsilon/4}]\cap\mathbb P,
 \qquad \mathcal R_2=(P,P^{11/10}]\cap\mathbb P.
$$
For either set $\mathcal R$ let $S(N)=\sum_{q\in\mathcal R}n(q)$. Writing $n$ for the number of odd prime indices, put $\mu=n\sum_{q\in\mathcal R}1/q\gg_\epsilon n$ by Mertens' theorem. Each row occurs at most once across the two sets since all these primes exceed $\sqrt{2X}$.

Here is an elementary second moment estimate. Write $Q_0,Q_1$ for the endpoints of $\mathcal R$. The Fourier coefficients of $S(N)-\mu$ at $b/q$ are $c_{q,b}=q^{-1}\sum_i e(-bi/q)$ for $1\le b<q$, where $e(t)=\exp(2\pi it)$. By Parseval and the bound $1+P/q$ for the size of each residue class,
$$
 \sum_{q,b}|c_{q,b}|^2\le n\sum_{q\in\mathcal R}(1+P/q)/q
 \ll n(1+P/Q_0).
$$
Distinct reduced frequencies have circular spacing at least $1/Q_1^2$. Summing the geometric series after expanding the square gives
$$
 \sum_{X\le N\le 2X}|S(N)-\mu|^2
 \ll (X+Q_1^2 L)\sum_{q,b}|c_{q,b}|^2 .
$$
Indeed the absolute row sum of the off-diagonal kernel is $O(Q_1^2\log Q_1)$ by spacing, and $2|ab|\le|a|^2+|b|^2$. The sum here includes both parities. Consequently the number of heights where $S(N)<\mu/2$ is $O(\sqrt X P^{\epsilon/2} L^2)$ for the first set and $O(P^{6/5}L^2)$ for the second.

At all remaining even heights the second set gives $\gg P/L$ rows with a prime factor greater than $P$. For the first set, take $u=q$ and $v=M_i/q$. Since $q>\sqrt{2X}$, the split is coprime, and both factors are at most $P^{1-\epsilon/4}$. The grid extraction therefore applies to $\gg_\epsilon P/L$ rows, with constants reduced if necessary. Summing the exceptions over dyadic $X$ gives $O_\epsilon(P^{6/5}L^3)$ exceptional heights in the entire band.

## Remaining gap

The grids are necessary under restricted support. Their prevalence at ordinary heights rules out a contradiction based solely on existence of these grids. An exclusion would have to use further information about the remaining rows or their correlations with these grids.


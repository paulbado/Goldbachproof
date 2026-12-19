# A sufficient discrepancy bound involving only two or three prime factors

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II
- **Status** Reduction for independent review. The required pointwise upper bound remains open.
- **Inputs** [Semiprime indices](chatgpt-2026-12-19-semiprime-indices.md), especially (2), (4), (5) and the terminal estimate. For the rough-number recurrence see [large prime divisors](chatgpt-2026-12-19-large-factor-indices.md) §3.
- **Checks** [Integer bounds on both integrals and every cell](../../scripts/composite_log_20261219.py)

## 1. Statement

Let $N=P^K$ be even with $5/3\le K\le 2$, $L=\log P$, $M=P/L$. Use $q$ for primes and $t_q=\log_P q$. The following cutoffs are fixed, including the mesh. Round $K$ up to the right endpoint $K_+$ of its cell of width $1/300$, using $K_+=501/300$ at $K=5/3$. Similarly for $1/2<t\le1$ let $t_+=\lceil 2000t\rceil/2000$. Set
$$
 d=\max(1-t_+,\ (6-K_+-3t_+)/6),\qquad
 z(K,t)=.01276+.242d .
$$
For $j=2,3$ put
$$
 \mathcal E_j(z)=\{1<i\le P:P^-(i)>P^z,\ \Omega(i)=j\},\qquad
 D_j=\frac1M\sum_{\sqrt P<q\le P}t_q
       \sum_{i\in\mathcal E_j(z(K,t_q))}
             \left(\frac1q-\mathbf1_{q\mid N-i}\right).
$$
Here $\Omega$ counts multiplicity. The sign in this test is chosen so that a shortage of indices in the class of $N$ contributes positively. Define
$$
 W=\frac1M\sum_{\substack{\ell\le P\\ \ell\ {\rm odd\ prime}}}
                 \sum_{q>P,\ q\mid N-\ell} t_q .
$$

**Proposition.** At every such height, uniformly as $P$ tends to infinity,
$$
                   \boxed{W+D_2+D_3>.029.}                        \tag{1}
$$
The limiting margin above $.029$ is strict. Thus the upper estimate $D_2+D_3\le .029+o(1)$ at all heights would give a positive proportion of prime indices with $P^+(N-\ell)>P$ throughout this band. A counterexample with all prime rows smooth would require $D_2+D_3>.029$, and in particular $\max(D_2,D_3)>.0145$.

One may also use just the range $P^{.501}<q\le P^{.999}$. For the corresponding $D_j^\circ$,
$$
                     W+D_2^\circ+D_3^\circ>.014.                  \tag{2}
$$
The sufficient upper estimate in (2) concerns a weighted average over the two types of composite indices. No upper estimate at an individual height is claimed. The new test changes the prime range, sign, weights and cutoff from the earlier test on up to six or seven factors.

## 2. Proof of the reduction

Through $\sqrt P$ the argument in §2 of the semiprime note for the prime part alone gives $(1/2+o(1))M$ in logarithmic mass. One can remove the odd primes up to $P^{.14}$ and those dividing $N$ at negligible cost since the entire mass of each row is at most two. Higher powers are negligible as in that note. Therefore
$$
 \frac1M\sum_{\substack{\ell\le P\\\ell\ {\rm odd\ prime}}}
     \sum_{\sqrt P<q\le P,\ q\mid N-\ell}t_q
                     =K-1/2-W+o(1).                              \tag{3}
$$

On each $t$ cell the three disjoint classes of indices consisting of primes above $P^{.14}$ and the two sets $\mathcal E_j(z)$ all pass the roughness test at exponent $z$. Discard every further class by nonnegativity. By (5) of the semiprime note, their joint log mass in units $M$ on this cell is at most
$$
  \frac{1}{2000}\frac{C(d/z)}d+o(1),\qquad
  C(s)=2+2\int_3^s\frac{\log(v-2)}{v-1}\,dv\quad(3\le s\le4).
$$
Indeed $d$ never exceeds the available factorable level on this cell, $.05<z<.14$ and $3<d/z<4$. The dyadic estimates can be summed inside each cell with at most two boundary dyads in excess. At the end $t=1$ first use a fixed terminal strip and then send its width to zero. The mesh does not vary with $P$.

The ordinary sizes are
$$
 \begin{aligned}
   |\mathcal E_2(z)|/M&=R_2(1/z)+o(1),& R_2(x)&=\log(x-1),\\
   |\mathcal E_3(z)|/M&=R_3(1/z)+o(1),& R_3(x)&=\int_2^{x-1}\frac{\log(v-1)}v\,dv.
 \end{aligned}
$$
For example, expanding $\log i$ over the three factors gives $\tfrac12\int_{u,v\ge1,\ u+v\le x-1}du\,dv/(uv)$ after applying the prime number theorem on the distinguished prime and reciprocal prime measure on the two others. Differentiating in $x$ gives $\log(x-2)/(x-1)$ and the integral vanishes at $x=3$, proving the formula for $R_3$. Repeated factors cost $O(P^{1-z})$ indices. All these estimates are uniform over the finite mesh. Mertens gives $\sum_{q\ {\rm in\ cell}} t_q/q=1/2000+o(1)$.

Substitute the centered composite sums into the joint upper bound, sum the cells and use (3). If $K_-=K_+-1/300$ this gives
$$
 W+D_2+D_3\ \ge\
 K_--\tfrac12-\frac1{2000}\sum_{j=1001}^{2000}
 \left(\frac{C(d/z)}d-R_2(1/z)-R_3(1/z)\right)-o(1),               \tag{4}
$$
where $t_+=j/2000$ inside the sum. This is the origin of the varying cutoff. A smaller cutoff adds composite reference mass but also raises the upper sieve cost. The linear choice of $z$ above balances the two on each cell.

The checker bounds the finite part of (4) from below by more than $.029$ for every $K$ cell. It integrates the log function by bounding $1/x$ on intervals of length $10^{-4}$. For $C$ it rounds the argument up and takes the larger log and the smaller denominator in each rectangle. For $R_2+R_3$ the argument is rounded down, with the smaller log and the larger denominator. Every sum uses integer arithmetic at scale $10^{12}$ with outward rounding. The minimum lower estimate is approximately $.02916929$. This proves (1).

For (2), each deleted cell contributes at most its ordinary reference mass plus $o(1)$ to the deficit, since actual counts are nonnegative. As $1/z<20$,
$$
 R_2(1/z)+R_3(1/z)\le\log19+\tfrac12\log^2 19<7.5 .
$$
The last bound uses $e^3>19$ by its positive series. The four deleted cells cost at most $.002\cdot7.5+o(1)$ in total, proving (2).

## 3. What averaging can and cannot give

For a fixed $P$, (2) implies that $W=0$ requires one of the two interior deficits to exceed $.007$. For each $K$ cell and each of the retained $t$ cells the index set is fixed and has $O(M)$ elements. The [collision estimate](chatgpt-2026-12-19-collisions.md) (1)–(2) applies to it without change. Its proof uses only the cardinality and the fact that the indices lie in $[1,P]$. A triangle inequality over this fixed finite set of cells shows that $D_2^\circ+D_3^\circ>.014$ occurs at most $O(P^{.998})$ times over the entire height band. This is only a comparison for the new composite statistic. The earlier first-rank analysis gives sharper exception counts directly on prime indices. The unresolved case here is a single prescribed $N$.

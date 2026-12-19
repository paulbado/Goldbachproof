# Several common prime-index differences at once

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Proposed necessary conditions for independent review. Pointwise exclusion is open.
- **Dependencies** [Aligned gaps](chatgpt-2026-12-19-aligned-gaps.md), including its alternative cofactor input.
- **Checks** [Finite cube counting identities](../../scripts/index_cubes_20261219.py)

## Statement

Use all hypotheses and notation of aligned gaps. Fix any integer $n\ge1$ independently of $P$, and take $\alpha,\beta>0$ with $\alpha+n\beta\le .98$. In this note use
$$
          T=\exp(L^{\alpha+(n-1)\beta+.02}),\qquad D_n=4\cdot2^n .
$$
There are the same sets $\mathcal B,\mathcal U,\mathcal H$ with the same cardinalities as in aligned gaps, and **$n$ sets** $\mathcal V_1,\ldots,\mathcal V_n$ of $\lfloor L^\beta\rfloor$ even integers in $[1,T]$ each. There is one squarefree $S\le T$ with $s\mid S$ for every $s\in\mathcal U$. For every choice of
$$
     (b,s,h,t_1,\ldots,t_n)\in
       \mathcal B\times\mathcal U\times\mathcal H\times
       \mathcal V_1\times\cdots\times\mathcal V_n,
$$
write $d=bs$ and $k_j=(S/s)t_j$. There are more than $P^{.432}$ starts $m$ per choice for which all products at the offsets
$$
                 e=\epsilon h+\sum_{j\in F}k_j,\qquad
                 \epsilon\in\{0,1\},\quad F\subseteq\{1,\ldots,n\}
$$
belong to the $C$ list of cofactor $d$. For each $F$ the two products at that short gap are consecutive in the list. All $2^{n+1}$ offsets are distinct and at most $h+nT^2=P^{o(1)}$. Every two complementary rows have exact gcd $d$, and all $3\cdot2^{n+1}$ displayed index and quotient primes per start can be made distinct across the full collection.

In particular the prime indices have the form
$$
                i_0-\epsilon b s h - bS\sum_{j\in F}t_j .
$$
The $n$ differences $bSt_j$ are simultaneous and independent of $s$ and $h$. The total differences $bS(t_1+\cdots+t_n)$ may be required distinct for different $(b,t_1,\ldots,t_n)$. In dimension two these indices comprise two translates of a rectangle of primes with matching side lengths across the selected gcds. The alternative exponents $.05,.049,.450$ of aligned gaps apply here too.

## Counting the translation vectors

Repeat §§2–3 of aligned gaps. The uniform sieve bound (1) there applies to any fixed number of offsets at most $h+nT^2$, since the exceptional integer in its proof has polynomial size with a constant depending only on $n$. Also $S\le\exp(L^{\alpha+.02})\le T$ and $T^2=P^{o(1)}$ because $\alpha+(n-1)\beta+.02\le1-\beta<1$. The prime pool in that proof has more than $\lceil L^{\alpha+.01}\rceil$ elements in each dyad even if $\alpha>.95$.

For a heavy $(d,h)=(bs,h)$ put $r=S/s$, $Y=P/d$, and $E=E_{d,h}$ with $|E|\gg Y/L^4$. For $0\le j\le n$ and integers $1\le t_1,\ldots,t_j\le T$, let
$$
 E(\mathbf t)=\left\{m:m+r\sum_{i\in F} t_i\in E
                        \text{ for every }F\subseteq\{1,\ldots,j\}\right\},
 \qquad A_j=\sum_{\mathbf t}|E(\mathbf t)|.
$$
The empty vector gives $A_0=|E|$. Count pairs from $E(\mathbf t)$ in the same interval of length $rT$ and in the same class modulo $r$. Each such unordered pair, with the smaller start first, yields one contribution to $A_{j+1}$ for a unique new coordinate. As in aligned gaps, there are at most $2Y/T$ parts. Two applications of Cauchy yield
$$
 A_{j+1}\ge
     \frac{T}{4Y\lfloor T\rfloor^j} A_j^2-\frac12 A_j .
$$
By induction $A_j\gg_n Y T^j/L^{4\cdot2^j}$ because $T$ exceeds every fixed power of $L$.

Discard vectors for which some nonzero coefficient vector $\eta\in\{-1,0,1\}^n$ satisfies $|\sum\eta_j t_j|\le T/L^{D_n+2}$. There are $O_n(T^n/L^{D_n+2})$ such vectors by fixing all coordinates except one with nonzero coefficient. Each costs at most $O(Y)$ starts. Every remaining vector gives $2^n$ well-separated subset sums, so adjoining $h$ gives $2^{n+1}$ distinct offsets. Sifting all $D_n$ forms bounds the number per vector by
$$
                              O_n(Y J^{D_n}/L^{D_n}).
$$
Thus a fraction $\gg_n J^{-D_n}$ of all vectors each have $\gg_n Y/L^{D_n}$ starts. We can also impose coprimality of each nonzero signed sum with $S$. Indeed the removed fraction of vectors is $O_n(|U|(L^{-3}+1/T))=o(J^{-D_n})$ by counting one coordinate modulo each prime in $U$. All coordinates are even because both the initial and translated products are odd and $r$ is odd.

## Choosing whole sets of coordinates

The product density of good choices before taking common neighbors is $\gg_n J^{-5-D_n}$. As in aligned gaps fix $\lfloor\sqrt J\rfloor$ shifts, then $\lfloor L^\alpha\rfloor$ primes $s$. The remaining density on $B\times[1,T]^n$ is at least $\exp(-L^{\alpha+.01})$. Apply the same subset argument successively to the $n$ coordinates, fixing $\lfloor L^\beta\rfloor$ values of each. After $j$ coordinates the lower bound is
$$
                  \exp\big(-O_n(L^{\alpha+.01+j\beta})\big).
$$
Before each step the exponent of $L$ in this cost is at most $\alpha+.01+(n-1)\beta$, strictly less than the exponent in $\log T$. Hence every required sampling step is possible. The final lower bound on the harmonic probability of the remaining bases is $P^{-o(1)}$.

For distinct total differences one may insist inductively that the sums from the sets already selected have no repetitions. At the next coordinate sample values successively, excluding differences between distinct earlier sums, and excluding repetitions. This eliminates only $O_n(L^{(2n+1)\beta})$ values at any draw. In a fiber of degree at least $\delta\lfloor T\rfloor/2$ the probability of a successful draw is still at least $\delta/4$, where $\delta$ is the current density, since $\delta T$ exceeds any fixed power of $L$. The restriction depends only on previously sampled values and the earlier sets. Averaging gives the same common-neighbor estimate. When selecting bases, avoid equalities between the scaled sums at different bases as in §5 of aligned gaps. The cost is at most $O_n(L^{2n\beta})$ forbidden bases per choice.

Finally all factors added to the number of combinations are powers of $L$ at fixed $n$, and the number of prohibited starts per previously used quotient prime is $O_n(\sqrt P/d)$. The disjoint selection in aligned gaps therefore still applies with $Y/L^{D_n}$ in place of $Y/L^8$. This proves the claims. The argument holds for each fixed dimension and makes no assertion uniform in a growing dimension.

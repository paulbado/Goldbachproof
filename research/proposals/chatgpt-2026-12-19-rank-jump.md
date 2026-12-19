# Two pointwise restrictions in the residual band

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** `1189a8bfe1d13819d3fd810ac5a9c125089bd5db`
- **Task ID** Issue #1, Wall II, arithmetic restrictions
- **Status** Proposal for independent review
- **Assumptions** Prime number theorem, Mertens' product theorem, [Pólya–Vinogradov, Montgomery and Vaughan, Theorem 9.18](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf) for arbitrary nonprincipal characters.
- **Dependencies** `Goldbach/WilliamsonMurII.lean`, `Goldbach/WilliamsonMurIIBridge.lean`, `Goldbach/WilliamsonMurIIExtensions.lean`.

## Statement

Let $0<\epsilon<1/3$, $P$ a sufficiently large prime and $P^{5/3}\le N\le P^{2-\epsilon}$ even. Write $p$ for the prime immediately before $P$. A bad family means that all $N-i$ for odd primes $i\le P$ are composite and have all prime factors strictly below $P$.

1. If $P$ is the first failing rank at this same $N$ (in particular if the stronger global `FirstFailure P` of the repository holds), write $N=bp+j$ with $3\le j\le p$ prime and $b\ge3$ odd as required by the previous-rank condition. For $j>3$ and $q$ immediately before $j$, necessarily
$$
 b(p-q)+j-q\ge q+3,\qquad
 (b+2)(p-q)\ge p+3. \tag{1}
$$
In particular, $p\mid N$ is excluded at every rank with $p-\operatorname{prev}(p)\le P^\epsilon/4$, which includes a density-one set of prime ranks.
2. Without assuming minimality, consider the directed multigraph on odd primes $i\le P$ coprime to $N$. Its multiplicity matrix is $V_{ir}=v_r(N-i)$, where $r$ runs over the same primes. For a bad family, if $C$ consists of all vertices reachable from a directed cycle, including the cycle itself, then
$$
 \frac{\varphi(N)}2\mid \det(I-V_C),\qquad V_C=(V_{ir})_{i,r\in C}. \tag{2}
$$
Consequently either $I-V_C$ is singular or $|C|\ge (1-o(1))\log N/\log\log N$. If no two directed cycles are vertex-disjoint, the total number $J$ of directed simple cycles, counted up to cyclic rotation with weight equal to the product of edge multiplicities, satisfies $J\ge1+\varphi(N)/2$.

## Proof

### 1. A jump in the odd cofactor

At each smaller odd prime rank $s<P$ there are primes $3\le i\le s\le r<P$ with $r\mid N-i$. This follows from the failure at $P$ and success at $s$ for the same $N$, as in `first_failure_rank_chain`. Only the same-height conclusion is needed. At $s=p$ this gives $N=bp+j$ as above.

For $j>3$ take $s=q=\operatorname{prev}(j)$. Write $N=mr+i$ for the resulting witness. Then $i\le q<j$, so $mr>bp$ and $r\le p$. Thus $m>b$, and both are odd. Hence $m\ge b+2$ and
$$
 bp+j\ge(b+2)q+3.
$$
This is the first inequality of (1). The second follows using $j\le p$.

If $p\mid N$ then $j=p$. Since $p>P/2$, $b+2=N/p+1\le2P^{1-\epsilon}+1$. The product $(b+2)(p-q)$ is then at most $(2P^{1-\epsilon}+1)P^\epsilon/4=P/2+P^\epsilon/4$, contradicting (1) for large $P$ since $p\sim P$ by the prime number theorem. On $X\le P\le2X$ only $O(X^{1-\epsilon})$ preceding gaps exceed $P^\epsilon/4$, by summing the gaps.

The same calculation can be iterated. Start with the forced witness at $p$. At each step let $j$ be the least row index among witnesses at the current rank. If $j>3$, a witness at $\operatorname{prev}(j)$ must have prime factor below the current rank, since otherwise its smaller row index would contradict minimality. Thus the new prime factor is strictly smaller than the preceding one. Choose one with least possible row index and repeat. Both the owner and the prime factor decrease strictly, and the odd cofactor increases by at least two each time until the owner reaches $3$.

### 2. Counting previous-rank candidates removed by (1)

The condition (1) excludes $\gg_\epsilon X^2/\log X$ distinct pairs $(P,N)$ with $X\le P\le2X$, obeying the previous-rank conditions and the specified band. This count concerns candidates, without asserting their badness.

Take dyadic $B$ with $4X^{2/3}\le B\le X^{1-\epsilon}/8$ and odd $b\in[B,2B)$. Partition $[X,2X]$ into $O(X/H)$ intervals of length at most $H=X/(4B)$, and discard the last prime of $[X,2X]$ so that $P=\operatorname{next}(p)$ is still in range. In a cell containing $m$ retained primes, choose $j\le p$ from them with $j$ not the first. This gives $m(m-1)/2$ choices. Then $q=\operatorname{prev}(j)$ lies in the same interval, so $(b+2)(p-q)\le (2B+2)H<p$.

Each resulting $N=bp+j$ is even, satisfies the previous-rank conditions and lies in the band, because
$$
 N\ge4X^{5/3}\ge P^{5/3},\qquad
 N\le X^{2-\epsilon}/2+2X\le P^{2-\epsilon}.
$$
Cauchy–Schwarz and the prime number theorem give $\sum m(m-1)/2\gg XH/\log^2 X$, since $H\gg X^\epsilon$. Multiplying by the number of odd $b$ gives $\gg X^2/\log^2 X$ candidates at each dyadic scale. There are $\gg_\epsilon \log X$ such scales. There is no duplication since $P$ determines $p$ and $0<j\le p$ determines the division convention for $N=bp+j$.

### 3. Relations in the unit group

Suppose the family is bad. Every prime factor $r$ of $N-i$ for a unit $i$ is odd, coprime to $N$ and below $P$. There are no self-loops, and the sum of each row of $V$ is at least two. The set $C$ is closed under outgoing edges, and its complement is acyclic.

The odd primes $i\le P$ coprime to $N$ generate $(\mathbb Z/N\mathbb Z)^\times$. Otherwise a nonprincipal Dirichlet character $\chi$ modulo $N$ is trivial on them, by finite abelian group duality. Every positive integer $n\le P$ coprime to $N$ is a product of these primes. Hence
$$
 \sum_{n\le P}\chi(n)=P\frac{\varphi(N)}N+O(2^{\omega(N)})\gg P/\log\log N.
$$
Here $2^{\omega(N)}=N^{o(1)}$ and $N/\varphi(N)\ll\log\log N$ by Mertens' bound. This contradicts Pólya–Vinogradov, which gives $O(\sqrt N\log N)=o(P/\log\log N)$ in our band.

Write $U=(\mathbb Z/N\mathbb Z)^\times/\{\pm1\}$ in additive notation. The identities $N-i=\prod r^{V_{ir}}$ imply $[i]=\sum_r V_{ir}[r]$ in $U$. Thus $\mathbb Z^n$ modulo the span of the rows of $I-V$ surjects onto $U$, with $n$ the number of vertices. If the determinant is nonzero, the order of this presented group is $|\det(I-V)|$, a multiple of $|U|=\varphi(N)/2$. The divisibility is automatic for a zero determinant. Ordering the acyclic vertices first gives a block triangular matrix with determinant $\det(I-V_C)$. This proves (2).

For nonzero determinant, Hadamard's inequality gives
$$
 \frac{\varphi(N)}2\le |\det(I-V_C)|\le (1+\log N/\log3)^{|C|}.
$$
Taking logarithms proves the stated lower bound on $|C|$.

If no two cycles are vertex-disjoint, the permutation expansion gives $\det(I-V)=1-J$. There is at least one cycle. If its underlying simple cycle is unique, every vertex on it has no edge to another vertex outside the cycle. Indeed such an edge starts a path that must either encounter a disjoint cycle or return and form a different cycle. Chords are excluded for the same reason. Thus each edge on the cycle has multiplicity at least two. If instead there are several simple cycles, each has weight at least one. In either situation $J\ge2$, so (2) gives $J\ge1+\varphi(N)/2$.

## Remaining gap

The jump inequality uses first failure, not merely the previous-rank conditions in the Lean wall statements. Owners far below the preceding prime can satisfy it. The group condition alone gives no contradiction for a general large or singular multiplicity matrix. Neither result excludes all bad families in the residual band. These restrictions can be tested independently of the proposed estimates for pairs.

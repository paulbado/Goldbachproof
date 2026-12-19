# Repeated cofactors and short cycles on the primes carrying excess

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** `1189a8bfe1d13819d3fd810ac5a9c125089bd5db` on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Pointwise necessary conditions proposed for independent review
- **Assumptions** Bombieri–Vinogradov with maximum over reduced residue classes (Davenport, *Multiplicative Number Theory*, 3rd ed., Chapter 28), Mertens' theorem and the prime number theorem.
- **Dependencies** The set $C$ and inequality (5) of [Paired rows](chatgpt-2026-12-19-paired-rows.md), and the selected-prime bound from section 3 of [Collisions](chatgpt-2026-12-19-collisions.md).

## Statement

Use the hypotheses and notation of the paired-rows note, with $P^{5/3}\le N\le P^2$, $K=\log_P N$, $L=\log P$, $s=0.500001$, $b=0.999998$ and
$$
 E=\{r\in V:m_C(r)\ge1.001P/(rL)\},\qquad
 \eta=10^{-6},\qquad h=\left\lfloor P^\eta/L^4\right\rfloor .
$$

Record a row by an edge between a prime $r\in E$ and a positive integer $d$, with
$$
 N-i=drq,\qquad i\in C,\quad q,r\in(P^s,P^b]\ \text{distinct primes},\quad P^\eta\le d\le P^b.
$$
The two vertex sets are separate even when a cofactor is itself a prime.

For sufficiently large $P$ there are three collections of configurations, each configuration having one of the following forms.

1. Two fixed primes of $E$ are joined to the same $h$ distinct cofactors.
2. Two fixed cofactors are joined to the same $h$ distinct primes of $E$.
3. A fixed prime $r_0\in E$ and a fixed cofactor $d_0$ are joined by $h$ internally vertex-disjoint simple paths of length three, $r_0,d_j,r_j,d_0$, with all $r_j\in E$.

Within a collection **every edge has a different prime index $i$**. Across the three collections, each oriented incidence $(i,r)$ occurs at most once. The same index may therefore occur at most three times overall. Two paths between the same endpoints form an alternating cycle of length four or six. All vertices within one configuration stay in one dyadic interval for the prime side and one for the cofactor side.

Write $k(r)$ for the total number of selected edges at $r$, counted across all three collections. Then $k(r)\le m_C(r)$ and
$$
 \frac LP\sum_{r\in E} f_K(t_r)
 \left(k(r)-\frac{1.001P}{rL}\right)_+>0.000041. \tag{1}
$$
In particular, for the very same configurations,
$$
 \frac1L\sum_{\substack{r\in E\\ k(r)\ge 1.001P/(rL)}}\frac{\log r}{r}
 >0.0000025 . \tag{2}
$$
Thus even restricting the count to the edges in these configurations leaves a fixed positive excess.

## 1. Few indices permit a very small cofactor

We first show that fewer than $0.000018 P/L$ odd prime indices $i\le P$ have no prime divisor of $N-i$ in $(P^\eta,P^{0.1}]$ coprime to $N$. This uses no smoothness hypothesis.

Let $\mathcal S$ be the primes in that interval coprime to $N$. For squarefree $m$ supported on $\mathcal S$ the count of prime indices with $m\mid N-i$ is
$$
 \operatorname{li}(P)g(m)+R_m,\qquad g(m)=1/\varphi(m).
$$
Here $\sum_{m<P^{0.48}}|R_m|\ll P/L^3$ over this support by Bombieri–Vinogradov. The exclusion of the index $2$ costs at most $P^{0.48}$. Put $z=P^{0.24}$ and $w(p)=g(p)/(1-g(p))=1/(p-2)$, extended multiplicatively to these squarefree integers. Use
$$
 G=\sum_{m<z}w(m),\qquad G_\infty=\prod_{p\in\mathcal S}(1+w(p)).
$$
All sums over sieve divisors here are restricted to squarefree integers on this support.

For completeness the elementary Selberg square gives the upper bound
$$
 \frac{\operatorname{li}(P)}G+\sum_{m<z^2}3^{\omega(m)}|R_m|.
$$
Indeed set $y_m=\mu(m)w(m)/G$ for $m<z$ and set
$\lambda_a g(a)=\sum_{a\mid m,\ m<z}\mu(m/a)y_m$. Then $\lambda_1=1$, and $|\lambda_a|\le1$ by retaining in $G$ the terms $uv$ with $u\mid a$, $v<z/a$, $(a,v)=1$ and using $\sum_{u\mid a}w(u)=w(a)/g(a)$. Expand the square of $\sum_{a\mid N-i,\ a<z}\lambda_a$. The identity $g([a,c])=g(a)g(c)\sum_{m\mid(a,c)}1/w(m)$ gives the main factor $\sum y_m^2/w(m)=1/G$. There are at most $3^{\omega(m)}$ ordered pairs with lcm $m$. On the specified support $\omega(m)\le0.48/\eta$ for $m<z^2$, a fixed constant, so the remainder is $o(P/L)$.

By Mertens' theorem, $G_\infty=0.1/\eta+o(1)$. Removing primes dividing $N$ changes the product by $1+o(1)$ since there are at most $2/\eta$ such primes in this interval. Moreover
$$
 \frac{1}{G_\infty}\sum_m w(m)\log m
 =\sum_{p\in\mathcal S}\frac{\log p}{p-1}\le(0.1+o(1))L.
$$
Markov's inequality gives $G\ge(1-0.1/0.24+o(1))G_\infty$, so $1/G\le 12/(7\cdot10^5)+o(1)<0.000018$ for large $P$. This proves the count.

Remove all such indices from $C$. On every surviving row, every choice of two distinct large primes leaves a cofactor $d\ge P^\eta$, since neither prime can absorb the small prime just found. The upper bound $d\le P^{K-2s}\le P^b$ is automatic.

## 2. A configuration in every sufficiently large collection of labels

Consider at least $10^{-6}P/L$ distinct surviving indices, each labelled by one of its large primes $r\in E$. For each choose one other large prime $q$ arbitrarily, and set $d=(N-i)/(rq)$. We show that these labels already contain a configuration of one of the three types.

Choose dyadic intervals $D\le d<2D$, $R\le r<2R$ containing $\gg P/L^3$ labels together. They satisfy
$$
 D\ge P^\eta/2,\qquad R\ge P^s/2,\qquad
 D,R\le P^b,\qquad DR\le P^{K-s}. \tag{3}
$$
At given $(d,r)$ all labels belong to a single residue class modulo $dr$. Thus at most $1+P/(DR)$ labels are mapped to a given pair. Keep one representative per pair in this box for the present extraction only. The resulting simple bipartite graph has $e$ edges, $v$ prime vertices and $w$ cofactor vertices with
$$
 e\gg\frac{\min(DR,P)}{L^3},\qquad v\ll R/L,\qquad w\ll D. \tag{4}
$$
There is no loss from the size of the divisor function since each input label made exactly one choice.

Repeatedly remove prime vertices of current degree less than $e/(4v)$ and cofactor vertices of current degree less than $e/(4w)$, retaining the original denominators and $e$. At least $e/2$ edges remain. Both thresholds tend to infinity by (3)–(4), since $\min(D,P/R)\gg P^\eta$ and $\min(R,P/D)\gg P^{2\eta}$.

Count simple paths of length three, oriented from a prime vertex to a cofactor vertex. For each central edge there are at least $(e/(4v)-1)(e/(4w)-1)$ choices of the two outside edges. Hence some two opposite endpoints are joined by at least
$$
 \gg \frac{e^3}{v^2w^2}
 \gg \frac{1}{L^7}\min\left(DR,\frac{P^3}{(DR)^2}\right)
 \gg \frac{P^{2\eta}}{L^7} \tag{5}
$$
such paths. The last bound uses $DR\gg P^{s+\eta}$ and $3-2(K-s)\ge2\eta$.

If two vertices on the same side have $h$ common neighbours, this gives type 1 or 2. Otherwise fix the endpoints from (5). A specified internal vertex lies on fewer than $h$ paths with these endpoints, by the same common-neighbour bound applied to it and the endpoint on its side. Choosing one path and discarding all paths meeting either internal vertex removes fewer than $2h$ paths. Since (5) exceeds $2h^2$ for large $P$, greedy extraction gives type 3.

## 3. Packing while retaining excess

For each surviving row order its distinct large primes increasingly. In collection $j\in\{1,2,3\}$ start with those rows whose $j$-th large prime exists and belongs to $E$, using that prime as the label $r$. Thus a row occurs at most once per collection and every surviving incidence at $E$ is considered once. In each collection apply section 2 repeatedly, deleting only the labels used by the configuration just extracted. Recompute the simple graph from the remaining labels as necessary. Stop when fewer than $10^{-6}P/L$ labels remain in that collection.

As $0\le f_K\le1/2$, deleting one incidence lowers the left side of (5) of the paired-rows note by at most $L/(2P)$, with the count at its vertex updated. All positive parts there are supported on $E$. The first deletion in section 1 costs at most $3\cdot0.000018/2$, and unselected incidences in the three collections cost at most $3\cdot10^{-6}/2$. Therefore the left side of (1) is greater than
$$
 0.000070-0.000027-0.0000015=0.0000415.
$$
Finally put $F=\{r\in E:k(r)\ge1.001P/(rL)\}$. Since $f_K(t_r)\le t_r$ and $k(r)\le n_N(r)$, the left side of (1) is at most
$$
 \frac1P\sum_{r\in F}(\log r)n_N(r)
 \le \frac{16}{L}\sum_{r\in F}\frac{\log r}{r}+o(1)
$$
by the selected-prime estimate. This proves (2).

## What the cycles require

At each fixed prime vertex $r$ the partner primes $q$ on incident edges in a configuration are pairwise distinct. Otherwise two distinct labels would differ by a multiple of $rq>P$. At a fixed cofactor $d$, repetition of a partner $q$ would force $2dq\le P-3$. This is impossible for $d\ge\sqrt P/2$. In a four-cycle every difference along a cofactor side is a nonzero multiple of $2d$, and every difference along a prime side a nonzero multiple of $2r$.

The argument gives short cycles on the same primes that account for excess. It does not bound their number from above at a prescribed height and does not exclude the resulting configurations.

## Strengthening with the partner primes retained

Keep $\eta=10^{-6}$. The same excess conclusions (1)–(2) can be achieved with a new choice of configurations satisfying the following sharper requirements. Set
$$
 \xi=10^{-8},\qquad h'=\lfloor P^{\eta/2}\rfloor,\qquad
 k_0=\left\lfloor\frac{\eta L}{10\log L}\right\rfloor.
$$

- For $r\le P^{K-1}$ use the three forms in the statement, with $h$ replaced by $h'$. Every partner prime $q$ on the edges of an individual configuration is distinct, and none is among the displayed prime vertices $r$.
- For $r>P^{K-1+\xi}$ the configuration is a full grid. There are $k_0$ distinct prime vertices $r_a\in E$ and $h'$ distinct cofactors $d_j$ with fixed, pairwise distinct partners $q_j$. All $k_0h'$ labels $N-r_a d_jq_j$ are distinct members of $C$. In particular the two factors $d_j,q_j$ occur together $k_0$ times for each $j$. The prime vertices $r_a$ are disjoint from the partner primes $q_j$.

No incidence in the thin intervening range is retained. The aggregate excess is asserted for the union of both kinds. The argument works at $K=2$, when the second kind is empty.

### Small prime vertices and distinct partners

In the lower range $r\le P^{K-1}$ perform the extraction of section 2. Before choosing a box, partition the large primes into two sets, retaining edges whose $r$ belongs to the first and whose $q$ belongs to the second. Independent random allocation shows that some partition retains at least a quarter of the edges. Redo this step for each extraction, so only the selected indices are actually deleted in the packing.

In the resulting simple graph colour each edge by $q$. At a prime vertex different edges have different colours since $rq>P$. At a cofactor vertex they do too, because $dq=(N-i)/r\ge P(1-P/N)>P/2$. Moreover every colour is used on at most $1+P^{1-s}$ edges as the indices are distinct and in a single class modulo that prime. All the counts (3)–(5) are unchanged up to absolute constants, including the lower bounds on the two minimum degrees after pruning.

If two vertices on the same side have at least $5h'$ common neighbours, then each path of length two joining them already uses two distinct colours. At each endpoint a given colour occurs at most once. Selecting a path therefore excludes at most four candidate paths by its two colours, and we obtain $h'$ paths with distinct colours in total.

Assume henceforth that every such common-neighbour count is below $5h'$. Count only simple paths of length three whose three colours are distinct. For each middle edge, the only possible equality is between the two outside colours, ruling out at most the smaller of the two numbers of choices. Both minimum degrees tend to infinity, so the total path count is still $\gg e^3/(vw)$.

For opposite endpoints $x,y$ write $T_{xy}$ for this count. We have
$$
 \frac{1}{vw}\sum_{x,y}T_{xy}\gg P^{2\eta}/L^7\gg (h')^2.
$$
In fact the ratio to $(h')^2$ tends to infinity. Thus endpoint pairs with $T_{xy}\ge 200(h')^2$ account for at least half the paths.

Suppose no pair admits $h'$ internally vertex-disjoint paths with all colours distinct. For one of these endpoint pairs choose a maximal such collection. A fixed internal vertex is on at most $5h'$ paths, by the common-neighbour bound. A fixed colour on the first or last edge specifies that edge once its endpoint is fixed, so affects at most $10h'$ paths over both positions. At most $2h'$ occupied internal vertices and $3h'$ colours on outside edges therefore rule out at most $40(h')^2$ paths. By maximality, all other paths must have a middle colour among the at most $3h'$ colours already used. Cauchy–Schwarz yields $\gg T_{xy}^2/h'$ pairs of distinct paths sharing the same middle colour. Summing and applying Cauchy–Schwarz again gives at least
$$
 \gg \frac{e^6}{(vw)^3 h'}
$$
such pairs over all endpoints.

Conversely two different middle edges of the same colour are disjoint, and they determine at most $(5h')^2$ endpoint pairs. Each endpoint is a common neighbour of the corresponding two internal vertices. There are $O(eP^{1-s})$ choices of the two edges over all colours. This would imply
$$
 \frac{e^5}{(vw)^3}\ll P^{1-s}(h')^3.
$$
But (3)–(4) yield
$$
 \frac{e^5}{(vw)^3}\gg L^{-12}\min\left((DR)^2,\frac{P^5}{(DR)^3}\right)
 \gg L^{-12}P^{1/2+3\eta},
$$
since $DR\gg P^{s+\eta}$ and $DR\le P^{2-s}$. The right side in the preceding upper bound is $O(P^{1/2+\eta/2})$. This contradiction proves the required extraction.

### Large prime vertices and repeated pairs of factors

Now every edge has $x=dq=(N-i)/r<P^{1-\xi}$ and $r\le P^b$. The partner $q>\sqrt P$ is the unique prime above $\sqrt P$ dividing $x$, so $x$ determines both $d$ and $q$. Use rows labelled by distinct indices as in section 2. The pairs $(r,x)$ form a simple graph. As above we may separate the prime vertices from the partners at a cost of a factor four.

For $R\le r<2R$ dyadic, divide the range into intervals of length at most $U=PR/N$. Then $U\ge P^\xi/2$ and $V=P/R\ge P^{2\eta}$. The variation of $x$ within such a box is at most $2V$, since $N-P\le rx\le N$. Pad with isolated vertices to sizes $M=\lceil U\rceil+1$ on the prime side and $J=\lceil2V\rceil+1$ on the other side. Each box has capacity $O(P^2/N)$ and there are $O((N/P)L)$ boxes. Given at least $10^{-6}P/L$ input labels, some box has edge density $\rho\gg L^{-2}$.

At least $\rho J/2$ vertices on the $x$ side have degree at least $\rho M/2$. A uniform choice of $k_0$ different vertices on the prime side therefore has an expected number of common neighbours at least
$$
 (\rho J/2)(\rho/4)^{k_0}\gg V L^{-2}P^{-3\eta/10},
$$
using $k_0\le\rho M/4$ and $\rho/4\ge L^{-3}$ for large $P$. A fixed $d\ge P^\eta$ accounts for at most $1+2V/P^\eta\ll VP^{-\eta}$ different $x$ values. Hence there is a choice with at least $\gg P^{7\eta/10}/L^2>h'$ distinct cofactors among the neighbours. Retain one $x_j$ per cofactor. Their partner primes are distinct because two equal partners at a fixed $r_a$ would yield two labels differing by a multiple of $r_a q_j>P$.

### Retaining the quantitative excess

In each of the three collections of section 3 remove incidences with $P^{K-1}<r\le P^{K-1+\xi}$. Their total normalized weight over all collections is at most $16\xi+o(1)$ by $f_K(t_r)\le t_r$, the selected-prime estimate with the fixed upper cutoff $P^b$, and Mertens' theorem on this interval. While a collection has at least $10^{-6}P/L$ remaining labels, the larger of the two ranges has at least $5\cdot10^{-7}P/L$. Apply the corresponding extraction with this smaller fixed input constant, which changes only the implicit constants. Delete only the labels of that configuration and repeat.

Consequently the retained normalized positive excess is greater than
$$
 0.000070-0.000027-0.0000015-16\cdot10^{-8}-o(1)>0.000041.
$$
The same selected-prime bound gives (2) for these configurations. A row can contribute to both kinds through different choices of its marked prime. As before no oriented incidence is used twice.

## A subfamily in which every occurrence of a marked prime lies in a configuration

Here is a variant with overlapping configurations. It ensures that **every** displayed prime vertex exceeds its reference count in the same final set of rows. It also allows either partner on a row with three large factors.

There exist a subfamily $U\subset C$ and a set $F\subset E$ satisfying all of the following.

- Every row of $U$ has some large prime in $F$. Every $r\in F$ falls into one of the two ranges of the strengthening and satisfies $m_U(r)>1.001P/(rL)$. Moreover
$$
 \frac LP\sum_{r\in F} f_K(t_r)\left(m_U(r)-\frac{1.001P}{rL}\right)>0.000041,
 \qquad \frac1L\sum_{r\in F}\frac{\log r}{r}>0.0000025.
$$
- For **each** $i\in U$, **each** $r\in F$ dividing $N-i$ and **each** other large prime $q$ on that row, the edge $(r,d)$ with partner $q$ and label $i$, where $d=(N-i)/(rq)$, lies in a complete configuration of the corresponding strengthened type. All its prime vertices are in $F$, and all its labels are distinct members of $U$. Different configurations may overlap.
- With $c=10^{-8}$, every large prime $q$ occurring in $U$ has $m_U(q)\ge cP/(qL)$. For $1\le d\le P^b$ each of the following three counts, if positive, is at least $cP/(dL^2)$ in $U$.
  1. Rows divisible by $d$.
  2. Rows with cofactor $d$ for a pair of large primes.
  3. Rows with cofactor $d$ for a pair of large primes at least one of which is in $F$.

In particular each full prime power on a row still occurs on many rows of $U$ itself. Every occurring large prime has many distinct large partners, and each prime outside $F$ has at least $cP/(qL)$ distinct partners in $F$.

### Proof

Start with $U$ as the rows remaining after section 1, and mark as $F$ all primes of $E$ outside the thin intervening range. Use the functional
$$
 B(U,F)=\frac LP\sum_{r\in F} f_K(t_r)\left(m_U(r)-\frac{1.001P}{rL}\right)_+ .
$$
Repeat the following deletions as long as possible.

1. Unmark any prime with $m_U(r)\le1.001P/(rL)$. Discard rows with no marked prime.
2. If any of the four lower bounds with constant $c$ fails at a positive count, discard all rows counted at that prime or integer for the failed bound.
3. If some marked occurrence with a particular choice of partner is not in any complete configuration of the required type within the current $(U,F)$, discard its row and record the offending ordered pair $(r,q)$.

The configuration requirement refers only to the displayed forms, partner restrictions and the vertex and label sets. It imposes no separate lower bound on the counts during the iteration. All operations terminate since each removes a row or a mark.

The first rule costs zero in $B$. For the second, each counted set can only shrink, including the one requiring a marked endpoint. Thus each prime or integer incurs each corresponding charge at most once. By Mertens' theorem and the harmonic sum the total number of rows discarded by rule 2 is at most
$$
 (c\log2+3c+o(1))P/L .
$$
For rule 3, there are fewer than $10^{-8}P/L$ recorded rows in the **entire** process. Otherwise use the extraction lemmas on those rows alone with their recorded choices of $r$ and $q$. At least half of them belong to one range. The lemmas apply with any fixed positive input constant, here $5\cdot10^{-9}$. At the moment the earliest row of the extracted configuration was discarded, all its other rows were still present. All its displayed prime vertices were still marked since their marks were present when their own rows were recorded. Hence the offending ordered pair at that earliest row was in a complete configuration, a contradiction.

A whole row costs at most $3L/(2P)$. Including the initial removal of small cofactors and the unmarking of the thin intervening range, we get
$$
 B(U,F)>0.000070-0.000027-16\cdot10^{-8}
 -\frac32\left(c\log2+3c+10^{-8}\right)-o(1)>0.000041 .
$$
All remaining positive parts at $F$ equal their arguments. The selected-prime estimate gives the harmonic mass as before. The distinct-partner claim follows from $rq>P$ and the fact that each surviving row has a marked prime.


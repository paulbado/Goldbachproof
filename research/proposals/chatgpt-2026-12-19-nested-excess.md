# Repeated local excess on nested intervals of indices

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Base commit** 1189a8bfe1d13819d3fd810ac5a9c125089bd5db on main
- **Task ID** Issue #1, Wall II, collective deficits
- **Status** Pointwise necessary conditions for independent review. No exclusion.
- **Dependencies** [Joint excess](chatgpt-2026-12-19-joint-excess.md) and [mixed excess](chatgpt-2026-12-19-mixed-excess.md), including their stated analytic inputs and rational checks. The local upper bound uses the Selberg square of [cofactor moments](chatgpt-2026-12-19-cofactor-moments.md), section 2.

## Statement

Use the assumptions and records of the mixed-excess note for $5/3\le K\le1.812$ and of the joint-excess note for $1.812\le K\le2$. At the common endpoint either statement can be used. Keep the corresponding weights $w(e,r)$ at a displayed prime $r$ of a record $e$, the per-index bound $f(t_r)$, the multipliers $\kappa,\lambda$ and all cofactor profiles. Denote a cofactor of either kind by $y$ and its profile by $G_y$, so $G_d=g(K-t_d)$ for pairs and $G_x=1/(K-t_x)$ for single-prime records. Put
$$
 L=\log P,\quad M=P/L,\quad b=.999998,\quad
 m=\lfloor10^{-6}\log_2 P\rfloor,\quad J=2^m,\quad H=P/J .
$$
Bisect $(0,P]$ successively to depth $m$ using half-open real intervals. The $J$ disjoint final intervals have length $H\ge P^{.999999}$.

At every node $I$ there is a family of records with prime indices in $I$ and a set of marked primes. A child uses only records and marks of its parent. Every record displays a marked prime. Write $k_I(r)$ for the number of **distinct indices** of records displaying $r$ at that node and $A_I(y)$ for the number of records there with cofactor $y$. Then
$$
 k_I(r)>\kappa\frac{|I|}{rL}\quad(r\text{ marked in }I),\qquad
 A_I(y)>\lambda G_y\frac{|I|\mathfrak S(Ny)}{yL^2}\quad(A_I(y)>0). \tag{1}
$$
Here $|I|$ is the real length and $L$ remains the logarithm of the original cutoff. In particular every final marked record has both excess comparisons at **all** its $m+1$ ancestral scales. The witnesses counted at an ancestor may include records that disappear later.

The final intervals can be chosen to satisfy these additional properties, with $c=10^{-8}$.

1. The aggregate weighted excess
$$
 \frac1M\sum_{I\text{ final}}\sum_{r\text{ marked in }I}
 f(t_r)\left(k_I(r)-\kappa\frac{H}{rL}\right)
$$
is greater than $.0025$ in the mixed version and $.0003$ in the pair-only version.
2. Write $U_I$ for the distinct final indices kept in $I$. Every nonempty $U_I$ has at least $cH/L$ indices. Every divisor $d\le P^b$ occurring on such a row occurs on at least $cH/(dL^2)$ rows of the same $U_I$. In particular all rows are deficient already inside their individual interval.
3. Every prime marked in any final interval is marked in at least $10^{-22}J$ different final intervals. Every cofactor represented in any final interval is represented in at least $10^{-22}J$ different final intervals.

These assertions do not require that both types of record survive in the mixed case.

## Proof

### 1. The total charge is independent of the number of subdivisions

Begin with exactly the initial records of the corresponding proof. In the mixed case remove also singleton rows with $r^2\mid N-i$ for their displayed prime $r$. This costs $o(M)$ rows since
$$
 \sum_{P^a<r\le P^b}(1+P/r^2)\ll P^b+P^{1-a}.
$$
Here $a$ is from the mixed note. Thus every full prime power in a retained row is at most $P^b$. This holds on $C$ already. On the other singleton rows all powers apart from $r$ divide $x\le P^{.9999}$. All cofactors are coprime to $N$, and all are at most $P^b$.

At a node $I$ with current records $\mathcal A_I$ and marks $F_I$ use the contribution
$$
 B_I=\frac1M\sum_{e\in\mathcal A_I}\sum_{r\in e\cap F_I}w(e,r)
       -\kappa\frac{|I|}{P}\sum_{r\in F_I}\frac{f(t_r)}r .
$$
Use the deletions of the corresponding proof with the local thresholds (1). Unmark any prime failing its comparison and remove records with no mark. This cannot decrease $B_I$, since one index contributes at most $f(t_r)$ at a displayed prime. Discard all records at a represented cofactor failing its comparison. When the node is stable, pass all its marks to both children, splitting the records by their indices. Before further deletions the two child contributions sum exactly to the parent contribution.

Fix a cofactor $y$. The nodes where all records at this cofactor are discarded for its low count are disjoint as intervals. Indeed none of their descendants can have that cofactor. Their lengths therefore sum to at most $P$. If $W_y$ is the upper bound on the weight of one record from the joint or mixed proof, the total charge at this cofactor, apart from the uniform per-record error, is at most
$$
 \lambda\,W_yG_y\frac{\mathfrak S(Ny)}{yL}.
$$
The $O(P^{1-K}/L)$ error in a pair weight costs $o(1)$ in aggregate, since each original record can be deleted only once. Thus the global charge in (4) of the joint note or in section 2 of the mixed note is unchanged. The proof uses no distribution theorem about primes in short intervals.

### 2. Further pruning at the final nodes

At the final nodes continue enforcing (1) while applying the following additional removals. When deleting a row remove all its records in that node. When deleting a mark remove records having no remaining mark.

- Discard nonempty final row sets smaller than $cH/L$.
- At a final node, if a divisor $d\le P^b$ divides a positive number of retained rows smaller than $cH/(dL^2)$, discard those rows.
- If the sum of $k_I(r)$ over the final intervals marking $r$ is positive but smaller than $cP/(rL)$, remove this mark in all final intervals.
- If the total positive count at a cofactor $y$ over all final intervals is smaller than $cP/(yL^2)$, discard all its final records.

Every relevant count can only decrease. Each final interval, each divisor in an interval, each prime mark globally and each cofactor globally pays at most once for its corresponding removal. A row or single record has total weight at most 2, and the loss at a marked prime on an index is at most 1. By the harmonic sum and Mertens, the extra loss is at most
$$
 2c+2c+c\log2+2c+o(1)<8c+o(1).
$$
This is within the $.000035$ reserve in the joint proof or the $.00004$ reserve in the mixed proof. Therefore the sum of the final $B_I$ exceeds $.0003$ or $.0025$ respectively. The corresponding aggregate weighted excess dominates that sum. The second condition follows at termination since $H/P^b\ge P^{.000001}$. The records and marks at earlier nodes are kept as they stood when passed to the next level.

### 3. Positive fractions of the final intervals

For a represented prime or cofactor $y$ put $Z=H/y\ge P^{.000001}$. Each interval has at most $1+Z$ distinct indices in that class. Thus even the elementary class bound already forces at least $cJ/(2L)$ intervals per surviving marked prime and $cJ/(2L^2)$ intervals per surviving cofactor.

For a marked prime $r$, Brun–Titchmarsh in an interval gives
$$
 k_I(r)\le 3\cdot10^6 H/(rL)
$$
for sufficiently large $P$, since $\log(H/r)\ge10^{-6}L$ and $r$ is large. A prime dividing $N$ could occur only once and cannot meet (1).

For a cofactor $y$, count the integers $n=(N-i)/y$ over an interval of length $Z$. Both $n$ and $N-yn$ have no prime divisor below $Z^{1/3}$, except possibly when the prime index itself is below this cutoff, costing $O(Z^{1/3}+1)$. Indeed $n$ is either a prime above $\sqrt P$ or a product of two such primes. The Selberg square of section 2 of the cofactor-moments note applies with $z=Z^{1/3}$. The position of the interval is arbitrary because the counting error per residue class is $O(1)$. It gives
$$
 A_I(y)\le(18+o(1))\frac{Z\mathfrak S(Ny)}{\log^2 Z}
 \le 2\cdot10^{13}\frac{H\mathfrak S(Ny)}{yL^2}.
$$

For the constant fraction at cofactors, use the following slight strengthening of the fourth removal in section 2 from the start. Replace its threshold by $cP\mathfrak S(Ny)/(yL^2)$. The same $2c+o(1)$ charge holds by the uniform mean (4) in the small-parts note since $(y,N)=1$ and $y\le P^b$. The displayed upper bounds now imply at least $cJ/(3\cdot10^6)$ intervals per marked prime and $cJ/(2\cdot10^{13})$ intervals per cofactor, both above $10^{-22}J$.

## Connection with first failure

Under global first failure the rank-chain theorem forces a witness at each prime rank $s<P$. If $P^b<s<P$, such a witness has a factor **larger than every prime on any retained row**. Consequently none of the final records can use that index. The nested excess persists on the complementary rows even after removing all such rank witnesses. The proof uses restricted support for the excess and uses first failure only to guarantee the existence of the witnesses. It does not force a contradiction between the two sets.

## Two close neighbours at different divisors

Keep the families in the preceding statement as the **coarse** families. They can be chosen so that, among their rows, there are more than
$$
                    3\cdot10^{-6}P/L
$$
triples of odd prime indices $(i,i',i'')$, with **all indices disjoint across and within triples**. In the mixed version the lower bound can be replaced by $3\cdot10^{-5}P/L$. All three indices of each triple lie in the same coarse final interval of length $H$. Each central record at $i$ displays a marked prime $r$ and has cofactor $y$. There are records in that interval displaying $r$ at $i'$ and having the same cofactor $y$ at $i''$. In particular
$$
 0<\frac{|i-i'|}{2r}<\frac{L}{\kappa},\qquad
 0<\frac{|i-i''|}{2y}<\frac{L^2}{\lambda G_y\mathfrak S(Ny)}\le10^6L^2. \tag{5}
$$
Both left-hand quantities are integers. At the same cofactor $y$ the two quotients $(N-i)/y$ and $(N-i'')/y$ are either both primes or both products of two distinct primes above $\sqrt P$. They have no prime divisor in common. Thus the second gap in the quotient variable is uniformly $O(L^2)$.

### Continue the tree below the coarse intervals

After **all** pruning at length $H$ has terminated, freeze the families at those nodes. Starting from these families continue bisecting to the first level at which the length is at most 1. Use only the two rules enforcing (1) at each new node. Keep the length-$H$ nodes and all earlier ancestors unchanged. In particular the extra pruning and recurrence claims at length $H$ refer to their frozen families.

The sum of the contributions at the finest level still exceeds $.0003$ or $.0025$ respectively. Indeed apply the disjoint-charge argument to the **entire extended tree**. If a cofactor was previously charged in a node, none of its descendants has that cofactor. Thus the total cofactor charge, including the fine levels, is within the same single budget. The additional charges at length $H$ occur only once. Each record is removed at most once along the unique branch of its index. This calculation does not assume that a positive local contribution remains positive at every subdivision.

The reference costs in the contributions are nonnegative. The total weight of an index over all its records is at most 2. Thus more than $.00015M$ distinct indices survive at the finest level, or more than $.00125M$ in the mixed version. Select one surviving record and one of its displayed marks for each such index. Each selected record and its mark occur at every ancestor from which they descend.

### Lengths for a second index

Put
$$
 R_r=\frac{rL}{\kappa},\qquad
 R_y=\frac{yL^2}{\lambda G_y\mathfrak S(Ny)} .
$$
For a pair cofactor,
$$
 K-t_y=t_q+t_r+\log_P(N/(N-i))\in[1.000002,1.999997]
$$
for sufficiently large $P$, using the cutoffs $s,b$ and $\log_P(N/(N-i))=O(P^{1-K}/L)$. On this interval $g(v)>10^{-6}$, by monotonicity on either side of $1.5$ and the endpoint estimates $\log(1+x)\ge x/(1+x)$ and $-\log(1-x)\ge x$. For a single-prime cofactor, $0<K-t_x\le1$ for large $P$, so $G_x\ge1$. Finally $\mathfrak S(Ny)\ge1$ since the product over odd primes of $1-(p-1)^{-2}$ is at least $\prod_{n=2}^\infty(1-n^{-2})=1/2$. Hence
$$
 2\max(R_r,R_y)\le 2\cdot 10^6 P^b L^2=o(H).
$$
There is no loss from a vanishing profile.

At the finest node containing the selected record the corresponding counts are both 1. For the mark the count is by distinct indices, and for the cofactor it uses uniqueness of the record at a fixed index and cofactor. As (1) is strict, the finest length is below both $R_r$ and $R_y$. In the chain up to length $H$ there are therefore nodes of lengths in $[R_r,2R_r)$ and $[R_y,2R_y)$ respectively. At each indicated node the corresponding count exceeds 1, so there is another distinct index. At the first node choose the nearest other index displaying $r$, and at the second choose the nearest other index at cofactor $y$, breaking ties by the smaller index. All these witnesses occur also in the frozen family at length $H$ by inheritance. Their differences from $i$ are even multiples of $r$ and $y$ respectively, proving (5). The quotient difference at $y$ is nonzero and smaller than $2\cdot10^6 L^2<\sqrt P$, so no common prime divisor is possible.

The two witnesses cannot coincide. We have $r\nmid y$ because $r^2>P$ and every full prime power in the central row is at most $P^b$. A common witness would give $ry\mid i-i''$, whereas $0<|i-i''|<2\cdot 10^6 yL^2<ry$.

### Disjoint selection

For a fixed $r$ the level of the first witnessing node depends only on $r$, so the corresponding ordered lists of indices are identical or disjoint. A given index can be chosen as nearest other index only by its immediate neighbours in its list. The same argument applies at fixed $y$ because its profile and type depend only on $y$ at this height. Every index displays at most three large primes and supplies at most three different cofactors in the original records. Indeed a triple supplies three pairs and no single-prime record, and a double supplies at most one pair and two single-prime records. An index is therefore in at most $1+2\cdot3+2\cdot3=13$ chosen triples, including its possible use as a centre. Greedily taking a triple and removing all triples intersecting it costs at most 39 triples per step. Dividing the two lower bounds for the number of centres by 39 proves the claims.

## Two common lists of growing length

In the same families put $u=\lfloor L/(12\log L)\rfloor$. There is one choice of record type and two fixed sets of nonzero signed integers $\mathcal H,\mathcal K$ of size $u$ each, with
$$
 |h|<uL/\kappa\quad(h\in\mathcal H),\qquad
 |k|<10^6uL^2\quad(k\in\mathcal K),
$$
such that for at least $P^{.74}$ centres $(i,r,y)$ all the $2u+1$ indices
$$
 i,\qquad i+2hr\ (h\in\mathcal H),\qquad i+2ky\ (k\in\mathcal K)
$$
are distinct primes in the same coarse interval as their centre. The sets of indices for different centres are disjoint. Each index in the first list has a record displaying the same marked prime $r$, and each in the second has a record at the same cofactor $y$. Thus with $Q=(N-i)/y$, all $Q-2k$ for $k\in\mathcal K\cup\{0\}$ are primes in the single-prime case or products of two distinct primes above $\sqrt P$ in the pair case. Within one centre these quotients are pairwise coprime since their nonzero differences are smaller than $\sqrt P$.

Indeed use the levels of lengths in $[uR_r,2uR_r)$ and $[uR_y,2uR_y)$ from the extended tree. Both upper endpoints are still $o(H)$ and both counts are strictly greater than $u$. Choose the $u$ nearest other indices in each list. The two lists are disjoint since a common index would have nonzero difference from $i$ divisible by $ry$ and smaller than $2\cdot10^6uyL^2<ry$. Each index can be chosen by at most $2u$ other indices in a fixed ordered list, since its position must be within $u$ places of the selecting index. The previous argument now gives at most $1+12u$ uses of any index, hence $\gg P/(Lu^2)$ pairwise disjoint sets by greedy selection.

The number of choices of record type and signed sets is at most
$$
 2\binom{\lceil 2uL\rceil}{u}\binom{\lceil 2\cdot10^6uL^2\rceil}{u}
 \le 2(C L^3)^u=P^{1/4+o(1)}
$$
for an absolute $C$. Pigeonholing proves the claim. In particular at least $P^{.24}$ distinct marked primes occur among these centres since at most $1+P/r$ indices lie in the corresponding class and $r>P^{.500001}$. Neither list is asserted to be an arithmetic progression.

### Repetition of one pattern at every represented prime and cofactor

There is a variant with shorter lists $u=\lfloor 10^{-7}L/\log L\rfloor$. All conclusions for the two common lists persist. In addition, each displayed centre mark $r$ and each centre cofactor $y$ in the selected family occurs on at least $P^{10^{-6}}$ centres of this very same pattern. In the single-prime case, for every fixed represented $x$ the prime indices thus include a full grid
$$
           N-(x-2h)r,\qquad h\in\mathcal H\cup\{0\},
$$
with at least $P^{10^{-6}}$ different primes $r$, since $x$ and the index determine $r$.

Indeed there are at most $P^{4\cdot10^{-7}}$ signed patterns including the type. Start with the disjoint sets just constructed before pigeonholing. Within each pattern, whenever a centre mark $r$ or centre cofactor $y$ occurs positively on fewer than $P^{1-10^{-6}}/r$ or $P^{1-10^{-6}}/y$ centres respectively, delete all its centres. Each vertex pays at most once per pattern. As $r,y\le P^b$, the total deletion costs
$$
 O(P^{1-6\cdot10^{-7}}L)=o(P/(Lu^2))
$$
by the harmonic sum. Pigeonholing among the remaining patterns proves the result since $1-10^{-6}-b=10^{-6}$.

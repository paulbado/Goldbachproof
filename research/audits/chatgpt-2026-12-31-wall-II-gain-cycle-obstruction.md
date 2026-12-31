# Ω / Wall II: genuine six-cycle holonomy and a common-root cancellation criterion

- **Author (lane):** ChatGPT arithmetic/combinatorics specialist for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source sprint 370b81a2a98c17fde7be77f4e7974f9947f200dc and c7a6d3717d3edad13c78808a65e18e0e6c5b3f6b.
- **Task ID:** issue #1 / genuine cofactor graph / long-cycle obstruction.
- **Status:** exact finite arithmetic counterexample to extending C4 balance to all cycles (quantified with a uniform C4 margin); proved conditional radius-7 sparsity and cycle-gcd extension. Not an asymptotic counterexample to Ω.
- **Assumptions:** integer divisibility, BFS, elementary divisor bound tau(n)=O_delta(n^delta) for every fixed delta>0, PNT only to compare a sublinear edge bound to pi(P).
- **Dependencies:** 370b81a2 (Dhi C4 strip), 0d9e9e3 (short-cycle identity), c7a6d371 (bounded-radius rational potential sparsity). No new distribution theorem assumed.

## Statement

1. At P=20,000,000, N=1,559,234,502,622 (5/3<K<1.68), there is an induced genuine arithmetic six-cycle in one dyad of the upper I strip Dhi=[1.346,1.414] in s, with t>=2s−1.99, u>.5. Its alternating cofactor products differ by **6**, although the C4 determinant bound is <0.525 throughout the subgraph of Dhi with qr>=10,903,680,607. Thus no global rational-potential argument follows merely from C4 balance even for genuine prime positions, common height, and one dyad. The obstruction is finite; no assertion that such cycles have positive limiting density.
2. Short-cycle criterion with a gcd: for any genuine simple 2j-cycle, with opposite cofactor products A,B, and D the product of all its vertex primes, the exact sufficient condition is
       gcd(A,B) > j P N^(j−1)/D
   for A=B. In D=[1.58,1.64] in s, t in [.84,.95], K∈[5/3,1.68], this forces 14-cycle balance whenever a prime p>=P^.03 occurs in two opposite-matching cofactors, for P>=7^101. In particular a radius<=7 connected subgraph with a root whose incident edges all have a common p>=P^.03 is balanced, even if **none of the other edges is marked by p**.
3. Any vertex-disjoint family of such root-marked radius<=7 genuine D subgraphs has O(P^.99 log P) edges; even overlap multiplicity at most P^.009 still gives o(pi(P)). No assertion that a large family can be extracted.
4. An abstract blow-up of the genuine six-cycle exhibits C4 deficiency one in binary cycle space, but requires deleting exactly 1/6 of its edges to make the multiplicative gain graph balanced. Hence a small number of untested cycle-space directions is not on its own a bound on the number of offending edges. This blow-up is purely combinatorial, NOT an arithmetic realization.

## Proof or derivation

### 1. Exact arithmetic obstruction

The six edges, ordered cyclically, are listed as (q,r,v,ell):

    (14029,1058507,105,6058807)
    (10301,1058507,143,8175821)
    (10301,1441579,105,15448327)
    (9923,1441579,109,12565169)
    (9923,1277501,123,7484593)
    (14029,1277501,87,15149599)

Every q,r,ell is prime by trial division, ell<=P, q,r>sqrt(P), qr v=N−ell. The q dyad is [8192,16384), r dyad [1048576,2097152). Exact integer power comparisons give the Dhi inequalities (e.g. t>=2s−1.99 is (q^2 r)^100<=P^199). The missing chords (q,r) have N mod qr>P:
    (10301,1277501): 6,409,042,104;
    (14029,1441579): 1,993,294,715;
    (9923,1058507): 4,706,888,394.
Consequently they are absent even before requiring prime ell. The six vertices induce exactly C6.

Put M=min qr=10,903,680,607. For every C4 of the genuine subgraph with qr>=M, numerator product difference <=2NP and denominator >=M^2, so the integer cofactor difference is bounded by 2NP/M^2<.525<1. This uses the actual finite P, not the coarse P>=2^251 sufficient threshold. However for the displayed C6
    A=105*105*123=1,356,075,
    B=143*109*87=1,356,069.
Their gcd is 3; the difference 6 is nonzero. The exact identity D(A−B)=prod_odd(N−ell)−prod_even(N−ell) is verified, and the elementary j=3 bound is approximately 112.53, leaving room for the obstruction. A global rational rank-one representation v_e=a_q b_r would make A=B, contradiction. In fact this cycle cannot lie in the rational linear span of the signed incidence vectors of balanced C4s of that subgraph, by taking prime valuations.

The witness was found by segmented factorization of N−ell for ell prime, forming the high-pair graph and pairing distinct length-3 paths with common endpoints. The verifier requires no search or probabilistic certification; it checks the six rows and exact inequalities with integer arithmetic.

### 2. Gcd cancellation, and root-only marked extension of radius

For opposite matchings of a genuine 2j-cycle, both products of prime labels equal D. By the mean-value bound on x^j,
    |A−B| <= [N^j−(N−P)^j]/D <= j P N^(j−1)/D.
As A−B is divisible by gcd(A,B), the strict inequality in the statement implies zero. An adjacent pair of cycle edges always belongs to opposite matchings, so any divisor common to their cofactor labels divides gcd(A,B). More generally one may multiply such gcds over a set of disjoint opposite pairs, since no cofactor factor is counted twice.

For D, s>=1.58 makes the RHS <=j P^[1−K+j(K−1.58)]. For j<=6 the prior exponent is <=−.08, so every short cycle balances for P>=6^13. At j=7 the max exponent is .02, hence 7P^.02 < P^.03 for P>=7^101. Suppose H is a connected subgraph of radius<=7 about root x, and all edges incident to x in H are marked by one prime p>=P^.03 dividing the cofactor. In a BFS tree every non-tree edge connects opposite parities; its fundamental cycle is length <=14. If length 14, the tree path between endpoints has length13, so their depths are 6 and7 and their least common ancestor is x. Thus both root edges occur and gcd(A,B)>=p. Every fundamental cycle balances; no assumption about other edges sharing p is made.

Assign positive rational potentials a_q=A_q/D_q and b_r=B_r/E_r reduced, solving v_e=a_q b_r on the tree from root potential1. Every fundamental cycle balances, so the identity holds on all edges. This is the usual spanning-tree switching of a gain graph (orient q to r with gain v, reverse orientation reciprocal; the potential at r is 1/b_r). Primary proof reference: T. Zaslavsky, *Biased graphs I: Bias, balance, and gains*, JCTB 47 (1989), pp.32–52, §5 Lemma 5.3 and proof, DOI 10.1016/0095-8956(89)90063-4, [text inspected §5](https://www.researchgate.net/profile/T-Zaslavsky/publication/222351186_Biased_graphs_I_Bias_balance_and_gains/links/5f992ebf458515b7cfa411db/Biased-graphs-I-Bias-balance-and-gains.pdf#page=13). See also Rybnikov–Zaslavsky, *Cycle and Circle Tests of Balance in Gain Graphs*, [§2 p.3](https://people.math.binghamton.edu/zaslav/Tpapers/ccb.pdf#page=3) for the maximal forest identity switching, inspected. The latter addresses the distinction between cycle-space bases and sets of tested cycles; the present argument directly uses the fundamental cycles. In an abelian torsion-free gain group such as positive rationals, binary cycle-space spanning by balanced circles is sufficient: orient their integer signed incidence vectors; a full-rank minor modulo 2 remains nonzero over Q; every prime-valuation functional then vanishes on the full rational cycle space. Merely testing all C4 does not imply this spanning condition, as §1 proves in a genuine arithmetic example.

In H, v<=P^.1 and v>=P^(2/75)/2; tree paths have length <=7 so all potential numerators/denominators <=P^.7. Reduced fractions and integrality imply E_r|A_q, D_q|B_r; hence v=(A_q/E_r)(B_r/D_q). At least one factor >=P^(1/75)/sqrt(2). For fixed q, enumerate E_r|A_q and count distinct y=r*(B_r/D_q) in the interval of length P/[q*(A_q/E_r)], where different r give distinct integers because r>sqrt P and multiplier<P^.1. Number <=sqrt(2)P^(74/75)/q+1. Swap sides for the other large factor. Use tau(A_q),tau(B_r)=O(P^(7/2500)) by delta=1/250. Summing across vertex-disjoint H gives
    E_ret <= O(P^(7/2500)) [2sqrt(2)P^(74/75)(1+log P)+P^.8+P^.95]
          = O(P^(.989466... ) log P) = o(pi(P)).
Each root H may have a different p. If multiplicity <=P^.009 exponent is still <1 (.998466...). This is a strict enlargement of the prior radius-6 arithmetic theorem: only the root star needs a common mark to allow radius seven, whereas marking the entire cluster would discard more edges.

### 3. Why a low-dimensional holonomy defect is not a sparse edge deletion

Replace each vertex of the six-cycle by m clones and every consecutive pair of fibres by a complete bipartite block, assigning all edges in each block that base cofactor. Projection to C6 maps a C4 to a closed walk of length4, whose occurrences of oriented base edges cancel, so every C4 balances. The gain ratio on a lifted C6 of the base is still A/B!=1.

The quotient of the binary cycle space by the span of C4s has dimension exactly one. Indeed fix a representative of each fibre. In an Eulerian cycle replace each occurrence of a nonrepresentative clone by its representative: replacing the two incident edges changes the incidence vector by a C4 (if the neighbours coincide the backtracking contribution is already zero). Repeating yields a closed walk on representative vertices. Its mod-2 cycle is either zero or the base C6. Conversely every C4 projects to zero in the binary cycle space of the base and the base C6 does not, proving rank defect one. (Equivalent verification by row reduction in the companion for m=1..5.)

For each ordered pair (i,j) of clone indices, take the lifted C6 using index i at all three even vertices and j at all three odd vertices. These m^2 unbalanced cycles partition the 6m^2 edges. Any deletion making the graph balanced must remove >=m^2 edges; deleting one whole block of m^2 suffices, since the base projection is then a path and every closed walk on a tree backtracks. The exact required fraction is 1/6 despite defect dimension 1. This refutes a proposed inference from small cycle-space holonomy dimension or sparse spanner size to a small edge-deletion cost without some independent arithmetic estimate.

## First unsupported estimate / gaps

No new bound on total mass of genuine I/D graphs is obtained. The finite actual C6 lies within a uniform C4-balanced subgraph; it neither disproves an asymptotic rarity theorem for longer unbalanced cycles nor supplies the abstract blow-up realization with arbitrarily many arithmetic primes.

The radius-7 theorem is useful only when there is an extraction theorem for root-marked components. In the dyadic expansion argument of c7a6d371, restricting the root-left star to p=P^b incurs degree loss b: since pq divides N−ell, that star has <=P/(qp)+1 rows. The longer cycle threshold 7W<K−1+b (with slack) allows extra growth but the initial exponent correspondingly becomes 1−K+7W−b, still negative. Thus merely rerunning the same expansion with a root mark cannot close. Multiple cancellation pairs, or bounds on the actual count of unbalanced longer cycles, are needed.

First unsupported estimate remains V_(16,rest)^+<=.296 at S=1.10, delta=1/3000; no effect on global cost or Ω yet.

## Quantitative gain and verification

Exact script checks primality, all arithmetic, all Dhi inequalities via powers, missing chords, cycle products and uniform C4 bound, the marked radius-7 exponent margins and the abstract binary rank/packing m=1..5. Lean/lake unavailable; no paid API calls or reruns, no main/workflow modification. Goldbach remains open.

## Next action

Seek a bound on genuine unbalanced cycle participation using multiple cofactor-gcd cancellations and cycle packing; bound a frustration index rather than only the rank of residual cycles. Conditional graph/marginal laws must respect these integer holonomy restrictions. The actual C6 rules out treating the entire C4-spanned strip as a single rank-one graph.

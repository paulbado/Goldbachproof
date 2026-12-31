# Ω: arithmetic sparsity of bounded-radius balanced graphs
- **Author:** ChatGPT coordinator for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 73142c8d8226290e138b2e16d92000e596a7dc94.
- **Task:** issue #1 / genuine arithmetic transfer of 0d9e9e326f3fd0e5ba592c382ccec3dbd3e5d16d.
- **Status:** proved necessary upper bounds on balanced clusters, not global exclusion.
- **Dependencies:** 0d9e9e3 short-cycle identity on D, elementary divisor bound, PNT only to compare with pi(P). Related Althöfer et al., DCG 9 (1993) 81–100, spanner algorithm audited in 0d9e9e3; here BFS trees, not a spanner theorem.

## Statement
For genuine D graph, s=u+t∈[1.58,1.64], t∈[.84,.95], 5/3≤K≤1.68, any vertex-disjoint collection of connected subgraphs of radius≤6 retains at most O(P^(.99) log P) edges, uniformly N. Thus a positive-density genuine graph cannot be partitioned into such blocks while preserving a positive fraction of edges. Actual height window is essential.

## Proof
For P≥6^13, v_e=(N−ell)/(qr)≥(1/2)P^(2/75), v_e≤P^.1. Every cycle length≤12 balances by 0d9e9e3. In a radius≤6 subgraph use BFS tree from center and assign rational factors a_q,b_r such that v_e=a_q b_r on tree edges (root factor 1, solve by division). For extra edge, tree path closes fundamental cycle of length≤13, even hence≤12. Identity gives v_e=a_q b_r on every edge. With reduced a_q=A_q/D_q, b_r=B_r/E_r all four positive integers≤P^.6, by the path length.

Integer rank-one potentials are NOT automatic (path with valuations 0,10,0). But v_e integer and reduced fractions imply E_r|A_q, D_q|B_r (prime-by-prime), so v_e=(A_q/E_r)*(B_r/D_q) is a product of positive integers each≤v_e. One ≥P^(1/75)/sqrt(2).

For fixed q, enumerate E_r|A_q: at most τ(A_q) options. For prescribed E and A_q/E≥P^(1/75)/sqrt(2), every qualifying r gives an integer y=r*(B_r/D_q) in (N-P,N-3]/[q*(A_q/E)]. These y are distinct for distinct r since r>sqrt(P), multiplier≤v_e≤P^.1<sqrt(P), and r prime. Hence ≤sqrt(2) P^(74/75)/q+1 possibilities. Sum over divisors and q; analogously in the other factor branch sum over D_q|B_r at fixed r, swapping q/r and A/B. By elementary bound τ(n)≤C_delta n^delta for any fixed delta>0, choose delta=.005; then τ(A_q),τ(B_r)≤C P^.003. This bound applies also to isolated vertices. For vertex-disjoint subgraphs summing all retained edges gives
    E_ret ≤ C P^.003 [2 sqrt(2) P^(74/75)(1+log P)+P^.8+P^.95]
          = O(P^.99 log P) = o(pi(P)).
We used q≤P^.8,r≤P^.95, and bounded each reciprocal sum by complete integer harmonic sum. Sharper constants from PNT not needed; divisor-bound constant could be made explicit. Uniform N. If clusters overlap, charge every vertex with its multiplicity; any maximum multiplicity ≤P^.009 still gives o(pi(P)) using the exact exponent 74/75+.003=.989666..., though the additional O(log P) does not disappear at exponent 1. (Use any multiplicity bound ≤P^.009, leaving fixed power margin.)

## Quantitative local expansion
Fix a nonempty dyad Q≤q<2Q, R≤r<2R and put u0=log_P Q,t0=log_P R,W=K-u0-t0. Then v_e∈[P^W/8,P^W], since qr≤4QR and N-P≥N/2. For fixed 0<epsilon small, suppose a pruned genuine subgraph has degrees at least P^(1-epsilon)/Q for left vertices and P^(1-epsilon)/R for right. Assume h fixed with hW<K−1 by fixed positive slack, so all cycles≤2h balance by same integer argument as 0d9e9e3. A radius-j ball, j≤h, has rational factors with num/den≤P^(hW); divisor bound τ≤P^epsilon uniformly for large P (take smaller divisor exponent absorbing constants).

For ball radius j write X_j=sum_(q in ball)1/q and Y_j=sum_(r in ball)1/r. Root left. At odd j all neighbors of its left set are in ball, E_ball≥P^(1-epsilon) X_j; left set unchanged from previous layer. Count edges with A_q/E_r≥P^(3epsilon) as above: ≤P^epsilon(P^(1-3epsilon)+2Q)X_j <(1/2)P^(1-epsilon) X_j for large P (u0 bounded below 1, epsilon small). For remaining edges B_r/D_q≥P^(W-3epsilon)/8, grouping by D_q|B_r gives ≤(8P^(1-W+4epsilon)+2P^(t0+epsilon))Y_j. Thus
    Y_j ≥ (1/20) P^min(W-5epsilon,1-t0-2epsilon) X_(j-1).
At even j swap sides:
    X_j ≥ (1/20) P^min(W-5epsilon,1-u0-2epsilon) Y_(j-1).
These necessary expansions use actual height window and endpoint primality, no independence.

A positive-density genuine D graph has a dyad with E≫P/log^3 P by pigeonhole. Removing vertices below respective degree thresholds deletes ≤4P^(1-epsilon) edges, so nonempty pruned graph as above. Starting left gives Y_1≥P^(1-u0-t0-epsilon)/2 directly. If W≤min(1-u0,1-t0), h layers give side weight ≥(1/2)20^(-(h-1)) P^(1-K+hW-(5h-4)epsilon). Quantitative gap: hW<K−1 is also the short-cycle integer criterion. Exponent remains negative, not a contradiction with weight O(1). If W exceeds either side allowance, min in expansion weakens it further. No extra BFS layer through potentially unbalanced long cycles.

## First gaps / next action
Actual graphs need not admit a low-radius partition preserving most edges. Sparse spanners alone do not imply globally balanced cofactor potentials (long cycles may not balance). Need an additional structural or arithmetic gain beyond alternating sparse expansion, or bound inter-cluster edges. No effect on V_(16,rest)^+≤.296 yet; Goldbach open. No paid calls, rerun, main edit, Lean/lake.

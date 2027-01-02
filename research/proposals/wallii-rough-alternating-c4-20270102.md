# Mur II — row-disjoint alternating high/rough-low rectangles

- **Author/lane:** ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado.
- **Date:** 2027-01-02 15 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 start 2dc40068.
- **Task:** #1 / marked actual BF / simultaneous normalized rough occupancy and exclusive cohorts.
- **Status:** necessary uniform asymptotic dichotomy conditional on inherited analytic BF estimates; NEW elementary packing of genuine **distinct label rows**, not an upper bound, no closure.
- **Dependencies:** wallii-rough-common-occupancy-20270102.md §§1–4 (cycle14), with beta=41/20000=.00205, h=2/3, gamma=10^-8, kappa=2/10^13, c=1.02, same near-full rough-peeled core C, active q≤U=P/(log P)^5, at least .0012m marked positive overload. No extra AP theorem at qd, H++, F, EH or moving-shift theorem. Chebyshev/PNT to compare remainders to m; elementary asymmetric C4-free bound proved below (classical Kővári–Sós–Turán special case; this proof uses no external extremal theorem).

## Statement

For a hypothetical actual BF in the previous note and parameter choices, at all sufficiently large P **at least one** of these occurs:

1. Positive overload weight ≥ .0006m is carried by marked actual (i,q) incidences whose canonical rough low divisor d_i is itself a prime >P^.020.
2. More than .00029m genuine distinct labels can be partitioned into disjoint four-row alternating rectangles, each with two distinct high primes q1,q2>P^(2/3) in one dyad and two distinct rough low integers d1,d2∈(P^.00205,P^.020], and with labels i_ab satisfying q_a d_b | N−i_ab for a,b∈{1,2}. For each rectangle, every q and d has prior positive normalized occupancy (q n_q/m>1.02, d n_d/m>kappa), every divisor of either d has the same rough threshold, and the high and low exclusive cohorts are the genuine common-core cohorts from cycle14. All four labels are different, and no label occurs in two packed rectangles. On these packed incidences the positive overload weight exceeds .00029m as well.

An independent cap on individual q or d does not exclude this alternative. Unlike graph spanners with a rank-one residual relation, the packing here uses actual marked integer products, allows repeats of the same *modulus* across rectangles, and does NOT assert a multiplicative residual balance.

## Proof or derivation

Let rho=.020 and split the ≥.0012m overload of cycle14 by d_i>P^rho vs smaller. If the former weight ≥.0006m, the canonical decreasing-prime construction proves its d_i is a *single prime*: if the first factor is >P^beta we stop immediately, whereas otherwise every factor ≤P^beta and the last crossing gives d_i≤P^(2 beta)<P^rho. Thus the high-divisor side supplies (1).

In the other branch the small-divisor weight ≥.0006m. Each row i contains at most TWO distinct primes q>P^(2/3), as their triple product >P²>N. Retain only the marked q with maximal positive overload weight on that row (ties deterministic). All retained labels are now distinct and carry total weight ≥.0003m. Each weight is at most 1. This orientation step is essential: a cycle in the undirected support graph need not itself represent four distinct labels before orientation.

Partition the retained high primes into half-open dyads [R,2R). For each dyad make a bipartite multigraph: left vertices actual q in the dyad, right vertices the canonical d in (P^beta,P^rho]; edge copies are the retained labels i with qd|N−i. The left-right support is a simple graph, but edge copies may be multiple distinct labels. For fixed (q,d) the labels are odd and differ by a nonzero multiple of the odd integer qd; hence distinct labels are at least 2qd apart. Consequently multiplicity of every edge is at most 1+P/(2 R P^beta), without any AP distribution hypothesis.

While a simple four-cycle exists in the support, take ONE row copy from each of its four distinct edges, record these four labels as a rectangle, then remove their copies. When the last copy of an edge is removed, erase the support edge. This terminates, and the recorded rectangles are disjoint as sets of actual labels, since each retained row was assigned to just one q. It may reuse the same q,d edge across rectangles using different row copies. Every chosen row remains in the original C; deleting copies in this packing does not redefine owner cohorts or weights.

It remains to bound terminal uncovered rows. Suppose the final C4-free support has Q left vertices, D right vertices, z edges. Any pair of distinct d's has at most one common q. Hence sum of left degrees times (degree−1) ≤D(D−1); Cauchy gives z²/Q−z≤D(D−1) if Q>0 and hence z≤Q+D sqrt(Q). The empty case is trivial. Since Q≤2R and D≤P^rho, the uncovered copies in that dyad are at most

    (2R+P^rho sqrt(2R)) (1 + P/(2R P^beta))
    = O(R + P^(1−beta) + P^(rho+1/2)
          + P^(1+rho−beta−h/2)).

Use R≥P^h/2 for nonempty dyads and R≤U=P/L^5. The remaining fixed exponents are ≤.99795<1, and there are O(L) dyads. Thus the *entire* uncovered set is O(P/L^4 + L P^.99795)=o(m) uniformly in P,N, where m~P/L. This argument handles multiplicities through the final support and its per-edge cap; merely packing edge-disjoint simple cycles could not guarantee a positive fraction of actual row copies.

Since each uncovered copy weighs ≤1, the packed weight is ≥(.0003−o(1))m >.00029m for sufficiently large P. Its cardinality is at least this weight. Every packed (q,d) pair obeys exactly the original cycle14 normalized occupancies and exclusive cohorts (n_q−n_qd≥(1−o(1))c m/q, n_d−n_qd≥(1−o(1))kappa m/d). No new lower bound for n_qd besides positive ownership, no statistical correlation assumption.

For every rectangle, label differences in each q-fibre and each d-fibre obey the necessary exact integer relation

    2 q1 a − 2 q2 b = 2 d1 s − 2 d2 t,

where a=(i_11−i_12)/(2q1), b=(i_21−i_22)/(2q2), s=(i_11−i_21)/(2d1), t=(i_12−i_22)/(2d2) are nonzero integers with sizes ≤P divided by their respective double moduli. This merely rewrites the alternating sum of four labels; there is no assertion the d's are coprime or that the residual products balance. In particular for g=gcd(d1,d2), g divides q1 a−q2 b, but a,b may already have substantial common factors. This is an explicit structural target for the next analytic estimate.

## First unsupported estimate / quantified gain

Saturation-specific mixed four-prime incidence upper bound on such rectangles (or bound on maximal disjoint packing) strictly below .00029m is missing. Pairwise normalized occupancy and common-core smoothness alone have not been shown to contradict the rectangles. An unconditional uniform packing cap is especially suspect: analogous high-pair cohorts were abundant by genuine height averaging (1612df5d), though that theorem covers different modulus geometry and does not directly refute this new cap. The large-prime branch remains open. Merely tightening scalar mark-divisor density without same-height joint structure does not deal with both branches.

The new transfer from a weighted normalized marked-overload set to disjoint four-row configurations retains positive mass, not merely polynomially many distinct q or d. Both branches are necessary alternatives, not assertions each individually occurs. All constants use strict slack to absorb inherited o(1). Companion checker exact rational exponents and thresholds; 150 exact synthetic weighted-support tests (21,168 incidences, 4,383 packed rectangles), 135 actual prime-label diagnostics with relaxed finite cuts (7,994 incidences, 68 packed rectangles). These check row orientation, counting, spacing and packing identity, not BF realizability or uniform analytic bounds. No local executable Lean/lake.

## Next action

Seek a joint signed count or determinant lower bound in genuine alternating rectangles under the same weighted overload; use the saturation deficit in any candidate upper. Elementary finite core is amenable to Lean: multigraph edge-copy deletion leaves C4-free support; derive weighted residual bound from sum of squared degrees and per-edge cap. No paid calls, rerun, main change or push from this lane.

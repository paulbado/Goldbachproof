# Mur II — coprime marked rectangles forced by arithmetic fibre spacing

- Lane: arithmetic/combinatorics, PI Idriss Olivier Bado, 2027-01-02 16 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR121 07e4be97cc088c15e196de4626b98bdadb872757, previous wallii-rough-alternating-c4-20270102.md §§1–2 and wallii-rough-exterior-reach-20270102.md.
- Status: new uniform arithmetic strengthening of the cycle15 packing under the same inherited analytic BF hypotheses; finite combinatorial proof, no upper estimate, no closure. No moving-residue distribution assumed.
- Dependencies: cycle15 parameters beta=.00205, rho=.020, h=2/3, gamma=10^-8, kappa=2e−13, active high primes q≤P/(log P)^5, every canonical mark has all prime factors >P^gamma. No use of revised exterior parameters or mixing their margins. Same m=π(P)−1, K∈[5/3,1.68].

## New statement

The precise alternative of cycle15 is valid with an added **coprimality** constraint: either ≥.0006m overload comes from a large prime mark d>P^.020, or >.00029m actual distinct labels admit the earlier row-disjoint alternating rectangles (q1,q2 distinct in same dyad, d1,d2 distinct small rough marks), *with gcd(d1,d2)=1 in each rectangle*. Since q's are high and d's low, q1,q2,d1,d2 are pairwise coprime. Moreover their additive alternating sum of labels is always nonzero. These results use actual divisibility of N−i, not merely the shape of an arbitrary bipartite support; we do not claim cancellation of the multiplicative determinant.

## Proof

After the cycle15 split and orientation, the small-mark distinct labels carry ≥.0003m weight, each ≤1. All their normalized occupancies are as before. Partition the high q's into dyads [R,2R) with R≥P^h/2 and R≤U=P/(log P)^5. In any current residual multigraph put e_q=# surviving labels at q; E=Σe_q, Q=# q vertices≤2R, D=# d vertices≤P^rho. Multiplicities m_qd≤M=1+P/(2 R P^beta) by odd spacing, since qd divides each N−i.

NEW: For an individual label i at q with mark d_i, the number of other surviving labels j at q with gcd(d_i,d_j)>1 is at most
    H=J(1+P/(2R P^gamma)), J=ceil(1.68/gamma).
Indeed every such j shares some prime p|d_i, p>P^gamma. Each of i,j is odd and lies in the same residue modulo the odd integer qp, since p|d_i|N−i and p|d_j|N−j. There are ≤1+P/(2qp) labels in that progression; d_i has at most J distinct factors since d_i≤N. This bound also accounts for equal marks, no assumption on prime distribution within qp. It remains true after arbitrary deletions of row copies.

Greedily remove four copies only when a rectangle with coprime d1,d2 exists. The four copies are distinct labels because of the initial orientation. At termination no coprime pair of d's has two common q's. The number of unordered pairs of surviving copies at the same q with coprime marks is at least (Σe_q²−(1+H)E)/2 (each bad pair contributes twice to the per-row count bound). On the other hand each unordered pair d1,d2 coprime can be represented at only one q, with at most M² choices of copies. Thus
    E²/Q−(1+H)E ≤ D(D−1)M²
by Cauchy–Schwarz. Q=0 is trivial. Solving the quadratic, or splitting by E≤Q(1+H), gives
    E≤Q(1+H)+D sqrt(Q) M.
The residual bound is therefore, uniformly in a dyad,
    O_gamma(R + P^(1−gamma) + P^(rho+1/2) + P^(1+rho−beta−h/2)).
Summing O(log P) dyads, R≤U, powers fixed strictly less than 1 (1−gamma=.99999999), yields o(m) by PNT; no effective threshold claimed (gamma is tiny). The old proof for unrestricted rectangles cannot simply yield this: in an arbitrary multigraph all d's might share one prime and no coprime rectangle can occur. The arithmetic spacing bound forbids that concentration at the required total mass. Because loss is o(m) and removed weights still unchanged, packed mass >.00029m as before, now only coprime marks.

Every packed rectangle has nonzero integer delta=i11+i22−i12−i21. If delta=0 then i11−i12=i21−i22; the former is a multiple of 2q1 and the latter of 2q2 by odd spacing. Thus the common difference is divisible by 2q1q2>P while its absolute value is <P. It must vanish, contradicting distinct labels. For the signed determinant one has exact divisibility
    q1 q2 d1 d2 | (N−i11)(N−i22)−(N−i12)(N−i21)
with delta≠0; this alone is not an upper bound on the number of packed rectangles. Since d1,d2 coprime, an exterior row owning both lies in exactly the residue N modulo d1d2 (and not a weaker lcm). This opens BV on fixed small product d1d2≤P^.04 for global sums, subject to multiplicity/weight control; it is NOT BV at qd.

## Checks and first lock

Companion Python checker verifies exact finite coprime pair spacing, packing and determinant congruences on actual odd prime labels with relaxed parameter cuts; checks finite extremal inequality separately. No Lean/lake available on local runtime. Primary arithmetic proof self-contained; the PNT/BV sources are inherited Vaughan and MV as in cycle15. No paid calls or reruns, no push from this lane.

First lock: a genuine uniform bound on coprime marked alternating rectangles under the same overload and smoothness, below .00029m (or enough additional deficit), plus the large prime alternative. No inference from generic complete graph densities, almost-all N, or finite examples.

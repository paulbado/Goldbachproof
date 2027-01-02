# FirstFailure: descending cofactors and cross-height terminal-tail bound

- Status: **proved arithmetic implication conditional on actual FirstFailure and BadFamily**. Lean source included; CI status pending at initial commit. No assertion of a first failure or closure.
- Source: cfda0e28563f2bf92165bd82a05bf73a50c7c75f (PR #121), Goldbach/M23RankCuts.lean and WilliamsonMurIIExtensions.lean; sprint 53262820179, deficits/referee.
- Target: reduce the terminal rank candidates, uniformly in the height N, before seeking M2/M3 moment closure.

Let P be a first failing prime, p its previous prime, and N an even bad height for P. Rank p has a unique prime owner j ≤ p with N=j+ph (h odd positive); existence follows from previous_prime_divides and uniqueness from shared_odd_bound plus Bertrand. For any odd prime q<j, firstFailure_rank_cut applied at q gives i≤q and r≥q, r<P prime, N=i+rb. Since i<j, the modulus r cannot equal p (2p>P−3 and both indices odd); hence r<p. Since N−i>N−j=ph, b>h and b odd, so b≥h+2. This proves the exact inequality

    q(h+2)+3 ≤ N = j+ph.

In particular if (p−q)(h+2)<p+3 then q(h+2)+3>ph+p≥N, contradiction.

Define T(p,h)={q odd prime ≤p : (p−q)(h+2)<p+3}. This nonempty tail depends only on (p,h), not on N. If j∈T, j must be its smallest prime. This is stronger than uniqueness of the owner at fixed N: for fixed rank P and cofactor h, **over all possible heights N** at most one late-tail candidate survives. For any finite cofactor set H, the number of candidate pairs (j,h) as above with h∈H is ≤ |H|, by injection into h. Since a height is recovered as j+ph, the same cap holds for heights. If N≤P^K, p≥P/2 by Bertrand and h<N/p≤2P^(K−1); the number of positive odd h in that range is ≤1+P^(K−1). For K≤1.68, late-tail heights ≤1+P^0.68. No constant depends on N.

Lean: Goldbach/M23RankTerminal.lean proves five statements (the witness, gap, exclusion, cross-height uniqueness and finite cardinality), with explicit axioms inspection. The last numerical asymptotic corollary is a written deduction, not claimed formalized. Numerical script verifies the exact implication on finite cofactor fibers (not a search proving FirstFailure).

First remaining lock: owners outside T(p,h). The rank argument only excludes near-terminal q, and cannot bound all possible early owners or yield the missing uniform lower bound on the jointly deficient moments. No promotion of almost-everywhere results to pointwise. This is not a solution of Williamson or Goldbach.

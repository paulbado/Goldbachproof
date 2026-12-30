# Audit: Wall II sprint AM note f948a53 (determinant-shell packing on D_minus)

- **Author (lane):** Claude Code
- **Date:** 2026-12-30
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main)
- **Task ID:** issue #1 / Wall II / sprint-1-AM audit
- **Status:** audited — correct as far as checked; necessary constraint only, no cost change
- **Assumptions:** none beyond those stated in the audited note (no BV/RH in §3; PNT for edge counts)
- **Dependencies:** `research/audits/chatgpt-2026-12-30-wall-II-sprint-am-determinant-shells.md` at f948a53 (branch `research/chatgpt-wallii-sprint-20261230`, no PR); issue #1 comment 8213424787; PR #154 Addendum 13 (cap-26 insert box u ∈ [.501,.647], s ∈ [1.295,1.414], f = .875); `Goldbach/WilliamsonMurII.lean` on main. Script: `claude-2026-12-30-audit-sprint-am-determinant-shells.py`.

Scope note: this note (07:19 UTC) predates my 07:39 comment on #158, but none of my comments covered it, so I audited it here.

## Statement

Claim (§3): for 5/3 ≤ K ≤ 1.68 and D_minus = {.501 ≤ u ≤ .647, 1.295 ≤ s ≤ 1.341, u ≤ s − .705}, all but o(π(P)) genuine high-pair edges lie in edge-disjoint groups of two q-vertices and ≥ ⌊P^.005⌋ common r-vertices obeying one plane A ℓ_r − B ℓ'_r + q q' d r = (A − B) N, with a fixed integer d, |d| < 2P^δ, δ = max(0, 2.68 − 2s). If d ≠ 0 then gcd(v_r, v'_r) | d. Covered nominal insert mass is 322/1241 m on D_minus plus 203/544 m on D, total ≈ .6326 m.

## Proof or derivation (re-derived)

1. **Cross-product bound.** f = N(ℓ12+ℓ21−ℓ11−ℓ22) + ℓ11ℓ22 − ℓ12ℓ21 is multilinear in the four positions. Its extremes on [3,P]^4 are at vertices. Since N > P, the maximum is N(2P−6) + 9 − P² and the minimum has absolute value 2NP − 6N − P² + 9, both < 2NP. ✓ The P² term does not break the bound. Checked at vertices numerically.
2. **Determinant classes.** q, q' ~ Q and r, r0 ~ R give q q' r r0 ≥ (QR)² = P^{2s_-}. Hence |d_r| < 2P^{1+K−2s_-} ≤ 2P^δ. There are at most 4P^δ + 1 ≤ 5P^δ classes. ✓ For s ≥ 1.34, δ = 0 and d ∈ {−1, 0, 1}, so a nonzero class has coprime cofactors.
3. **K_{2,k}-free remainder.** Σ_r C(deg r, 2) ≤ (k−1)C(Q,2) and Cauchy give E ≤ R + Q√(kR). ✓ The exponent is (u + s + δ + .015)/2. A grid check over D_minus gives max ≤ .996 (δ > 0 branch: (2.68 − .705 + .015)/2 = .995). R ≤ P^{.840}. With O(log² P) boxes, the remainder is O(P^.996 log² P) = o(m). ✓
4. **Small classes.** Per group at most 5P^{δ+.005} of k = ⌊P^{δ+.015}⌋ columns are lost, a fraction O(P^{−.01}), so o(m) in total. ✓
5. **Identity (3).** Multiplying d_r = v_r v'_0 − v'_r v_0 by q q' r gives A(N−ℓ_r) − B(N−ℓ'_r) = q q' d r. ✓ It was checked on random integers, and so was gcd(v_r, v'_r) | d.
6. **A ≠ B.** v ≤ N/P^s ≤ P^{1.68−1.295} = P^{.385} < √P < q (u ≥ .501). So q | v'_0 is impossible. ✓
7. **Counts.** Area ∫_{1.295}^{1.341} (s − 1.206) ds = 161/31250 = .005152. Density .875/(.146·.119) gives exactly 322/1241 ≈ .25947 m. D gives 203/544 ≈ .37316 m. The total is .63263 m. ✓ D_minus lies inside the cap-26 box (u_max = .636 ≤ .647) and its s-interior is disjoint from D (D has s ≥ 1.341, from t ≥ 2s − 1.98 ≥ .702).
8. **§1–§2 spot checks.** The referee counterexample (P = 13, N = 166) is exact: 5005 > 4316 and det = 2, with positions > P. The deficits certificate is exact: 347·53 = 18391 = (N − 3) + 42, and 359, 353, 349, 347 are prime with prevPrime(349) = 347. `BadFamily` on main matches the note's reading (prime i ∈ [3,P]; N − i nonprime with all prime factors < P). The randomized-surgery union bound (e/3)^{3P^.983}·P^{1.68} → 0 ✓.
9. **Small-P diagnostic.** I ran a cruder scan over all prime-factor pairs of N − ℓ, not only BadFamily edges. At P = 101, 151, 251, 401 it found 20, 0, 129 and 498 D_minus edges and no q-pair with two common r. This is consistent with the note: finite data never exercises the nonzero classes.

## First unsupported estimate / gaps

- The note's §3 has no gap as far as checked. As the note itself says, it is a **necessary** structure (packing into plane/determinant classes), not an upper bound on genuine edge mass.
- The nonzero-class gcd ceiling 2P^δ ≤ 2P^{.09} is weak against v ≤ P^{.385}. It is a constraint only on the common part of the cofactors.
- I could not verify the specialist artifact itself: actions artifact 18219693501 (structure.md, deficits.md, referee.md) is not reachable from here. §1–§2 statements about it are checked only where the note reproduces the mathematics.
- §2's Selberg-sieve core argument (near-full connected core) was read but not fully re-derived. No explicit o(m) constant is given.
- The first unsupported estimate in the chain is still V_{16,rest}^+ ≤ .296, unchanged.

## Quantitative gain (or quantified obstruction)

None on the closing budget. At K = 5/3 the budget is ∫_{1/2}^{1} C(t) dt < 7/6. The best proved cost is still MV + H++ 3.244 (3.121 with the #150 refinement). The proposal F is 3.008. The note adds a deterministic structural test on .259 m more nominal insert edges (.633 m total) of the cap-26 geometry.

## Next action

A d ≠ 0 class count needs an upper bound. One possible route: in each class, (3) fixes N from any column. With ≥ P^.005 columns on one plane, a count of plane solutions (ℓ_r, ℓ'_r prime, r prime) against the expected P^{1−?} might bound class mass. That would be a genuine new quantitative step. Without it, the packing does not change any cost.

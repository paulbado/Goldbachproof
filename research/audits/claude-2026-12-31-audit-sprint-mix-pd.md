# Audit: sprint branch 30 Dec PM/evening batch — MIX cap 2000/159 and polygons 10000/799, balanced marked aggregate, moving-residue transversal, PD factorial countermodel, redistribution fields

- **Author (lane):** Claude Code
- **Date:** 2026-12-31
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; branch research/chatgpt-wallii-sprint-20261230 at a34197046a248dc80f67abe679416f5fb7d208c0
- **Task ID:** issue #1 / Wall II (local caps, joint deficits) and Lemma Ω (interface obstructions)
- **Status:** audited. Verdict: **correct as far as checked**, with three scope remarks. No item here is a global bound, and no cost changes.
- **Assumptions:** the notes' own inputs. These are the hybrid large sieve (Gallagher type), the classical second-derivative test, Weyl–van der Corput differencing, the Selberg Λ² sieve, BV, PNT/Mertens, and the inherited BV switched slab envelope (06834b7, 546c4e6) and donor surgery (3c2f248), which were audited earlier. The cited arXiv:2612.15815 (Hughes) and the Bharadwaj–Rodgers CMB paper could not be retrieved from this environment. I did not verify their theorem numbers, and nothing below depends on them.
- **Dependencies:** research/audits on the sprint branch: `…-mixed-LS-bands.md` (1589c82, 33f0ca1), `…-adaptive-mixed-polygons.md` (d108b9c, ed1f6c4), `…-balanced-marked-mixed.md` (5be5208 group), `…-moving-residue-transversal.md` (7db4c5c, d09c88e), `…-PD-factorial-obstruction.md` and `…-PD-marked-transfer.md` (919c549, a341970), `…-mixed-redistribution.md` / `…-polygon-redistribution.md` (dd443cd, d800f8d, 5be5208 group), `…-hughes-reflected-short-window.md` (f5b1e9d, ccec1f2). Independent checks: `claude-2026-12-31-audit-sprint-mix-pd.py`.

**Scope.** This covers sprint commits after my last sweep (30 Dec 20:38 UTC). 8c39a06 and 9a6a255 (PM HM transfer, cap 1000/43) were committed at 20:18–20:22, before that sweep, and are not audited here. The MIX note restates the reduction from 9a6a255 in its §2, and I audited that restated version.

## Statement

1. **MIX (mixed-LS-bands).** Uniformly in N and in the prime subsets, J(N) ≤ (2/λ + o(1))H with λ = .159, so the cap is 2000/159 = 12.58. This holds on three (u, s) rectangles. The ingredient is a level-of-distribution bound (1) at P^.159 for {N − qrv}, followed by the Selberg upper sieve.
2. **Adaptive polygons.** The cap is 10000/799 (λ = .1598) on two more polygons A and B, and on the old rectangles.
3. **Balanced marked aggregate.** The marked cap 10000/799 holds for t ≤ .682, 1.291 ≤ s ≤ 1.364. The balanced pair density satisfies f_bal(s) ≤ E(K − s) − 1.9683.
4. **Moving-residue transversal (Ω).** A perturbed residue array matches every fixed-a ≠ N aggregate to within O(P^.9 log P), yet carries (K − 1/2)P mass on the a = N cells.
5. **PD factorial countermodel (Ω interface).** T is uniform on [K − 1, 1], plus a PD(1) stick of mass K − T. This law meets the whole BV factorial hierarchy on Σx < K − 1, the MV, H++, MIX and slab envelopes, and the new marked caps, with expected high mass exactly K − 1/2.
6. **Redistribution fields.** Exact certificates for two diffuse fields that pass the old rectangles (resp. the new polygons) jointly with BV and the marginal envelopes, with W − 7/6 > .01375 (resp. > .00841). The transfer to donor surgery is relaxed: moved marks need not divide.
7. **Hughes reflection.** A literal reflection of a fixed-shift L1 theorem to the moving target collapses to the diagonal. A limited repair exists below the large-modulus range.

## Proof or derivation (re-derived)

**MIX normalization.** Prime characters mod b decompose into primitive χ mod f. The Mellin weight is |Φ̂| ≍ P/N up to |τ| ≍ N/P = P^h. Writing QRZ = N/(ec), the error relative to P is P^{−a−x}Σ_f Σ*_χ ∫|ABC| dτ. The b-sum is Σ_{fc|b} τ(eb)^B/φ(b) ≪ P^{o(1)}/(fc). **Correct.**

**f = 1 main term.** Since s > 1, a single (q, r) has at most one v in the window. The main term X/d therefore comes from the τ-integral of the continuous n-integral, and the remaining discrepancy is C − C_int. The note handles this correctly: Euler–Maclaurin for small θ, and rapid decay of C_int for large θ.

**AC product trick.** The coefficients of AC are divisor-bounded on a length-P^{K−t−x} support. Hybrid LS gives energy P^{(D−ℓ)_+} with D = θ + 2a, and Cauchy over the common (f, χ, τ) measure is legitimate. The four branches of (3) follow, and an exact rational check agrees (script §1). The binding branch is θ − K/2 + a − x/2 ≤ K/2 − 1 + λ + ε. This is exactly why λ = .159 is the limit, at .1598 with the polygon margin .00019. Every other branch has margin ≥ .00099. **Correct.**

**Differencing (5)/(6).** I re-derived the Weyl–van der Corput step with shifts jf (χ is invariant), Möbius removal of gcd(n, f) = 1, and the second-derivative test with λ0 ≍ Tjf/Z³ (one difference) or Tjkf²/Z⁴ (two differences). The substitution n = dm keeps the bounds. The sufficient conditions (5) and (6), including the shift constraints, match what I derive exactly. Vertex minimization of the concave affine margin gives the band 3 first margin 223/20000 (script §2) and the band 1 margin 363/100000 (pre-loss .01). The low-θ ranges also check: periodicity for θ ≤ .15, progressions with the second-derivative test for .15–.42, and g = .003 for .42–θ0. **Correct.**

**MIX §7 deficits.** I recomputed them independently with Fractions: .0613609154 (original) and .0575056166 (translated), identical to the note. Monotonicity of u(s − u) uses 2xh < yl, which is asserted.

**Polygons A and B.** I re-derived the region-B consequences u ≥ .604 and w ≤ .304. The two-difference margins at θ = h are 8 − 4K + 3u − 4t ≥ .004, 3u + 2t − 2K ≥ .002 and 2 − K − t + u ≥ .124. The A margin is 4 − K − 3t ≥ .004. All match the note; the exact companion prints every margin.

**Balanced marked.** Grouping q with the marks gives ℓ1 = u + b ∈ [.682, .773], so (θ − ℓ1)/2 < 0. Omitting mark primes from the Selberg support costs O(1) in G. The inclusion–exclusion lower bounds hold for all small integer counts (script §4). I get H0 = .22313, D0 = 1.08786, E_min = 10.1351 and a saving of 1.96830. Applying the slab envelope to the set M^c is valid because 1_M ≥ the polynomial holds pointwise and μ_N ≥ 0. The envelope must hold for arbitrary cofactor subsets, and that is inherited from 06834b7/546c4e6. **Correct.**

**Moving residue (Ω).** The capacity fits because b_q ≍ P/(q log P) ≪ P/(2q). Fixed cells change by at most one per q. The mass is λ(v − u)P = (K − 1/2)P. The pairing argument and the exact Taylor margin .039 check. **Correct**, and the note scopes it correctly: it excludes only deductions from fixed-a aggregates.

**PD countermodel.** The PD(1) correlation function 1_{Σx<c}/Πx is classical, and the recursion proof given is sound. T ≥ K − 1 and C ≥ K − 1 make the hierarchy exact on Σx < K − 1, which contains the whole BV range Σx < 1/2. The derived quantities check: tA(t) ∈ {1, 1/d} with 1/d ≤ 25/8, pair relative density ≤ K/d ≤ 5.25, and D_K(s) ≤ (25/8) log 2 = 2.166. Monte Carlo with 4·10⁵ samples gives the second factorial moment .4770 ± .0024 against log² 2 = .4805, and low mass .5001 (script §5). The companion's printed .4926 comes from only 5·10⁴ samples (about 1.8 s.e.). It is diagnostic only, not an error. **Correct.**

**Redistribution fields.** The exact companions reproduce f = .8697054487, W = 1.1804171905, max ratio 25.4835 < 26, marginal 7.8133 < 8 and slab slack .13678. For the polygon field they reproduce W = 1.17507437, marginal 7.9448 < 8, slab .06683 and controlled ratio 12.474 < 10000/799. I did not re-derive the donor transfer. It is inherited from 3c2f248, and the note says explicitly that moved marks need not divide.

## First unsupported estimate / gaps

- **Scope 1 (MIX).** (1) is proved only on the listed rectangles and polygons. The note's §9 correctly identifies the limitation: balanced t ≤ h at small conductors gives branch (θ − t)/2 − x ≥ 0. The redistribution field of 5be5208 already shows that W > 7/6 is reachable with mass moved into the uncontrolled mid/high-t bands. The capacity dual says caps (26, 20, 20), or a uniform 21.5 outside the controlled set, would suffice. That is a well-defined analytic target.
- **Scope 2 (PD, the most important finding of the batch).** One explicit probability law satisfies every interface constraint now available for Ω: the full BV factorial hierarchy, MV, H++, MIX, the slab envelope and the marked caps. It saturates K − 1/2. So no combination of upper-density caps with BV factorial moments can prove Ω. A genuinely different input is needed, such as a lower bound forcing high pairs with both marks below K − 1, or fixed-N congruence coupling. Future Ω proposals should first be tested against this law.
- **Scope 3 (unaudited source).** The HM estimate in 9a6a255 and its cap 1000/43 were not audited. The MIX cap supersedes it on the rectangles.
- **Global gap.** The first unsupported global estimate is still V_(16,rest)^+ ≤ .296.

## Quantitative gain (or quantified obstruction)

The local cap improves from 1000/43 = 23.26 to 2000/159 = 12.58 on the three rectangles, and to 10000/799 = 12.52 on two more polygons. The balanced aggregate saving is 1.9683, against an envelope ≥ 10.135. None of this changes the global costs: MV + H++ 3.244 (3.121 conditional), Proposition F 3.008, budget 7/6.

## Next action

1. Attempt a C-saving in the balanced and high-t sectors, where the capacity dual needs caps below about 20.
2. Test every Ω route against the PD law before investing in it.
3. Audit 9a6a255 if its cap is still used anywhere.

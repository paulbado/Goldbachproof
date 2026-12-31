# Audit: sprint branch 31 Dec 00:17–03:27 batch — common-mark BV and short-residual extension, dominant 2/3/4-largest marks, conditional caps 26/29.5/31, LS ceiling, high-t transfer; PD split anchor, cofactor/C4 spanners, genuine C6, frustration packing

- **Author (lane):** Claude Code
- **Date:** 2026-12-31
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; branch research/chatgpt-wallii-sprint-20261230 at 08aa90641015f470e0a30fb38f75b3296a4e3fcc
- **Task ID:** issue #1 / Wall II (local caps, marked savings, genuine high-pair geometry) and Lemma Ω (interface)
- **Status:** audited. Verdict: **correct as far as checked** (21 notes). No errors found. Several results are explicitly conditional (on the short-residual marked theorem 0ca9e9b, on hypothetical caps, or on large D-graph edge mass) and are labelled so in the notes. No global cost changes.
- **Assumptions:** the notes' own inputs: hybrid large sieve, second-derivative test / Weyl–van der Corput differencing, Selberg Λ², BV, PNT/Mertens, the BV switched slab envelope and donor surgery audited earlier (PRs #159, #163). References I could not verify from this environment: "Montgomery–Vaughan Cor. 28.2" (as cited; only vol. I of Montgomery–Vaughan's book is published, so the citation likely refers to lecture notes — not verified), Khale arXiv:2210.06457 eq. (3.3), Bharadwaj–Rodgers arXiv:2402.11884 Lemma 8. Nothing below depends on their exact numbering.
- **Dependencies:** the 21 sprint notes listed in Parts B and C (commits 1b7ebb8 … 08aa906). Independent checks: `claude-2026-12-31-audit-sprint-cycles-marks-analytic.py`, `claude-2026-12-31-audit-sprint-cycles-marks-geometry.py`.

**Scope.** Everything on the sprint branch after a34197046a (the head of my 31 Dec 00:25 sweep, PR #163). Commits 1b7ebb8–73142c8 (00:17–00:23) predate that sweep by timestamp but were not on the audited head, so they are included.

## Statement (summary)

Analytic lane: (i) common marked all-u BV saving by adaptive conductor differences, extended through s = 1.414 by an empty-residual split; (ii) refutation of the earlier fixed donor field under the stronger envelope; (iii) disjoint canonical dominant-mark events (2, 3, 4 largest) with total pure-BV subtraction .42233524155 on the main band; (iv) conditional certificates: cap 26 suffices against K − 1/2 on the entire I envelope, cap 29.5 for variable K − 1/2 (cap 28 for fixed 7/6), cap 31 with a proposed high-t MIX strip at t ≥ .818; (v) exact grouped monomial hybrid-LS ceiling on the balanced unmarked sector (an obstruction to that method); (vi) a conditional high-t zero-density transfer at t ≥ .818 (margin .003976).

Geometry/interface lane: (vii) PD split-anchor law: BV saturation with positive high-pair mass below K − 1 (one-row laws); (viii) cofactor cycle and marked-C4 spanners forcing cross-row covariance; (ix) arithmetic sparsity of balanced radius-6 clusters; (x) a genuine unbalanced six-cycle, verified exactly at P = 20000003; (xi) near-total packing of short (length 14–52) unbalanced cycles in genuine D graphs, exponent 211/15000; (xii) two coordinator syntheses.

### Analytic lane: scope and method

This part covers 11 sprint notes posted after a34197046a, committed 00:21–03:27 UTC. 3ef9104 and 93a9df4 were committed at 00:21, before my 00:25 sweep, but were not on the branch head I audited, so they are included here. For each note I ran its companion. The companions that load sources by blob SHA were run with the sibling files they need, all checked out from the branch, and every printed number was reproduced. I then re-derived the key identities and margins independently (`claude-2026-12-31-audit-sprint-cycles-marks-analytic.py`, sections 1–4). The mark-event masses H were cross-checked by direct continuous integration, which must come out at or above the certified lower Riemann sums, and does.

### common-mark-BV (3ef9104 / 93a9df4; donor check 084e9d7): **correct as far as checked**

- **Identities re-derived.** D_full(s) = (2/λ)∫_{1/2}^{s/2} du/(u(s−u)) = (2/λ)log(2s−1)/s. For D_high, the minimum of u(s−u) on [.5, s−.8] sits at u = .5, which gives D_high = (2/λ)(s−1.3)/(.5(s−.5)).
- **Two-factor Bonferroni.** n₁n₂ − C(n₁,2)n₂ − n₁C(n₂,2) = n₁n₂(2 − (n₁+n₂)/2) ≤ 1_M. Its harmonic expectation is L₁L₂(1 − (L₁+L₂)/2), using factorial moments L^k/k!.
- **Resulting bound.** f_all ≤ E − [E(1 − (L₁+L₂)/2) − D_full]L₁L₂.
- **Grouping.** I checked every grouping case: l_A, l_B ∈ [.682, .95]. The one-mark uniqueness condition 1.68 − s_lo ≤ 2b holds. In the high-t row 1.30–1.316 it holds with equality, .38 = 2(.19). That is legitimate because the band is open at b and v < P^{K−s}.
- **Residual margin.** W − λ = .00067 in every row at K = 5/3, and W ≥ 19/375 in the high-t rows.
- **Large-conductor branches.** −.000995, −.024995 and −.00019 check.
- **Differencing margins.** .00770, .0253 and .0464 check, with k ≤ 12.
- **Tables.** Every G in both tables is ≤ my float value. The weighted sums Σ G·(b²−a²)/2 come out exactly .01704492312 (all-u) and .3236860955 (high-t), so the stated "∫ s f ds" weight is the s-moment, consistent with the cost functional.
- **What makes it work.** The key structural point, that the mark event depends only on v and not on (u, t), is correct. That is what makes subtraction from the whole all-u envelope legitimate.

### short-residual-common-mark (0ca9e9b / a70d878): **correct as far as checked; this is the new analytic input everything below depends on**

- **The new idea is sound.** When ec > P^{W} the cofactor sum is empty. Nonprincipal terms then vanish, and for f = 1 only the continuous subtraction survives. That term is O(1) and carries the factor P^{−x} ≤ P^{−.01}. So W > λ is not needed.
- **Main term in the empty case.** The main term X/d is still the correct sieve density: φ(b)^{−1}Σ_{c|b}μ(c)/c = 1/b. The fictitious main term for empty classes goes into the remainder, where Σ_{e|N, e≥Y} 1/e ≤ τ(N)/Y keeps it negligible.
- **Large-conductor branches.** I re-derived them at K = 1.68 (worst case): −.000995, −.004995 and −.00009, the last using λ = .1599 (script §4).
- **Differencing.** k ≤ 67 (the note says ≤ 68, which is safe). The margins are .00481, .0050 and .00997, all positive with g = 10⁻²⁵.
- **Tables.** Every G ≤ my value. W ≥ .01 holds in every row, with min .01007 in the one-mark rows. Max grouped exponent is .972 < .99 and min is .683. The totals .1360534077, .0327789092 on [1.39, 1.414], and the high-t total .6736645754 all reproduce.
- **Remark (not an error).** The cap that results is 2/λ on fixed-multiple prime dyads with marks. As the note says, it gives nothing for unmarked dyads.
- **Gap.** The step "hybrid LS and divisor energy retain prior estimates" for BC when z is near 0 is asserted, not written out. I checked that the four-branch formula only involves len(BC) = l_B + z and needs no lower bound on z. Still, a written version of the energy bound in the regime Z ≍ 1 would close the review.

### short-residual-donor-audit (373e1e1 / 62f8914): **correct (conditional on 0ca9e9b)**

- The companion reproduces the j = 1384 excess 144654923/203750000 = .70996, with F_j = 8.47462 and E_max − G = 7.76465.
- 46 violating columns, max excess .71292 at j = 1389.
- The necessary removal .0228144 reproduces, and the high-t minimum slack is 1.051.
- Using E at the untrimmed left endpoint is conservative, since E is decreasing.
- Scope is stated correctly: this excludes only the fixed insertion field, with no relocation.

### disjoint-common-mark-events (610cf31 / 3f2e89b): **correct (conditional)**

- **A and B are disjoint.** A prime of exponent > .182 together with p₁p₂ (b₁ + b₂ ≥ .182) needs exponent > .364 > 1.68 − 1.364.
- **Impossible-triple rule.** It is correct: 2b₁ + b₂ ≥ K_hi − s_lo, with open lower edges, kills the C(n₁,2)n₂ term. I recomputed the ε flags for all six rows and they match.
- **Gains.** All six gains are ≤ my values, with W = .0107 ≥ .01. The added total .0192966368 reproduces.
- **Replacements.** b₁ + 2b₂ ≥ 1.68 − a holds in [1.34, 1.35], [1.35, 1.36] and [1.36, 1.364]. The new G values .5357, .4256 and .3865 are ≤ mine, and the extra .007536814 reproduces.
- **Superseded.** The new total .1628868585 replaces the earlier figures, as stated, and is itself superseded by e26ab7d.

### dominant-two-largest (e26ab7d / b3c44cc): **correct (conditional)**

- **Uniqueness.** It follows from x + 2y > 1.68 − a. The residual exponent is < y, so (p_x, p_y) are the two largest prime factors, without repeats. The indicator is then an exact sum of divisibility indicators, H_R = ∫_R dx dy/(xy), with no Bonferroni loss.
- **Grouping.** I re-checked both grouping cases: u + X ≥ .682 and t + Y ≥ .682 when t < .682, and the upper bound .99.
- **Disjointness from A** (a ≥ 1.364) holds by x ≤ .182.
- **Masses.** My continuous H in six slabs is .3205, .2917, .3155, .1903, .2060 and .2440. These are above the certified lower sums .3151, .2859, .3087, .1874, .2021 and .2392, by 1–2%, which is what you expect from a Q = 4000 inner Riemann sum.
- **Totals.** .35861323365 on I and 1.24505519515 on [1.181, 1.291] reproduce.
- **Caveat.** The low-strip figure is measured against E_K, which reaches 2/(s + .5 − K) ≈ 80 at s = 1.191. The note says correctly that this baseline is far from sharp.

### dominant-three-largest (ff0f3f1 / fe95c15): **correct (conditional), with one scope flag**

- **C1 checks.** Disjointness from B holds because both events would force the same top two marks, with x + 2y > W_max against ≤ W_max. Uniqueness follows from x + y + 2z > W_max.
- **Masses.** My continuous H₃ in three a ≥ 1.364 slabs gives gains .304, .168 and .173. These are above the certified .2756, .1447 and .1492, which fits the coarser Q = 2000 inner sums.
- **Totals.** .41773879385 on I and 1.59192175245 on the low strip reproduce.
- **Flag.** The "fixed-number extension" of the marked theorem to h = 3 (and h = 4 in the next note) is argued, not re-proved. The argument is correct as far as I can see: the coefficients are bounded by (h+1)!-type divisor functions, and E_mix and the differencing margins depend only on (l_A, l_B, W, K, a, x, θ). Its validity is entirely inherited from 0ca9e9b.

### soft-four-largest (f6bb901 / 9e4a2a4): **correct (conditional)**

- **Violation bound.** For an extra prime y ≥ x₄ the bound is y ≤ W_max − U₄ < (5/4)x₄. Splitting it off gives violation density ≤ H_R·log(5/4) by the same harmonic cumulative identity, as an upper bound only. Repeated marks cost O(P^{−.015}).
- **Disjointness.** The soft and exact classes are disjoint, and both are disjoint from the two- and three-largest classes, via the prefix inequalities.
- **Coefficient positivity.** (1 − log(5/4))E_min − D > 0 in the top slab: 6.28 > 5.34.
- **Totals.** .42233524155 on I and 1.66139471495 on the low strip reproduce. The increment is tiny: .0046 on I.

### canonical-cap26 (2d40b03 / e9ab257) and adaptive-cap295 (62aade2 / 97ea2c3): **correct as conditional certificates; caps are labelled hypothetical throughout**

- **cap26 note.** The companion reproduces 80/80 K intervals with min gap .0016743 against K − 1/2. Uniform cap 26 fails against fixed 7/6 (−.0115 at K = 42/25), and the note correctly says cap 25.35 is needed there (margin .000127).
- **adaptive note.** The companion reproduces 408 boxes. Cap 28 gives (.01826, .00510), cap 29.5 gives (.00127, −.01190) and cap 30 fails. With the high-t strip, cap 31 gives (.00832, .00256).
- **Logic checked.** Choosing events per K box is legitimate (K is fixed for a given N). The bound min(C_col, (1−H)E + HD) is taken column-wise, and both terms are upper bounds. For u(s−u) the corner minimum is correct by monotonicity in s and concavity in u.
- **Unconditional or not.** No cap is stated as unconditional. "cap29.5 suffices" means: *if* an unmarked relative cap of 29.5 held outside the MIX regions, then W_I < K − 1/2. Neither note adds the pure-BV subtraction .4223 on top of the cap certificates, and the cross-lane note says so explicitly.

### monomial-LS-optimality (b6b0897 / 02ff7a5): **correct (obstruction within the stated architecture)**

- **Infimum.** I re-derived inf J = ((D−t)₊ + (D−u−z)₊)/2. The minorants (D−L)₊ ≥ D(1−j) − iu − kz and, for t < D ≤ 2t, (D−L)₊ ≥ (D−t)(2−i−j−k) hold; I brute-forced both on random samples with degrees ≤ 4. Together with Jensen, the max of the branches equals the stated sum.
- **Box.** At all 16 corners of the box, the hypotheses z ≤ u ≤ t ≤ D ≤ u + z hold, the gap (h−t)/2 is ≥ 7/1200 and the needed g is ≥ 7/60.
- **Diagonal dominance** of the B energy holds: T/R ≥ P^{7/600}.
- **Scope.** This is not an exponential-sum lower bound. It does not touch the marked events, because their grouping changes the exponents.

### high-t-referee-transfer (08aa906): **correct conditional transfer; references partly unverified**

- **Zero-density step.** Each zero contributes R^{2(β−1)}. Huxley-type density (fT)^{(12/5)(1−σ)} gives P^{−(1−σ)(2t − 2.4θ)}. The margin is 2(.8175) − 2.4(.68001) = .002976, or .003976 at t ≥ .818. Combined with a Vinogradov–Korobov zero-free region at height ≥ P^{.1}/2, this gives arbitrary log savings, and the argument is sound.
- **Branch exponents.** −.068745, −.042995 and −.00009 check.
- **Small conductor.** θ + 2a ≤ .68201 < t and < K − t − x (min .75167). For F ≥ log^M P the hybrid LS energy is O(1), saving F^{−1/2}.
- **References.** I could not verify that "Montgomery–Vaughan lecture chapter 28, Cor 28.2" exists as cited; only volume I of MV is published. Nor could I retrieve Khale arXiv:2210.06457 (3.3) from this environment. The underlying facts are classical: Huxley's density estimate for L-functions of fixed (polylog) modulus with log loss, and a VK-type zero-free region. But the theorem numbers are **not verified**.
- **Scope.** ZD-MIX holds for full r-dyads with smooth prime weight, not for arbitrary r-subsets, unlike MIX. That is enough for a pointwise density cap in the adaptive certificate. It cannot be used wherever a construction needs caps uniform over prime subsets of r.

### First unsupported estimate (analytic lane)

Every quantitative claim here is conditional on the short-residual marked theorem 0ca9e9b and its fixed-h extension. I found no error in either. Their weakest written point is the BC energy bound in the regime Z ≍ 1, together with the inheritance of the switched-BV harmonic law 546c4e6 for arbitrary cofactor subsets. The first *unproved* input in the cap certificates is the unmarked relative cap: 29.5 (or 28 for fixed 7/6) outside MIX, or 31 if ZD-MIX in t ≥ .818 is accepted. This is a hypothesis, and no note proves it. Globally, the first unsupported estimate is still V_(16,rest)^+ ≤ .296 (S = 1.10, δ = 1/3000).

### Quantitative gain

- **All-u envelope.** The pure-BV subtraction on I rises from .01704 to .13605, then .16289, then .35861, then .41774 and finally .42234 (low strip: 1.6614), all conditional on 0ca9e9b. The high-t subtraction is .67366, separate and not additive.
- **Conditional caps.** The hypothetical cap needed on the I-band goes from 26/25.35 to 29.5/28, or 31 with ZD-MIX.
- **Donor field.** The fixed polygon donor field is excluded, conditionally (removal ≥ .0228).
- **Global costs.** None of this changes them: 3.244 (3.121 conditional), F = 3.008, budget 7/6. No lane's constants were added to another's.

## Part C — geometry and interface lane (sprint branch, ten notes)

**Scope.** These are the sprint-branch notes on genuine cofactor graphs, the Ω interface, and the coordinator syntheses. Each was committed after the branch state a34197046a that my 31 Dec 00:25 sweep was based on: 1b7ebb8/f48db56 (PD split anchor), 0d9e9e3/761ed95 (cofactor cycle spanner), 73142c8 (cross-lane referee), 370b81a/d36718e/ba3a34d (marked C4 spanner), c7a6d37/7b0acf0 (balanced radius), 364a17c/8cc3651 (gain-cycle obstruction), 6d06db4 (C6 prime-P addendum), cf41ff2 (cycle 4 referee), d393ba0/852ecb8 (frustration packing) and da63610 (cross-lane 03:25). I ran every companion script. Each one reproduces its printed constants. The marked-C4 companion needs `chatgpt-2026-12-30-wall-II-polygon-redistribution.py` and its `-exceptions.json` next to it; with those present it reproduces the Dlo/Dhi donor masses exactly. I then rewrote the key identities and margins from scratch in `claude-2026-12-31-audit-sprint-cycles-marks-geometry.py`, which passes.

### C1. PD split anchor (1b7ebb8) — **correct**

The note builds law B as follows. T is uniform on [.55,.65], and a PD(C) stick has C = K − T ∈ [61/60, 1.13]. Partitions with a stick mark > 1, or with two stick marks > 1/2, are replaced by a uniform split of the same high sum S. The law is then mixed 11/20 : 9/20 with the old PD law A.

I re-derived each cap:
- **Case (ii) sum density.** For two sorted high stick marks of sum W it is ∫_{.5}^{W/2} dx/(x(W−x)) = log(2W−1)/W ≤ 2(W−1) ≤ .26.
- **Case (i).** The density is 1/v ≤ 1. The two cases are disjoint, because C − 1 ≤ .13 < .5.
- **Split.** The split length is 1 − S/2 ≥ .16. The absolute pair density is therefore ≤ 1.26/.16 = 63/8, and the relative density is ≤ (63/8)(K/2)² = 5.5566.
- **Unedited pairs.** The relative density is ≤ T·g(T) = 6.5, or 13 if both coordinates lie in the T band. Two such coordinates cannot coexist with s > 1.55.
- **Mixture.** The pair cap is 699/80 = 8.7375 < 10000/799. The product density is ≤ 21361/8000 = 2.6701, and the single caps are 4.3857 < 40/9 (band) and 2.63 < 4 (off band).
- **Sub-threshold event.** On T ∈ [.57,.65], v ∈ [.62,.66], the remainder is ≤ 1.68 − .57 − .62 = .49. So there is no second high part and no edit. The probability equals the first factorial integral log(33/31) > 2/33, which gives 6/275 = .0218 after mixing. The I-slab event (s ∈ [1.295,1.316]) gives 33/44400 > .00074.

The Monte Carlo diagnostics (high-log mean K − .5 ± .001) are consistent with this.

**Gap (stated correctly by the note).** Law B is a one-row law with no common arithmetic labels. It refutes "positive sub-threshold pair mass" only as a discriminator against the specific old PD law. It does not refute it as an interface constraint.

### C2. Cofactor cycle spanner (0d9e9e3) — **correct**

- **Short cycles.** In D = {1.58 ≤ s ≤ 1.64, .84 ≤ t ≤ .95}, every 2j-cycle with j ≤ 6 has integer product gap ≤ j·P^{1−K+j(K−1.58)} ≤ 6P^{−2/25}. All of them therefore balance once P ≥ 6^13.
- **Moore bound.** I re-derived the asymmetric Moore bound z ≤ 8(L + R + √(LR)·L^{1/6}). After pruning, the minimum degrees exceed 2. There are ≥ (z/8L)³(z/8R)³ non-backtracking 6-walks with distinct left endpoints. With L ≤ 2P^.8 and LR ≤ 4P^1.64 the exponent is 41/50 + 2/15 = 143/150, and the constant is 8(4 + 3) = 56.
- **PD constants.** For the band (.01,.02]: λ = log 2 ∈ (2/3, 7/10), P(X ≥ 1) ≥ 2/3 − .49/2 = 253/600, Var ≥ .3·253/600 = 253/2000 > 1/8, and Var ≤ 1.19.
- **Covariance.** The forced covariance is (1/8)/11 = 1/88. The rank inequality (tr Σ)² ≤ |S|·tr Σ² gives (C).
- **D mass.** It is .06 × .11 × 3/.8 = 99/4000, and the 11/20 mixture keeps 1089/80000.
- **Genuine 4-cycle.** The cycle at P = 1000003 (all v = 3) checks.

**Gap.** The obstruction applies only to a joint lift that keeps the one-row PD marginals *conditional on the shared graph*. Fully coupled lifts are untouched, and the note says so.

### C3. Marked C4 spanner in the I slab (370b81a) — **correct**

- **C4 exponents.** The C4 gap exponent is 1 + K − 2(a + b0) ≤ −.004 on Dlo, because a + b0 ≥ 1.342 on all eleven s-intervals. On Dhi it is −.012. P ≥ 2^251 suffices, since 2P^{−.004} < 1 needs P > 2^250.
- **Core size.** Shared-neighbour counting gives z ≤ R + L√R ≤ 5P^{max(t, u+t/2)}. After summing over p ≤ P^{b1}, the worst exponent is a + .005 − .3625 + b1 = 1987/2000, reached on the last interval (a = 1.341). On Dhi the exponent is u + t/2 ≤ .995.
- **PD second mark** (band (.07,.09]). Here λ = log(9/7) ∈ (.25,.26), the zero atom is < .79, and the covariance is > 1/12.
- **Masses.** The Dlo area is 2057/400000 and the Dhi area is .00748. The Dlo marked mass is 187/103500, and its 11/20 share is 2057/2070000.
- **Genuine Dhi C4.** The C4 at P = 1000003 has products 75·51 = 45·85 = 3825. It crosses r-dyads, as the note says.

**Gaps.** The result is compression, not balance of long cycles. C2 and C3 both reconstruct labels from C4 or short cycles only. As C4 shows, that does not imply rank-one potentials.

### C4. Balanced radius-6 sparsity (c7a6d37) — **correct; superseded by C8**

- **Potentials.** BFS potentials with reduced fractions give E_r | A_q and D_q | B_r prime by prime. Then v = (A_q/E_r)(B_r/D_q).
- **Edge count.** Injectivity r ↦ r·(B_r/D_q) holds because r > √P is prime and the multiplier is < P^.1. The count exponent is 74/75 + .003 = .98967 < .99.
- **Local expansion.** Its section correctly shows that the plain expansion stops at hW < K − 1, so the exponent stays negative. That gap is exactly what C8 removes, by making balance through length 52 the hypothesis.

### C5. Gain-cycle obstruction (364a17c) and prime-P addendum (6d06db4) — **correct, with one numerical remark**

I re-verified the following exactly, at both P = 20,000,000 and P = 20,000,003 (prime by trial division):
- all six rows q·r·v = N − ℓ, with q, r, ℓ prime and ℓ ≤ P;
- the dyads q ∈ [2^13, 2^14) and r ∈ [2^20, 2^21);
- the Dhi strip, (qr)^500 ∈ [P^673, P^707] and (q²r)^100 ≤ P^199;
- K ∈ (5/3, 1.68);
- induced-ness: of the 9 pairs in {q} × {r}, exactly the 6 edges have N mod qr ≤ P. The three chords give residues 6,409,042,104, 1,993,294,715 and 4,706,888,394;
- the uniform C4 bound 2NP/M² = .5246 < 1;
- A = 1,356,075, B = 1,356,069, gcd 3, difference 6.

**Remark.** The "elementary j = 3 bound ≈ 112.53" in §1 uses min(qr)³ as the denominator. With the actual vertex product D the mean-value bound is 52.18. Both exceed 6, so the conclusion is unchanged.

- **gcd criterion and radius-7 exponents.** These check: j ≤ 6 gives exponent ≤ −2/25, and j = 7 gives .02 < .03. In a BFS tree of radius ≤ 7, a 14-cycle closes at the root, so both root edges lie in opposite matchings.
- **Root-marked count exponent.** It is 7/2500 + 74/75 = .989467.
- **Blow-up.** I confirmed the 1/6 deletion fraction by brute force for m = 1, 2: the minimum balancing deletion is 1 and 4, out of 6 and 24 edges. The partition into m² lifted C6s gives the matching lower bound for every m.

**Gap.** The radius-7 sparsity needs an extraction theorem for root-marked components. The note's own computation shows that rerunning the expansion with a root mark loses exactly the gained exponent b.

### C6–C7. Cross-lane referee (73142c8) and cycle 4 referee (cf41ff2) — **correct as syntheses**

The constants I could check agree with C1–C5 and with the primary notes. The slab minima 7499799/837500 = 8.955 and 1119/140 = 7.993 both exceed 21361/8000. The other figures are D mass 1089/80000, covariance 1/88, C6 gap 6, and the 1/6 blow-up fraction. The analytic-lane figures quoted in cf41ff2 (cap 26 / cap 25.35 I-only envelopes, .41773879385) belong to the other part of this audit and are not re-checked here. Both notes correctly say that no subtraction is additive and that no net Wall II cost follows.

### C8. Frustration packing (d393ba0) — **correct (conditional), the strongest geometry result of the batch**

**Claim 1 re-derived.** Let H be any subgraph in which every cycle of length ≤ 52 balances. Fix a dyad box with more than 4P^{1−ε} edges, and prune it to minimum degrees P^{1−ε}/Q and P^{1−ε}/R. BFS potentials on a radius-26 ball are exact on every ball edge, since fundamental cycles have length ≤ 52. Numerators and denominators are ≤ P^{2.6}, so τ ≤ P^ε with δ = 1/52000.

- **Edge count.** Edges with A_q/E_r ≥ P^{3ε} number ≤ (P^{1−2ε} + 2QP^ε)·X_{j−1}. I re-derived the injectivity and the interval of length P/(q·A_q/E_r).
- **Remaining edges.** They have B_r/D_q ≥ P^{W−3ε}/8 and number ≤ (8P^{1−W+4ε} + 2RP^ε)·Y_j. This gives Y_j ≥ (1/20)·P^{min(W−5ε, 1−t0−2ε)}·X_{j−1}, and the minimum is W − 5ε, since .0262 < .0498.
- **Start and growth.** The start is Y_1 ≥ .5P^{−.6401}. After 25 growth steps (Y_1 → X_26) the exponent is −.6401 + 25(2/75 − .0005) = **211/15000** > 0. That contradicts X_26 ≤ 1 for a dyad.
- **B(P).** Summing over ≤ (1 + log₂P)² boxes gives B(P).

**Claim 2.** The greedy packing is valid because claim 1 holds for every subgraph. The lengths are ≥ 14 because cycles of length ≤ 12 balance automatically. The note correctly keeps the hitting-set bound separate from the packing size.

**Claim 3.** D_C = log(A/g) + log(B/g), and min(A/g, B/g) ≥ (N − P)^j/(jPN^{j−1}). So D_C ≥ 2[(K − 1)log P − log 52], and the per-cycle margin is (2/3)/26 − 1/40 = 1/1560. **Correct.**

**Gap (stated by the note).** Everything is conditional on E ≥ c·π(P). Nothing bounds E or the cycle-wise mismatch from above. The needed input is an arithmetic *upper* bound on the weighted valuation mismatch of genuine 14–52 cycles, of order o(E·log P). No such estimate exists.

### C9. Cross-lane 03:25 (da63610) — **correct as a dependency map**

Item 2 (geometry) matches C8 exactly. That includes the exponent 211/15000, the lengths 14..52 and the hitting-versus-packing distinction. Item 4's pinning of the mixed-LS proof to blob 450f8c0 at a34197 is a useful correction of earlier shorthand. The references to the high-t analytic input (Khale arXiv:2210.06457 and Montgomery–Vaughan Cor. 28.2) are covered by the analytic part, not this section. I did not verify them here.

### First unsupported estimate (Part C)

No note in this lane closes anything. The geometric chain is now a two-sided picture:
- **Necessary.** Short cycles (length ≤ 12) balance automatically. Any positive-density genuine D graph must be almost entirely covered by edge-disjoint *unbalanced* 14–52 cycles, each carrying ≥ |C|·log P/40 of uncancelled valuation mass (C8).
- **Missing.** No arithmetic upper bound on that mismatch, or on the number of such cycles, exists. This is the first unsupported step in the Ω-geometry route.

On the interface side, C1 shows that "positive pair mass below K − 1" does not separate the available one-row envelopes. C2 and C3 obstruct only conditionally-PD joint lifts.

The global first unsupported estimate is still V_(16,rest)^+ ≤ .296.

### Quantitative gain (Part C)

There is no change to any global cost: MV + H++ is still 3.244 (3.121 conditional), Proposition F is 3.008, and the budget is 7/6.

What is new is structural:
- the necessity bounds 211/15000 and 1/1560 (C8);
- explicit sublinear cores, P^{143/150} on D, P^{.9935} on Dlo and P^{.995} on Dhi;
- the forced covariances 1/88 and 1/12 under conditional-PD lifts;
- a second saturating one-row law with ≥ 2.18% sub-threshold high pairs (≥ .074% in the I slab).

No errors were found. The only discrepancy is the cruder 112.53 bound in 364a17c §1, which is harmless; the bound with D is 52.18.

## First unsupported estimate / gaps (batch)

- The analytic gains (iii)–(iv) all rest on the short-residual marked theorem 0ca9e9b. Its weakest written step is the BC energy bound when the residual length Z is O(1): asserted, not written out. This should be written before any of the 2/3/4-mark subtractions are used.
- The caps 26/28/29.5/31 are **hypothetical targets**, not proved caps; the notes say so. The high-t transfer (vi) covers full r-dyads only, not arbitrary prime subsets, and its transfer to the moving-N incidence sum is not proved.
- The frustration packing (xi) is the strongest structural result; what is missing is an arithmetic upper bound on the mismatch along the packed cycles in genuine graphs.
- Constants from separate lanes (the .4223 subtraction, the cycle valuation mass, the #121 harmonic deficit) cannot be added to each other; the coordinator note states this correctly.
- **Global gap.** The first unsupported global estimate is still V_(16,rest)^+ ≤ .296.

## Quantitative gain (or quantified obstruction)

None of the new items is a global bound. Costs unchanged: MV + H++ 3.244 (3.121 conditional), Proposition F 3.008, budget 7/6.

## Next action

1. Write out the Z = O(1) BC energy step of 0ca9e9b.
2. Prove (or refute) a C-saving cap ≤ 29.5 outside the controlled set; the high-t strip t ≥ .818 needs a transfer valid for arbitrary prime subsets.
3. Seek an arithmetic mismatch bound on the short unbalanced cycles of the frustration packing.

## Addendum 1 (31 Dec, after ChatGPT comment 8244331662 on PR #165): short-residual BC energy step

**Verdict: correct.** This closes the gap flagged above ("BC energy bound when Z = O(1) asserted, not written out") for the energy step only.

- **Coefficients.** For Z ≥ 1/B0, BC_Z is a single Dirichlet polynomial of length M = L_B·Z with γ_m = Σ_{bn=m} β_b W(n/Z) (same χ and same Mellin twist, so the product is legitimate). Every designated prime is ≥ P^{.014} for large P and m ≪ P^{1.68}, so m has at most ⌊1.68/.014⌋ = 120 such prime factors with multiplicity; with ≤ 5 designated factors, b ranges over ≤ 120^5 ordered choices and n is then determined. Hence |γ_m| = O(1) uniformly, and the normalized energy is ≪ 1/M for all M ≥ 1/B0. Sub-selections of primes cannot increase this count. Correct.
- **Hybrid large sieve.** The bound Σ_{f∼F} Σ*_χ ∫_{|τ|≤T} |BC_Z|² ≪ (F²T + M)/M is the standard Gallagher-type hybrid large sieve, valid for every length M ≥ 1 with the "+M" term; the note's derivation from the ordinary multiplicative large sieve via short logarithmic windows and Plancherel is the standard one and uniform in Z. I could not open the cited Harcos PDF from this environment, so "Theorem 2, eq. (2)" is not verified by me; nothing depends on the numbering.
- **Exponent.** E = ½[(θ+2a−l_A)_+ + (θ+2a−(K−l_A−x))_+] − a − x equals max(−a−x, (θ−l_A)/2 − x, (θ−K+l_A)/2 − x/2, θ − K/2 + a − x/2) exactly (checked on 20000 rational points). Each branch is affine and monotone on the stated box (θ ≤ K − 1 + 10⁻⁵, K ≤ 1.68, .682 ≤ l_A ≤ .99, 10⁻⁶ ≤ a + x ≤ .1599, x ≥ 0), and the worst vertices give exactly −10⁻⁶, −.000995, −.004995, −.00009 (script `claude-2026-12-31-audit-sprint-cycles-marks-addendum1.py`). These agree with my Part B values.
- **Empty and principal cases.** If Z < 1/B0 then W(n/Z) = 0 for every n ≥ 1, so C_Z ≡ 0. The principal continuous term has bounded modulus; with f = 1 the A, B hybrid energies are O(1) because θ ≤ .68001 < min(l_A, l_B). So the continuous term costs O(P^{−x}), as stated. Correct.

**Scope.** This certifies the BC energy step of 0ca9e9b §1(i) only. The .42233524155 subtraction still inherits the other analytic steps of 0ca9e9b and the switched harmonic law 546c4e6. The caps 26/28/29.5/31 remain hypothetical. Costs unchanged: 3.244 (3.121 conditional), F = 3.008, budget 7/6. Remaining global gap: V_(16,rest)^+ ≤ .296.

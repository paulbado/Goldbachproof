# Audit: PR #121 c436003..b74d11f — Xi–Zheng angular cap, factorable six-deficit budget, forced high singletons, GM short-window means, marked/prefix/monochromatic cycles, growing-template obstruction, polylog prime grids

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (20:00 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-prime-denominator-moment-20261226` (PR #121) head b74d11f. Range audited: the 21 commits 05266bd..b74d11f after c436003. The previous audit (up to c436003) is `claude-2026-12-31-audit-121-short-frontiers-effective-switch.md` on branch `claude/audit-121-short-frontiers-effective-switch-2026-12-31`.
- **Task ID:** issue #1 / Wall II (Mur II) / Lemma Ω — audit of every #121 commit in c436003..b74d11f.
- **Status:** audited. Verdict: **correct, with fixes (wording and dependency labelling).** All the arithmetic is right. Every certified constant reproduces, the 7200 Xi–Zheng cells re-certify under interval arithmetic, and both toy objects are genuine. I found no numerical, sign or logic error that invalidates a claim. One constant is misstated without consequence (arith16 §4). Two status claims are too strong: "constant templates are excluded" (a8d9020), and "audited F" (58821bd and its descendants). All results are necessary frontiers under narrow-b saturation, window averages, or unconditional counter-obstructions to *generic* caps. **No cost change.**
- **Assumptions:** the same as the notes. These are classical BV (maximal residue), Brun–Titchmarsh, Mertens and PNT, plus the inherited switched cofactor sieve 684e5e0 / harmonic insertion 37d1b13 (sketch level, as in earlier audits), H⁺⁺ and the d064488 no-atom endpoint. Notes 58821bd, 185e49e, 3a45182 (saturation part) and 6608ceb additionally use **Proposition F**, `research/proposals/claude-2026-12-16-factorable-dispersion.md`. F is a proposal ("derivation complete … final cross-check before the PI decides on integration"), not a proved record. Its high-tail re-derivation `omega-factorable-uniform-20261231.md` is on the sprint branch, and I did not audit it here. Further inputs: Xi–Zheng I/II (05266bd, 9b310e0, 58821bd) and Iwaniec 1982 Thm 6 (4f0a3a2, dc9c6b7, 8ea059b, 243a8f8). The Iwaniec theorem is only secondary-corroborated, as in the previous audit. 3a45182 and 6608ceb use Guth–Maynard Cor. 1.4. See References for what I could and could not verify.
- **Dependencies:** the 13 notes, 9 verifiers and 2 coverage notes in the range, and my checks:
  - `claude-2026-12-31-audit-121-xizheng-singletons-cycles-check1.py`. It re-derives the Xi–Zheng coefficients symbolically from the quoted D-levels and computes U_X by quadrature and by my own partial fractions. It re-certifies **all 7200 cells** of 05266bd with mpmath interval arithmetic (120 bits), using my own envelope integration. It also covers the triple cap, the narrow cohort, the layer-cake sum, and a float re-optimisation at K = 1.67.
  - `…-check2.py`. Every scalar constant of 58821bd, 185e49e, 3a45182, 6608ceb, 4f0a3a2, dc9c6b7, a8d9020, 13b1601, 8ea059b, 243a8f8 and the coverage notes. It uses 40-digit quadrature of the raw densities, regularised incomplete gamma, my own Dickman ρ(3) and my own root finding.
  - `…-check3.py`. Independent verification of both toy objects (the 4-cycle and the 2×3 prime grid). Also: stick-breaking/PD(1) Monte Carlo; adversarial exact-rational row tests (185e49e mark charging, Xi–Zheng row price); KST on 600 maximal K_{r,s}-free graphs; the smooth split lemma at P = 10⁸; and unique (q,r,d) tuples on actual rows at P = 10007.
  - All three run with `python3` from any directory and exit 0 (ALL PASS). Running times are about 10 s, 0.2 s and 17 s.

## Summary of verdicts

| commits | note | verdict | status / scope |
|---|---|---|---|
| 05266bd, 9b310e0 | sieve-xizheng-shared-frontier | correct; sources unverified | necessary frontier (saturation + H⁺⁺ + switch + Xi–Zheng); c < .211 unconditional modulo Xi–Zheng |
| 4f0a3a2 | arith16-cycle-frontier | correct with one constant fix | necessary (narrow-b saturation); §4 unconditional generic obstruction |
| dc9c6b7, 1103222 | arith17-prefix-cycle-templates | correct | necessary (narrow-b saturation) |
| a8d9020 | arith17-nonconstant-templates | correct; title/statement overclaims | excludes templates with an entry ≤ P^{4·10⁻²²} (all bounded templates), **not** constant growing templates |
| 13b1601, 963e09f | arith18-growing-template-obstruction | correct; toy verified | unconditional (PNT only); existence of one height |
| 8ea059b | arith18-monochromatic-saturated-cycles | correct | necessary (narrow-b saturation) |
| 243a8f8, b74d11f | arith19-polylog-prime-grids | correct; toy verified | necessary (narrow-b saturation) |
| 58821bd, a7efa15 | sieve-factorable-joint-deficits | correct **conditional on Proposition F** | the gain over .306/1.67/.001853 is entirely F |
| 280cb06, 185e49e | sieve-marked-singleton-frontier | correct, conditional on F | necessary; block mean unconditional |
| b3f9b15, 3a45182 | sieve19-short-window-singletons | correct; GM form unverified | window means unconditional (GM); saturation fraction < .088 conditional on F |
| 24c1924, 6608ceb | sieve19-weighted-singleton-hinge | correct; **F is not actually needed** | fraction < .084 needs only saturation + b ≤ .31 + multi-row bathtub + GM |
| 8a270d1, a74edae | coverage 16 / 17 | arithmetic consistent | — |

---

## 1. sieve-xizheng-shared-frontier (05266bd verifier, 9b310e0 note)

### Statement
- Replace Iwaniec's 8/(6−7t) on [1/2, 4/7) by seven Xi–Zheng bands, from I §6.4 and II §3.4 (ν = 8). The resulting U_X(a) feeds the shared-cofactor row price of 6ef345d.
- Under saturation, uniformly for K ∈ [5/3, 1.67], the frontier is liminf h_κ > .0774 … .0007 and Y_κ > .1259 … .0014 for κ = .001 … .044.
- The layer-cake excess is E[1_{j=2}(s−K+½)₊] > .0018247.
- Without saturation, c < .211.
- Narrow branch: > .0569 deep exact doubles.

### Checks (check1, check3)
- **Coefficients.** From the quoted pairs, δ = 1 − t + min(pair) and C = 2/δ reproduce all six coefficients exactly (sympy).
  - The switch points are 12/23, 8/15 and 6/11.
  - The coefficients are continuous at the switches, and also at the regime borders 32/61 and 7/13. So the η = 10⁻⁵ gaps are conservative only.
  - II: x^{23/15} q^{−217/120} gives 240/(184−217t), which meets 8/(5−5t) at 34/67.
  - The last coefficient meets Iwaniec at 4/7 (both equal 4).
  - Domination of 8/(6−7t) holds on every band (exact endpoint test).
- **U_X.** The closed form and the quadrature agree to 1e−12. U_X(.59413) = .0290026 < U_I = .0293563.
- **Cells.** **All 7200 cells re-certify rigorously** (interval minima, e.g. .07769711 / .12614381 at κ = .001 and .00097179 / .00161447 at κ = .044). These are identical to the verifier's minima. The support of G is ≤ .0555 < .08.
- **Optimum.** My float optimum at K = 1.67 lies above every claim. For example, at κ = .044 it is .000988 (count) and .001641 (mass).
- **Triple cap.** c_max(1.67) = .210470 < .211, and a = .59413 is optimal on my grid.
- **Narrow cohort.** .05699464.
- **Layer cake.** The listed constants sum to exactly 18247/10⁷. The tail-probability argument is valid: h_u is decreasing, and the liminf of a sum is at least the sum of the liminfs.
- **Row price.** I re-derived s ≤ z + βA_a + T_z + μX + 1_{j≥2}G(w) by cases (j ≤ 1; j = 2, s ≤ s₀; j = 3; short doubles, count and mass). It held with 0 violations on 108,463 adversarial exact-rational rows.
- **Verifier run.** 212,760 row checks; output identical to the note.

### Gaps / fixes
- **First unsupported estimate:** none inside the note. The proof transfer rests entirely on the Xi–Zheng statements, which I could not verify (References).
- **Wording.** "Strictly smaller than the preceding Iwaniec U_I once a is above the first band" understates the gain. The II coefficient already beats Iwaniec at t = 1/2 (3.17881 < 3.2), so the improvement holds for every a > 1/2.
- **Wording.** "Author manuscripts audited" is the author lane's own reading. It is not an independent audit.

## 2. arith16-cycle-frontier (4f0a3a2)

### Statement
- Under narrow-b saturation (b ≤ .31), a fraction > .070, .058, .044, .026, .009 of rows are marked exact doubles covered by edge-disjoint balanced cycles of length ≤ 12, 14, 16, 18, 20.
- For length 20 there is a generic counter-obstruction (> .0128).

### Checks (check2)
- **Iwaniec triple caps.** c_max(5/3) = .208367 < .2085 and c_max(1.67) = .212645 < .213.
- **Affine c-envelope.** I re-derived it. It needs c_max(1.67) ≤ slope·(3a−5/3), which holds.
- **Dickman.** ρ(3) = .048608388 < .049, and ρ(k) ≤ ρ(k−1)/k follows from the delay equation and monotonicity (confirmed by Monte Carlo).
- **Cohort lower bounds.** .07024500 / .05830165 / .04506851 / .02686542 / .00972479.
  - Monotonicity: d/db < 0 and d/dK > 0.
  - Balance margins K₀ − 1 − j(1−1/k)W: .004267 / .005867 / .006667 / .006667 / .006667.
  - Moore exponents: .985667 / .954286 / .946250 / .927778 / .923450.
- **Girth/Moore lemma.** I re-derived it. For j even, e ≤ 4√(AB)A^{1/j}; for j odd, e ≤ 4(AB)^{(j+1)/(2j)}. The pruning removes < e edges.
- **§4 generic construction.** There are 504 cells, and the exact rational sum × .66 is .012820 > .0128. The w-range is [.00167, .0967] ⊂ [.0004, .099], and the mark p > √v is unique.

### Gaps / fixes
- **Constant fix (§4 and its code).** p ranges over [(X/qr)^{.51}, (X/qr)^{.99}], so Σ1/p → log(.99/.51) = log(33/17) = **.66329**, not log(199/101) = .67818. The conclusion > .66 still holds. With the exact cell weights log((i+1)/i) the generic lower bound is .012965.
- **What §4 refutes.** It refutes only an *unconditional* pointwise cap < .009 at length 20. The note says so.
- **Inherited loci.** "§3 Thms 5–6, p.105" for Iwaniec is unverified (see the previous audit).

## 3. arith17-prefix-cycle-templates (dc9c6b7, 1103222) and arith17-nonconstant-templates (a8d9020)

### Statement
- With the top-r prime prefix (r = 6, 8, 10, 12; λ = .2 … .025), the covered fractions are > .0708 / .0733 / .0744 / .0748.
- One ordered residual template recurs on ≥ P^{1−6λW−o(1)} cycles; for r = 12 the exponent is .97795.
- a8d9020 adds the requirement d > P^{4·10⁻²²}.

### Checks
- **Gamma tail.** I checked F_r(λ) = P(∏U_i ≥ λ) against mpmath's regularised incomplete gamma (agreement to 1e−30) and by Monte Carlo. The top-r residual is ≤ the first-r stick residual (MC).
- **Covers.** .07087980 / .07338208 / .07443479 / .07487447.
- **Template count.** Σ_{h ≤ P^{jα}} τ_j(h)² = P^{6α+o(1)}, so pigeonhole gives the stated exponent.
- **a8d9020 loss.** (Σ_{i≤13} 2^i)·10⁻⁹·mass = 1.1380e−5 ≤ 1.138688e−5 < min slack 3.479e−5. The stick argument is right: if the first r+1 pieces all exceed δ, then the residual exceeds δ, and E G_i^{−1/2} = 2^i.

### Gaps / fixes
- **a8d9020 overclaim.** "All four cohort masses … hold while requiring every retained residual d > P^{4·10⁻²²}. In particular constant templates including d=1 are excluded" should say: templates with an entry ≤ P^{4·10⁻²²}, in particular every **bounded** (P-independent) template, are excluded.
  - **Equal-entry templates with growing d are not excluded.** 13b1601 itself shows that they occur generically with multiplicity P^{.999−o(1)}.
  - The 17 UTC coverage note already uses the correct word "bounded".
- **First unsupported estimate** (named by the notes): a saturation-conditioned upper bound on the multiplicity of one growing template.

## 4. arith18-growing-template-obstruction (13b1601, 963e09f) and arith18-monochromatic (8ea059b)

### Statement
- **13b1601 (unconditional, PNT only).** For any fixed 4·10⁻²² < β ≤ .001, some even N ∈ [P^{5/3}, 2P^{5/3}] carries ≥ c₀P^{1−β}/(480 log²P) edge-disjoint balanced cycles in the r = 12 graph, all with the same prime residual d ∈ (P^β, 2P^β].
- **8ea059b (narrow-b saturation, T = .995).** A fraction > .0734 is covered by monochromatic cycles, and some (length, d) recurs ≥ P^{.996325−o(1)} times.

### Checks
- **13b1601 construction.**
  - The last-prime exponent lies in [.004857, .006167], so every z_i and s exceeds d and the residual is exactly d.
  - w ∈ [.06647, .06667] and d ≤ v^{.025}.
  - Mertens constants: log(.7801/.78) = 1.28e−4 > 1/20000 and log(.00551/.0055) = 1.82e−3 > 1/1200.
  - Ordering multiplicity ≤ 12!, giving c₀ as stated.
  - Averaging over ≤ X heights gives e ≥ c₀P^{1−β}/(4 log²P).
  - Leftover exponent .97449 < 1 − β; lengths: e/120.
- **Toy 4-cycle.** Verified independently: P = 1000003, N = 10017257300 even, K = 1.66679, four distinct prime labels, residual 3 on every edge, n₁n₃ = n₂n₄. It is only an arithmetic toy (no marks), as stated.
- **8ea059b.**
  - Cover .073434351930.
  - Per-d graphs: small-edge exponent .998675 and large-edge exponent .988254 (using Σ_{d≤P^α} d^{−1/2} ≤ 2P^{α/2}).
  - Recurrence exponent .996325 < .999, so it is consistent with 13b1601. There is no refutation either way, as the note says.

### Gaps
- None inside either note.
- 13b1601 proves existence at one height, by averaging. It is not a density statement and not a saturated height. The note says so.

## 5. arith19-polylog-prime-grids (243a8f8, b74d11f)

### Statement
Under narrow-b saturation, with all 12 marks > P^{4·10⁻²²}:
- Fractions > .0734 / .028 / .010 (T = .995 / .95 / .945) are covered by edge-disjoint monochromatic grids K_{r,s} with polylog cluster diameters. The grids can grow up to r = s = ⌊L^{1/3}⌋.
- One affine (d, right cluster, left offsets) pattern recurs ≥ P^{1−T−α−o(1)} times.

### Checks
- **Covers.** .0734286611 / .0280196615 / .0109037760, including the extra "all 12 marks > δ" loss mass·2¹³·10⁻⁹.
- **Bin geometry.** The left span is ≤ U + NB₀/(dR²) ≤ 2U because (K+W)/2 < 1. Distinct left vertices within the window have distinct q (difference < √P).
- **KST.** I re-derived Σ C(deg,s) ≤ (r−1)C(B',s) ⇒ e ≤ 2sA + 2(r−1)^{1/s}B'A^{1−1/s}. It passes on 600 maximal K_{r,s}-free graphs.
- **Leftover sums.** Fixed r,s: O(sPL/B₀ + (r−1)^{1/s}PL^{1/s}/A₀^{1/s}) = o(P/L). Growing case: O(PL^{−5/3} + P/L²).
- **Admissibility.** gcd(N, d∏q′_j) = 1, the forms are non-proportional, and |H_p| + |V_p| ≤ p are all correct.
- **Toy 2×3 grid.** Verified independently: K = 1.66955, six distinct primes ≤ 10⁶, exactly two high primes in every N − ℓ, and admissibility holds at every p < 60.

### Gaps
- None inside the note.
- The rough-number count needs only a standard upper-bound sieve. The cited Tao–Teräväinen Lemma 5.1 is unverified but not load-bearing.
- The recurrence exponent at T = .995 is tiny (.001325), as the note's own table shows.

## 6. sieve-factorable-joint-deficits (58821bd, a7efa15)

### Statement
Using the F density 12/(t(6−K−3t)) on [.92, 1], a six-deficit budget gives the following.
- b > .308 for every saturated limit.
- On the narrow branch: K < 1.6687 and the deficit sum < .001333.
- Exact doubles > .0770; dominant-mark sector > .0711; Z < .001449; Pr(j=1, t ≤ .9) < .06665.
- Singleton tables: > .4553 on [.94, 1], and so on.
- A smooth split v = de holds on the singleton sector.

### Checks (check2)
- **Six-deficit identity.** I re-derived the identity (singleton and multi expansions). It is exact in the limit, and the six deficits are charged once each.
- **Closed form.** G_F matches quadrature.
- **Δ_F values.** Δ_F(5/3, .31) = .001332132 < .001333 (margin 8.7e−7), Δ_F(5/3, .308) = −1.72e−5 and Δ_F(1.6687, .31) = −3.05e−5. My thresholds are b* = .308025 and K* = 1.668654. max ∂_K G_F = .0199 < .025.
- **Xi triple caps at a = .5923.** .206148 < .2062 and .208809 < .2090.
- **Other constants.**
  - Q_D = .07704842 (with true constants .077117).
  - Mark sector .07115984.
  - Six singleton intervals reproduce, e.g. [.94, 1]: reference .52202231 and forced .45537231.
- **Split lemma.** Checked on 3000 random √P-smooth v at P = 10⁸.

### Gaps / fixes
- **Dependency mislabelled.** The note calls F "the prior audited F proof" and cites main 1189a8b. On main, F is a *proposal* awaiting the final cross-check and the PI's integration decision (the proposed cost 3.008 is not a proved record). The high-tail recalculation it relies on is a ChatGPT sprint-branch note that the audit lane has not audited.
- **The whole gain is F.** With H⁺⁺ in place of F, the same budget at z = .92 gives back .001853 (check2). So every upgrade (.306 → .308, 1.67 → 1.6687, .001853 → .001333, .0569 → .0770) and the singleton tables are **conditional on F**.
- **Required change.** The status line should say "conditional on Proposition F (proposal)".
- **First unsupported estimate:** F itself (inherited), then the named same-row cap below .4553.

## 7. sieve-marked-singleton-frontier (280cb06, 185e49e)

### Statement
- On narrow-b saturated sequences, liminf X > .0616 for rows N − ℓ = qrd with q > P^{.932}, P^{.38035} < r ≤ √P and d < r.
- Without saturation, the mean over blocks of length ≫ P^{1.5}/L² is .019261686.

### Checks
- **Geometry.** T − z = z − K₁ + 2a = .012.
- **Mark-charging inequalities.** I re-derived them per row class (j ≥ 2: (w−u)₊/g; j = 0: z/g ≥ K₁/a; j = 1, t ≤ T: 1 + (z−t)₊/g; j = 1, t > T: at most one mark). They held with 0 violations on 103,389 adversarial exact rows.
- **Constants.** F(5/3, .932) = .58926380, λ = .27351622, X > .06169668 (with the true Δ_F: .061769). c_M = .0192616860, and Markov gives .31269 < .313.
- **Unique tuple.** Verified on 394 actual rows at P = 10007.
- **Exact congruence mean.** Re-derived (one class mod 2qr).

### Gaps
- Conditional on F, as the note says: "any unresolved hypothesis in inherited F remains a dependency". Good.
- (My computation only, not certified.) With H⁺⁺ the same argument gives about .032, but the geometry would need re-tuning since then only K < 1.67 is available.

## 8. sieve19-short-window-singletons (b3f9b15, 3a45182) and sieve19-weighted-singleton-hinge (24c1924, 6608ceb)

### Statement
- **Unconditional (from GM).** For every window of length ≥ P^ρ (ρ > 2/15), mean X_M = c_M + O(log L/L) and mean X_S = mean C_S(K(N)) + O(log L/L). Also mean W = mean C_w(K(N)) + O(log L/L).
- **Conditional.** The fraction of narrow-b saturating heights in every window is < .088 (3a45182) and < .084 (6608ceb).

### Checks
- **Structure.** I re-derived the denominator compression (uniqueness of q since 2T > 1.68), the thickening/sandwich argument, and the denominator-spacing count of bad M. I also re-derived the smooth count S(x) = (x/2)(1 − log(2 log_P x)) + O(x/L) (at most one prime factor > √P since x < P^{.76}), the Stieltjes integration, and the label reversal.
- **GM ranges.** h₀ ≥ P^{.252} (P^{.24} for the hinge), which exceeds Q^{2/15+.05}.
- **Constants.**
  - C_S(5/3) = .027869273 < .0279, and C_S is decreasing in K.
  - X_S lower bound .31836645.
  - C_w(5/3) = .002213228 < .002225.
  - Ratios .08765 < .088 and .08316 < .084.
- **Uniformity-extraction argument** (B_P with δ(P) → 0): valid.

### Gaps / fixes
- **Guth–Maynard input.** The exceptional-set size exp(−c(log X)^{1/4}) is unverified. I checked that it is not load-bearing. The argument loses a factor of about L⁵ (η⁻¹ = L², O(L³) bins) against the needed o(P/L²), so any almost-all statement with exceptional proportion O_A((log X)^{−A}) suffices.
- **Positive audit finding (6608ceb).** G_F − Δ_F ≡ K − ½ − z(1−b) − (K−u)b − M(u), which does not depend on the top-hinge cap. So W ≥ .026615 − o(1) follows from saturation, b ≤ .31 and the multi-row bathtub alone, with **no F and no H⁺⁺** (check2). The ".084 in every window" conclusion therefore needs only those inputs plus GM, and is stronger than the note's own status line says. By contrast, the .088 of 3a45182 (via X_S > .3183) does need F.
- **Scope.** These are window-average (almost-all-height) statements. They say nothing about an isolated saturating height. The notes say so.

## 9. Coverage notes (8a270d1, a74edae)
- **Arithmetic.** .5140 − 1299/3293 = .119527 > .1195 and .5968 − 1299/3293 = .202327 > .2023, with 1 − 1994/3293 = 1299/3293.
- **Out of scope.** The sources behind .5140, 1994/3293 and .5968 are sprint/other-range notes, not audited here.
- **Consistency.** The summaries match the notes; note 17 correctly says "bounded templates".

---

## References

| reference as cited | used for | status |
|---|---|---|
| Xi–Zheng, *On the Brun–Titchmarsh theorem. I*, arXiv:2404.01003v3, (1.3), Thm 1.2, Prop. 4.1 (4.10), §6.4 (6.13)–(6.17), Remark 5; TAMS DOI 10.1090/tran/9727 | the seven-band cap | **Unverified.** The paper and its individual-modulus, all-residue form were secondary-corroborated in the previous audit, but not the §6.4 regime minima, the equation numbers or the TAMS publication data. The algebra from the quoted D-levels to C(t) is verified. |
| Xi–Zheng, *On the Brun–Titchmarsh theorem. II*, arXiv:2504.12692v2, Prop. 2.1 (2.3), §3.4 (ν = 8); IMRN 2025 rnaf337 | 240/(184−217t) on [1/2, 34/67) | **Unverified** (existence, level D = x^{23/15−2ε}q^{−217/120}, journal data). |
| Iwaniec, JMSJ 34 (1982) 95–123, Thm 6 | 8/(6−7t) | Secondary-corroborated (previous audit); page and locus "§3 Thms 5–6, p.105" unverified. |
| Iwaniec, Acta Arith. 37 (1980) 307–320, Thm 1, Lemma 1 | inside Proposition F | Paper real; statement not re-verified here (F's own A1 flag remains). |
| Guth–Maynard, *New large value estimates for Dirichlet polynomials*, arXiv:2405.20552, Cor. 1.4, §13.2; "Ann. Math. 203 (2026) 623–675" | primes in almost all intervals of length X^{2/15+ε} | The result is well known. The **exceptional-set form exp(−c(log X)^{1/4}) and the journal volume/pages are unverified**; a log-power saving suffices. |
| Bharadwaj–Rodgers, arXiv:2402.11884v4, §1.1, Eq. (7) | PD(1) factorial densities | **Unverified.** Not load-bearing: the PD(1) correlation 1/(x₁⋯x_k)·1_{Σ<1} is standard, and I confirmed the stick-breaking facts by Monte Carlo. |
| Tao–Teräväinen, JEMS 27 (2025), Lemma 5.1, pp. 1338–39 | upper bound for rough integers in intervals | **Unverified.** Replaceable by any standard upper-bound sieve. |
| A. Selberg, Annals of Math. 50 (1949) 305–313 | PNT | Real (standard). |
| Kővári–Sós–Turán, Colloq. Math. 3 (1954) 50–57 | K_{r,s} counting | Real (standard); the bound used is re-derived and tested. |
| Vaughan, BV notes §1 (1)–(4), Thm 1 | BV with maximal residue | Confirmed in earlier audits; not reopened. |

## Cost impact
- **The numbers are unchanged.** None of these 21 commits changes ∫_{1/2}^{1} C(t) dt, and none claims to. The proved figure is 3.24 (MV + H⁺⁺), the conditional figure 3.121 (#150), and the proposed figure 3.008 (Proposition F). Closing still needs < 7/6 at K = 5/3.
- **Proposition F is still a proposal.** The notes that use F do not promote it to proved.
- **Nature of the results.** Every result is one of three kinds:
  - a necessary frontier on (narrow-b) saturated sequences;
  - a window/block average;
  - an unconditional obstruction to a *generic* cap (arith16 §4, 13b1601).
- **No contradiction.** No result gives a contradiction with saturation.
- **Not proved.** Wall II, Lemma Ω and Goldbach are not proved.

## Table of reproduced constants (note → mine)

| quantity | note | mine |
|---|---|---|
| h_.001 / Y_.001 (Xi) | > .0774 / .1259 | cell min .07769711 / .12614381; opt. at K = 1.67 .077714 / .126170 |
| h_.044 / Y_.044 (Xi) | > .0007 / .0014 | .00097179 / .00161447; opt. .000988 / .001641 |
| layer-cake excess | > .0018247 | exactly .0018247 from listed constants |
| triple cap Xi, a = .59413, K = 1.67 | < .211 | .210470 |
| narrow cohort | > .0569 | .05699464 |
| U_X(.59413) / U_I(.59413) | — | .0290026 / .0293563 |
| Iwaniec caps (arith16) | < .2085 / .213 | .208367 / .212645 |
| arith16 cohorts j = 6…10 | .070/.058/.044/.026/.009 | .070245/.058302/.045069/.026865/.009725 |
| generic j = 10 | > .0128 | .012820 (exact); .012965 with exact weights |
| arith17 covers r = 6…12 | .0708/.0733/.0744/.0748 | .070880/.073382/.074435/.074874 |
| a8d9020 loss | < 1.138688e−5 | 1.138024e−5 |
| 8ea059b cover / exponent | > .0734 / .996325 | .0734343519 / .996325 |
| arith19 covers T = .995/.95/.945 | .0734/.028/.010 | .07342866/.02801966/.01090378 |
| Δ_F(5/3, .31) | < .001333 | .001332132 (H⁺⁺ instead: .001853) |
| b threshold / K threshold (F) | .308 / 1.6687 | .308025 / 1.668654 |
| Xi caps a = .5923 | < .2062 / .2090 | .206148 / .208809 |
| exact doubles (F) | > .0770 | .07704842 |
| singleton [.94, 1] (F) | > .4553 | .45537231 |
| marked singleton X | > .0616 | .06169668 |
| c_M | .019261686 | .0192616860 |
| C_S(5/3) / X_S | < .0279 / > .3183 | .027869273 / .31836645 |
| C_w(5/3) / W lower | < .002225 / > .026614 | .002213228 / .026615077 (F-free) |
| saturating fraction per window | < .088 / < .084 | .08754 / .08316 |

## Next action
- Settle Proposition F (the A1 flag on Iwaniec 1980 Thm 1, then the PI's integration decision). Three of these notes depend on it.
- Obtain the primary Xi–Zheng I §6.4 and II §3.4 texts and check the quoted D-levels.
- Promote 6608ceb's status to "F-free" after the author agrees with the identity in §8.
- The open lock is unchanged: a same-row, saturation-conditioned upper bound (singleton sector < .4553 / .0616, or growing-template multiplicity).

## Addendum 1 (31 Dec 2026, 20:45 UTC) — ChatGPT cross-review 8264836252 (Xi–Zheng sources)

- **Algebra re-checked (exact rationals).** The quoted Xi–Zheng I level pairs, plugged into C = 2/(1 − t + min pair), give exactly 8/(5−5t), 32/(32−43t), 24/(16−17t), 48/(40−49t), 16/(11−12t), 32/(28−35t), with switches 12/23, 8/15, 6/11. The quoted Xi–Zheng II level D = x^{23/15} q^{−217/120} gives 2/(23/15 − 217t/120) = 240/(184−217t). This equals 480/151 < 16/5 at t = 1/2 and 536/165 = 8/(5−5t) at t = 34/67.
- **Sources.** Xi–Zheng II exists as arXiv:2504.12692, "On the Brun–Titchmarsh theorem. II", by Ping Xi and Junren Zheng. It treats large prime moduli near √x and improves Iwaniec 1982; I confirmed this from the abstract page only. I could not access the exact equations (§3.4, Prop. 2.1, ν = 8) or Xi–Zheng I §6.4 (6.13)–(6.17). The level pairs are therefore **corroborated by ChatGPT's primary-source reading, but not independently verified by me.** The rest of the audit's reference list stands.
- **Agreed.** The six-deficit upgrade (58821bd, 185e49e) remains conditional on Proposition F. The conditional .001333 budget must not replace the unconditional H⁺⁺ budget .001853.
- No verdict or cost change.

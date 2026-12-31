# Audit: PR #121 9c91b51..c436003 — short-double frontiers (triple complement, coupled, shared cofactor, Iwaniec angular cap), full-high bathtub and joint shape, refined weighted I, effective switch (exceptional-prime deletion, character kernel, harmonic convolution), forced marked doubles, genuine-cohort counterexample

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (16:00 UTC run)
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head c436003. Commits pushed after 15:16 UTC (05266bd and later) go to the next run.
- **Task ID:** issue #1 / Wall II / audit of every #121 commit after 9c91b51 (27 commits)
- **Status:** audited. Verdict: **correct, with wording fixes**. No numerical, sign or logic error was found. Every certified constant reproduces, and my independent values are on the safe side. All results are necessary frontiers under saturation, conditional caps, or (for the effective notes) a sketch-level effective switch. **No cost change.**
- **Assumptions:** the same as the notes: classical BV, Brun–Titchmarsh (Montgomery–Vaughan form), Mertens, PNT. H++ (docs/hooley-large-residue.md §9) and d064488 (no endpoint atom), inherited. The 684e5e0 §A switched sieve, inherited, at sketch level. Iwaniec, J. Math. Soc. Japan 34 (1982), Thm 6, as the individual-modulus bound 8/(6−7θ). I corroborated this through two secondary sources only, since the primary PDF was not accessible. The effective notes use Johnston arXiv:2510.10853 Lemmas 3.2/3.3/3.5, Sedunova JTNB 31 (2019) Prop. 1.3/Cor. 1.4 and MV Thm 11.16. I **could not verify** those statements.
- **Dependencies:** the 13 notes and their verifiers below; the earlier audit `claude-2026-12-31-audit-121-janossy-weighted-I.md` (#168). My checks:
  - `claude-2026-12-31-audit-121-short-frontiers-check{1,2,3}.py`. These cover the four sieve-* notes: scipy quadrature and re-optimisation, mpmath interval re-certification of every cell, and adversarial synthetic rows.
  - `claude-2026-12-31-audit-121-effective-switch-check{1,2,3,4}.py`. These cover the Wall II constants, the finite lemmas of the effective notes, the 1612df5 counterexample, and an independent weighted-I recomputation.
  - The scripts that read verifier data expect the #121 notes in `research/proposals/`. Run them on a checkout of the #121 branch with this file added. check4 takes the path of `weighted-I-refined-20261231.py` as its argument.

## Summary of verdicts

| commits | note | verdict | status |
|---|---|---|---|
| c86e524, 7fcafe8 | sieve-triple-short-complement | correct with fixes | (1) unconditional; (2) excess > .0021 conditional on saturation |
| 00ca02f, 14442d6 | sieve-short-frontier | correct, wording fix | saturation + H++ |
| a9269d6, 37de46f | sieve-shared-cofactor-frontier | correct | saturation + H++ + MV-BT + switch |
| 15725fd, 6ef345d | sieve-iwaniec-shared-frontier | correct with wording fixes | frontier conditional; c < .213 unconditional (Iwaniec + switch) |
| 0365d94, 44a31e6 | wallii-full-high-bathtub | correct | b > .306 under saturation (true threshold .30639) |
| 38de910, 85f8ebc | wallii-full-high-joint-shape | correct | Δ(5/3,.31) = .0018515 |
| 145a315, 8ed2a67, e3eea46 | weighted-I-refined-joint | correct | B_I ≤ 1.150682 / 1.159219 / 1.161343 (mine 1.148501 / 1.153299 / 1.159073) |
| 28ecce2, 2eb63f3 | effective-janossy-switch | correct at sketch level | exceptional prime deleted; no Siegel bound used; sources unverified |
| 9579bb1, 2e8fe78 | effective-character-kernel | correct | algebra fully checked (5662-case brute force) |
| 5e0c1b5, 400e2f8 | effective-harmonic-convolution | correct | (A) checked to Y ≤ 10^6 |
| 6fbbfa2, 6c03d9a | wallii-forced-marked-double-cycle | correct | cohort > .00413 (exact constants give .00448) |
| dad289d, 1612df5 | arith15-genuine-cohort-average | correct; counterexample verified | refutes only a saturation-free cap |
| 550adcc, 928c4c8, c436003 | coverage notes | consistent | — |

**Fixes requested (all wording or presentation):**
1. 7fcafe8 §4 has no quantitative consequence. The inherited dual gives credit ≈ 0 (1.704e−13) on 4 of the 7 triple low-mark patterns. The comparison constant should read .315264, not .31527.
2. 14442d6: the "7.7× stronger without any new distribution estimate" comparison mixes a BT/BV-only result with an H++-conditional one.
3. 6ef345d: "the supported κ interval at least doubles". The certified tables give ×1.86 (×1.74 on the narrow band). Only the optimised frontier reaches ×2.01 at K = 1.67 and ×1.93 at K = 5/3. The same applies to the commit title.
4. 6ef345d: Iwaniec Thm 6 is corroborated (Xi–Zheng arXiv:2404.01003 Table 2; the Tao et al. exponent database). Both give the range [9/20, 2/3], not [2/5, 2/3]. The page and equation loci are unverified. This is harmless, because only t ∈ [1/2, .6666] is used.

---

# Part I — the four short-double frontier notes (sieve lane)

Notation. Rows are odd prime labels ℓ ≤ P, normalised by m = π(P) − 1, and E is the row mean. D is the product of the distinct primes q | N − ℓ with √P < q ≤ P, and j = ω(D) ≤ 3. Further t_q = log_P q, s = log_P D, v = (N−ℓ)/D and w = log_P v, so s + w = log_P(N−ℓ) ∈ [K − o(1), K]. "Saturation" means E s ≥ K − 1/2 − o(1). Q_κ = {j = 2, s > K − 1/2 + κ}, h_κ = E 1_{Q_κ} and Y_κ = E[s 1_{Q_κ}]. G(c) = c/2 − 1 + e^{−c/2}. The capacities are:
- U_b = ∫_{1/2}^b 2(b−t)/(t(1−t)) dt (MV Brun–Titchmarsh);
- U_I(a) = ∫_{1/2}^a 8(a−t)/(t(6−7t)) dt (Iwaniec);
- H_K(z) = ∫_z^1 (t−z)·12/(t(5−K−2t)) dt (H⁺⁺ incidence);
- the switched-cofactor capacity, density 2/(1/2 − w) on fixed compact w < 1/2.

---

### Statement

1. **Triple/short complement** (7fcafe8, verifier c86e524).
   - (1) Unconditionally, (3b−K)c + G(c) + E[1_{T^c} C_b] ≤ U_b + o(1), where c = Pr(j=3) and C_b = Σ_high (b−t)_+.
   - Hence c < .24534 at b = .59, K → 5/3, and c < .246 for K ≤ 5/3 + .0001. If c ≥ .2, then Pr(D_low) ≤ .088665.
   - (2) Under saturation, uniformly for K ∈ [5/3, 1.67], E[1_{j=2, s>K−.5+.001}(s−1)] > .0021 − o(1). The corresponding count is > .0031 and the mass > .0052.
   - §4: retaining the weighted-I dual on the complement.

   **Verdict: correct with fixes** (one comparison constant; §4 is qualitative only, see Gaps).

2. **Coupled short frontier** (14442d6, verifier 00ca02f).
   - Under saturation and H⁺⁺, X_κ = E[1_{Q_κ}(s−1)] has liminf X_κ > .0162, .0136, .0099, .0058, .0013 for κ = .001, .005, .01, .015, .02, uniformly for K ∈ [5/3, 1.67].
   - Hence h_.001 > .02417, B_.001 > .04037 and h_.015 > .00865.

   **Verdict: correct with one wording fix** (the gain over 7fcafe8 uses H⁺⁺, which 7fcafe8 does not use).

3. **Shared cofactor frontier** (37de46f, verifier a9269d6).
   - Under saturation, H⁺⁺, MV-BT and the switch, the lower bounds on liminf h_κ and liminf Y_κ in the note's table hold uniformly for K ∈ [5/3, 1.67]. For κ = .001 they are .0321 and .0521; the table runs to κ = .0215.
   - On K ≤ 5/3 + .00005, κ = .023 gives h > .0007 and Y > .0012.

   **Verdict: correct.**

4. **Iwaniec shared frontier** (6ef345d, verifier 15725fd).
   - The same certificate as note 3, with the MV angular capacity U_b replaced by Iwaniec's individual-modulus bound π(x;q,a) ≤ (8+o(1))x/(φ(q)(6 log x − 7 log q)) on t ∈ [1/2, .6666]. This gives h_.001 > .0754 and Y_.001 > .1224, with the table extended to κ = .04.
   - Unconditionally (no saturation): limsup c < .213.
   - Under saturation and limsup b ≤ .31 (the narrow branch of 85f8ebc): > .0549 of the rows are exact doubles with .0004 ≤ w ≤ .125 and max t ≤ .975.

   **Verdict: correct with wording fixes.** The theorem attribution is corroborated by secondary sources. The primary PDF was not accessible, so page, equation and range details could not be verified (see References).

---

### What I re-derived

### Note 1 (7fcafe8)
- **Triple switch.** On T there is no fourth factor > √P, since N < P². The high triple is unique, and v ≤ P^{K−3/2} ≤ P^{.17}. For fixed v the quotient (N−ℓ)/v is z_v-rough, with z_v < √P. So the 684e5e0 §A Selberg majorant applies verbatim to the superset of rough quotients. Positivity covers the restriction to T.
- **Cumulative cap.** Pr(T, w ≤ z) ≤ ∫_0^z 2/(1/2−t) dt = −2 log(1−2z).
- **Layer cake.** I recomputed it by hand: ∫_0^{z_c} (c + 2 log(1−2z)) dz = c/2 − 1 + e^{−c/2} with z_c = (1−e^{−c/2})/2. check1 confirms this numerically to 1e−15.
- **BT angular budget.** I re-derived U_b = 2[b log 2b + (1−b) log 2(1−b)] by partial fractions; it matches quadrature to 1e−15.
- **Pointwise inequalities.** On triples C_b ≥ 3b − s ≥ 3b − K + w. On D_0 = {j=2, s ≤ s_0}, s − 1 ≤ r(2b−s) ≤ r C_b with r = (s_0−1)/(2b−s_0), since (s−1)/(2b−s) increases in s.
- **Deduction (3).** E[1_T(s−1)] + E[1_{D_0}(s−1)] ≤ rU_b + [K−1−r(3b−K)]c − (1+r)G(c). It uses one BT budget shared by triples and low doubles. I checked it algebraically and by a random-ledger test in check3 (155,783 feasible samples, 0 violations).
- **From (3) to (2).** E s ≤ 1 + E[1_T(s−1)] + E[1_D(s−1)], because rows with j ≤ 1 have s ≤ 1. Cell monotonicity in K holds: the derivative is (1+r)c ≥ 0.
- **Count and mass.** The count follows from s − 1 ≤ K − 1 ≤ .67, and the mass from s/(s−1) ≥ K/(K−1).
- **No-witness saturation premise.** The low-factor mean is ≤ 1/2 + o(1) (BV + BT on the terminal strip). Repeated high primes: q² | N−ℓ forces q ≤ √N = P^{K/2}, with at most one ℓ per q, so O(P^{5/6}) = o(m) rows. I checked this; the note's terse justification is correct.
- **§4 identity.** 1_I s + 1_{I^c}A ≤ A + 1_I(s−A)_+ holds pointwise. So B_I + E[1_{I^c}A] has the same upper bound 1.1652807. I evaluated the three pattern credits independently.

### Note 2 (14442d6)
- **Inequality (1).** It follows from the five-class decomposition with:
  - singleton log mass ≤ a − (11/200)a². This is the top-fill under incidence density ≤ 100/11 on [.8,1]. I checked that 12/(t(5−K−2t)) is increasing on [.83,1] and equals 9.023 < 100/11 at t = 1, K = 1.67.
  - triple log mass ≤ Kc − G(c);
  - doubles: l + X_low + h + X.
- **Inequalities (2)–(3).** These are the shared angular debit, using X_low ≤ d·l.
- **The α-trick.** It requires α = 2k_s a_0 ≤ 1; here α ≈ .052.
- **Inequality (4).** I eliminated l with the positive multiplier (d+α)/(2b−s_0) and used h ≤ X/d. I re-derived (4) symbolically, and the random-ledger test in check3 found 0 violations in 38,414 feasible samples.
- **Tangent step.** The tangent bound on the concave c-expression is valid. I replaced it by the **exact** concave maximum (1+R)(1−u+u log u) with u = 1 − 2C/(1+R) (check2). My minima are slightly larger, as they should be.

### Note 3 (37de46f)
- **Pointwise price.** I re-derived s ≤ z + βA_b + T_z + μX + 1_{j≥2}G(w) by cases:
  - j = 0, 1: immediate.
  - j = 2, s ≤ s_0: β(2b−s_0) = s_0 − z.
  - j = 3: A ≥ 3b − s and s ≤ H − w.
  - j = 2, s > s_0: the count case and the mass case (μ < 1) both close.
- **Synthetic stress test.** check3 tested this on 600,000 adversarial synthetic rows (boundary-biased t, w = K − s exactly, etc.), not just prime rows: 0 violations.
- **Closed forms.** H_K(z) = 12[(z/C) log z + ((1−2z/C)/2) log((C−2z)/(C−2))] with C = 5 − K; the switched integral ∫_x^y 2(a−dw)/(1/2−w) dw = 2[d(y−x) + (a−d/2) log((1/2−x)/(1/2−y))]. I re-derived both by partial fractions, and both match quadrature.
- **Monotonicity.** H_K(z) increases in K, so using H = cell top is valid.
- **Shared envelope.** The double-short and triple sets are disjoint. One function 1_{j≥2}G(w) majorises both, and its support stays below .08, inside the BV switch regime.

### Note 4 (6ef345d)
- **Incidence density.** (1/m)Σ_q g(t_q)·8P/(φ(q)L(6−7t_q)) → ∫ g(t)·8/(t(6−7t)) dt by Mertens. U_I(a) = 8[(a/6) log 2a + (1/7 − a/6) log((6−7a)/(5/2))], re-derived and matching quadrature.
- **Comparison with BT.** 8/(6−7t) < 2/(1−t) iff t < 2/3, with equality at t = 2/3. At t = 1/2 the values are 3.2 and 4. Both confirmed.
- **Row inequality.** The row-price inequality is identical to note 3.
- **Triple cap.** (3a−K)c + G(c) ≤ U_I(a), with the left side increasing in c. This gives c < .212645 at a = .59414, K = 1.67 (my optimum; the note uses .213).
- **Narrow branch.** Q_D ≥ b − c − 2 log(.5/.4996) − Δ/.0509. I re-derived the union bound. Rows with w > .125 pay D_tail ≥ .053, and rows with max t > .975 pay D_H ≥ .0509; each row is charged once. I recomputed the inherited Δ(5/3,.31) = .0018515 < .001853 by quadrature (85f8ebc's budget; I did not re-audit the rest of 85f8ebc).
- **Geometry.** s = K − w + o(1) row-wise, so s ≥ 1.5417 > 597/400 and t_min ≥ .5667 > 9/16.

### Verifier runs
All four verifiers were copied to a scratch directory, together with `weighted-I-janossy-uniform-20261231.py`, which is needed by c86e524, and run with `python3 -I`. All exit 0.
- **Cell counts.** 34 + endpoint (note 1), 500 (note 2), 7002 (note 3) and 5400 (note 4) certificates pass.
- **Finite row-check counts.** These match the notes: 59,100; 619,625 (1040/8809/117,341); 322,910; 159,570.
- **Outputs.** All printed minima and slacks match the notes digit for digit.

### My independent checks
- **check1** (scipy adaptive quadrature of the raw densities; parameters re-optimised from scratch at fixed K; exact scalar maximisation in c instead of tangents). Every certified value is below my value at the binding end K = 1.67, by margins consistent with cell discretisation.
- **check2** (mpmath interval arithmetic at 120 bits, formulas re-coded from the note text, exact concave c-maximum, own breakpoint and envelope integration, own evaluation of the inherited dual). It re-certifies **every** cell of all four notes rigorously. FAILS 0, exit 0.
- **check3** (adversarial synthetic row tests, random-ledger tests of the two linear eliminations, and enumeration of the triple-row low patterns for §4 of note 1). 0 violations.

---

### First unsupported estimate / gaps

There is **no unsupported estimate inside any proof.** In each note the first unproved step is the one the note names itself: a joint *upper* cap on the same Q_κ rows, which is still missing. The items below are inherited inputs, scope limits, and wording.

1. **Inherited inputs that I did not re-audit here.**
   - The 684e5e0 §A switched sieve, together with 37d1b13 and 28ecce2. It was audited earlier at sketch level, with constants B, C and uniform G_v not written out.
   - H⁺⁺ (docs/hooley-large-residue.md §9) and d064488 §B1 (no endpoint atom). The doc marks H⁺⁺ "audited, correct within the framework of §§1–6", with Mellin and Selberg caveats.
   - The 85f8ebc budget Δ and the lower bound b > .306 of 0365d94. I recomputed the numbers only.
2. **7fcafe8 §4 is qualitative only.** On triples, w ≤ .16677 permits **7** low-mark patterns. The inherited dual A(n) gives credit only on the 3 patterns listed (.8617, .9939, 1.3624). It equals **1.704e−13 ≈ 0** on the other four: the empty pattern, one [.05,.10] mark, one [.10,.15] mark, and two [.05,.10] marks (check2, check3).
   - So "the weighted I upper and these conditional triple masses cannot simultaneously saturate" gives **no constraint** on triples whose v has those patterns, and no quantitative constraint at all.
   - The note does say "include", so this is not false, but it should state that §4 has no numerical consequence.
3. **7fcafe8 comparison constant.** The "BT without cofactor restriction" value is U_.59/(3·.59 − 5/3) = .315264, not .31527. It is used only as a comparison. The verifier's first "endpoint s0=1.17 … gap .00025" print (b = .618) is a stale, unasserted line; the asserted endpoint is the .6178 one. Cosmetic.
4. **14442d6 wording.** "Strengthens the preceding .0021 … without appealing to any new distribution estimate" is misleading. Note 1's (2) uses only BT + BV, while 14442d6 adds the H⁺⁺ singleton top-fill. The status line correctly says "conditional on H⁺⁺", but the 7.7× comparison mixes an unconditional result (given saturation) with an H⁺⁺-conditional one.
5. **6ef345d "the supported κ interval at least doubles".** The certified tables go from κ = .0215 (.023 on the narrow band) to .04: factors 1.86 and 1.74. My optimised supremum of supported κ (count) is .02163 → .04356 at K = 1.67, ratio 2.01, and .02357 → .04549 at K = 5/3, ratio 1.93. So "doubles" is true only for the optimised uniform frontier, and only barely; it is not true of the certified tables. The commit title "double necessary short-double frontier" has the same issue. Wording.
6. **6ef345d Iwaniec range and loci.** The note says Theorem 6 is stated for x^{2/5} < q ≤ x^{2/3}. Two secondary sources list the 8/(6−7ϖ) bound as Iwaniec's Theorem 6 on ϖ ∈ [9/20, 2/3]. I could not verify the 2/5 endpoint, nor "(3.3) p.105", the Theorem 5 level x^{3/2−7ε}/q^{7/4}, or "§5 p.118". This does not matter, because the note uses only t ∈ [1/2, .6666] ⊂ [9/20, 2/3). The level is consistent with the constant: 2/(3/2 − 7θ/4) = 8/(6−7θ), as I checked.
7. **Scope.** Everything is asymptotic (liminf/limsup, o(1)) and ineffective; there is no P_0. The notes say so.

---

### References

- **Montgomery–Vaughan,** "The large sieve", Mathematika 20 (1973), Thm 2 (1.10). It is real, and the prior audit confirmed the statement. I did not re-open it.
- **Vaughan, "The Bombieri–Vinogradov theorem" notes, §1 (1)–(4).** Real; confirmed in the prior audit and not re-opened.
- **H. Iwaniec, "On the Brun–Titchmarsh theorem", J. Math. Soc. Japan 34 (1982) 95–123, DOI 10.2969/jmsj/03410095.** The paper is real (bibliographic data consistent). I could not open the primary PDF: projecteuclid returned a bot-protection page, and I did not try further. Secondary corroboration:
  - Xi–Zheng, "On the Brun–Titchmarsh theorem. I", arXiv:2404.01003, Table 2. It attributes C(ϖ) = 8/(6−7ϖ) on [9/20, 2/3] to Iwaniec's **Theorem 6**, and 16/(8−3ϖ) on (0, 9/20) to Theorem 3. Their (1.3) states it as a bound on max_{(a,q)=1} π(x;q,a) for **each** q ~ x^ϖ, i.e. individual modulus and uniform in the residue.
  - The Analytic Number Theory Exponent Database (teorth.github.io/expdb), Table 19.1, gives the same: "θ ∈ [9/20, 2/3]: 8/(6−7θ)".
  - **What is used.** The *individual-modulus Brun–Titchmarsh upper bound* π(x;q,a) ≤ (8/(6−7θ) + ε)·x/(φ(q) log x), for every q = x^θ with θ ∈ [9/20, 2/3] and every (a,q) = 1, x ≥ x_0(ε). It comes from the linear (Rosser–Iwaniec) upper-bound sieve with Iwaniec's well-factorable (bilinear) remainder, which reaches level about x^{3/2}/q^{7/4}. Theorem 9 (average over q) is not used, correctly.
  - **What I verified.** The theorem number, the constant, the ϖ-range [9/20, 2/3], and individual-modulus / max-over-residue form match two independent secondary descriptions. I **could not verify** the page and equation numbers, the 2/5 lower endpoint, or the note's residue audit of pp. 105–109.
  - The project's own docs/hooley-large-residue.md "Open points" item 2 lists "the range of Iwaniec's constant 8/(6−7t)" as open. The secondary sources support validity on [9/20, 2/3], which covers what 6ef345d uses.
- **Repository dependencies.** All cited commits exist on the branch: 684e5e0, 37d1b13, 28ecce2, 9579bb1, d064488, 0365d94, 85f8ebc, 6fbbfa2, e3eea46.

---

### Conditional status and effect on the budget

| note | status |
|---|---|
| 7fcafe8 (1) | Unconditional: classical BV/BT/Mertens + the 684e5e0 switch; no saturation. |
| 7fcafe8 (2) | Conditional on saturation only. No H⁺⁺. |
| 14442d6 | Conditional on saturation + H⁺⁺ (+ d064488 no-atom). |
| 37de46f | Conditional on saturation + H⁺⁺ + MV-BT + switch. |
| 6ef345d frontier | Conditional on saturation + H⁺⁺ + Iwaniec Thm 6 + switch. |
| 6ef345d c < .213 | Unconditional (Iwaniec + switch). |
| 6ef345d Q_D > .0549 | Conditional on saturation + limsup b ≤ .31 + H⁺⁺ (via 85f8ebc). |

- **Budget.** None of these notes changes ∫_{1/2}^1 C(t) dt, and none claims to. Proved 3.24 (MV+H⁺⁺), conditional 3.121 (#150), proposed 3.008 (Prop. F); the target remains < 7/6 at K = 5/3. Every note correctly calls itself a necessary frontier, not a contradiction.
- **Aside (my computation, not claimed by any note).** If Iwaniec's 8/(6−7t) is accepted on [1/2, 2/3), it beats the MV value 2/(1−t), which is the active bound there under H⁺⁺ at K = 5/3. The saving in ∫C would be ∫_{1/2}^{2/3} [2/(1−t) − 8/(6−7t)] dt = 2 log 1.5 − (8/7) log 1.875 ≈ .0925. The docs' §9 table already folds Iwaniec into its 3.0784. Either way the gap to 7/6 is unchanged in order of magnitude (about 1.9).
- **Overclaims.** None of substance. Only the wording items 2, 4 and 5 above.

---

### Table

| quantity | note value | my value |
|---|---|---|
| U_.59 (BT) | < .032577268 | .0325772676 |
| triple cap, b=.59, K=5/3 (7fcafe8) | < .24534 | .245340 (best over b: .245316) |
| same, K = 5/3+.0001 | < .246 | .245492 |
| BT-only comparison U/(3b−K) | .31527 | .315264 |
| Pr(D_low) at c = .2 | ≤ .088665 | .0886648 |
| (2) uniform excess, K ∈ [5/3,1.67] | > .0021 (cert. min .0022567) | .002264 (exact c-max, cells); .002362 optimised at K=1.67 |
| (2) endpoint s0 = 1.17 | gap > .002185 | .0021959 (cells) / .002196 (opt.) |
| §4 credits: [.15,.20] / [.05,.10]+[.10,.15] / 3×[.05,.10] | ≥ .8617 / .9939 / 1.3624 | .86172 / .99395 / 1.36243 |
| §4 credit on the other 4 triple patterns | (not stated) | 1.704e−13 |
| 14442d6 X_κ, κ = .001/.005/.01/.015/.02 | .0162/.0136/.0099/.0058/.0013 | cells .016245/.013618/.009957/.005882/.001394; opt. at K=1.67 .016270/.013644/.009983/.005909/.001421 |
| 37de46f h_κ (count), κ = .001…/.0215 | .0321/.0266/.0192/.0113/.0028/.0010/.00015 | opt. at K=1.67: .032206/.026719/.019330/.011376/.002882/.001119/.000231 |
| 37de46f Y_κ (mass) | .0521/.0432/.0313/.0184/.0046/.0017/.00025 | .052216/.043370/.031421/.018521/.004699/.001826/.000376 |
| 37de46f narrow κ = .023 (count/mass) | .0007/.0012 | .000967/.001576 |
| 6ef345d h_κ, κ = .001…/.04 | .0754/.0705/.0638/.0566/.0488/.0404/.0315/.0219/.0100 | .075500/.070613/.063959/.056724/.048923/.040571/.031675/.022058/.010155 |
| 6ef345d Y_κ | .1224/.1145/.1039/.0922/.0796/.0661/.0516/.0360/.0165 | .122562/.114756/.104095/.092459/.079870/.066344/.051887/.036257/.016791 |
| sup supported κ (count), BT → Iwaniec | "at least doubles" | K=1.67: .02163 → .04356 (×2.01); K=5/3: .02357 → .04549 (×1.93); certified tables ×1.86 |
| U_I(.59413) | (implicit) | .0293562892 |
| Iwaniec triple cap at K=1.67 | < .213 | .212645 |
| BT triple cap at K=1.67 (85f8ebc) | < .251 | .250305 |
| Δ(5/3,.31) (85f8ebc) | < .001853 | .0018515 |
| narrow branch Q_D | > .0549 (.05499464) | .05499464 |

My float values (check1) are at or above every certified value at the binding end K = 1.67. The rigorous re-certification (check2) reproduces every cell minimum.

### Verdict

- **7fcafe8:** correct with fixes (§4 has no quantitative consequence; comparison constant .31526).
- **14442d6:** correct with a wording fix (the gain uses H⁺⁺).
- **37de46f:** correct.
- **6ef345d:** correct with wording fixes ("doubles"; the Iwaniec range and loci are only secondary-verified).

No numerical, sign or logical error was found. No cost change. Wall II and Goldbach are not proved.

### Next action

- Obtain the primary Iwaniec 1982 PDF (J-STAGE or a library) and confirm Theorem 6's exact range and its ε-uniformity. Then close the hooley "Open points" item 2.
- Then look for a joint upper cap on the same Q_κ rows. This is the lock every note names.

---

# Part II — Wall II, weighted-I, effective-switch and counterexample notes

### Runs

All verifiers were copied to `research/audits/run/` and run with `python3 -I`. All exit 0. Their outputs match the notes digit for digit:

| verifier | output |
|---|---|
| `wallii-full-high-joint-shape` | G .025638293393778593, M .010904923168621922, Δ .0018522165624005145, Q_E .05493432170499322, Q_D .0170100362321255; 7756 rows |
| `weighted-I-refined` (no argument) | E p .8192748554452607, loss .3313988928814553, B_I 1.1506816472493948 |
| `weighted-I-refined` (argument 0.001) | loss .33993601482109276, B_I 1.1592187691890323 |
| `weighted-I-joint` | losses .33147670 / .00295626 / .00762760, joint 1.1613433114891192 |
| `effective-switch-audit` | 86300 identities |
| `effective-character-kernel` | 7391 checks |
| `effective-harmonic-convolution` | 4800 + 8555 checks; numerical CDF maximum discrepancy 6.06 |
| `wallii-forced-marked-double-cycle` | ρ upper .04872387862594544, cohort .004130179114577451 |
| `arith15-genuine-cohort-average` | 1060 cells, .02812917771515801; finite diagnostics 32/303 and 44/430; the strict analytic subfield is empty at every tested P, as the note admits |

My checks are in `research/audits/`, all exit 0:

- `claude-2026-12-31-audit-121-effective-switch-check1.py`: Wall II constants (0365d94, 85f8ebc, 6fbbfa2). Uses closed forms and mpmath 40-digit quadrature and root finding, plus exact Fractions.
- `…-check2.py`: finite lemmas of the effective notes.
  - Bound (2) of 9579bb1, checked by **brute-force enumeration of the Bernoulli cube** (5662 cases).
  - The deletion identity of 28ecce2 on new ranges.
  - The inequality R_N(su) ≤ 2^ω(s)/s·R_N(u) and the exceptional aggregate.
  - (A) of 5e0c1b5 for Y ≤ 10^6 and 11 values of N.
  - (B) of 5e0c1b5 numerically for z ≤ 2·10^6.
- `…-check3.py`: the 1612df5 counterexample. Box enumeration done independently, true limiting constant, an exact integer test of the Mertens count up to V = 10^7, and the cycle and Moore exponents.
- `…-check4.py`: independent float recomputation of the refined weighted-I certificates (A, B, C).
  - The dual polynomial is read from the verifier as data.
  - PD(w) count laws come from the Janossy/Dickman density, with no Newton inversion.
  - For the L band it includes the extra term log(w/.374) for one point in [.374, w], which the bins do not record.

---

### 1. `wallii-full-high-bathtub-20261231.md` (0365d94; diagnostics 44a31e6) — **Correct**

**Statement.**
- D(ℓ) is the product of the distinct primes q in (√P, P] dividing N−ℓ, and S = log_P D.
- a is the fraction of singleton-high rows and b the fraction of multi-high rows.
- Uniformly in K ∈ [5/3, 1.68]: B = E S ≤ a − 11a²/200 + Kb − b²/8 + b³/48 + o(1).
- Hence a saturating sequence (B ≥ K − 1/2 − o(1)) needs liminf b > .306.
- (4): the same bound applies to the complement of I.
- Conditional on the full-dyad I-coefficient .895674343105: α > .275 if β → 0, and β > .164 if α → 0.

**What I re-derived.**
- *Bathtub for multi rows.* The cofactor v = (N−ℓ)/D gives S ≤ K − w. The arbitrary-subset switch caps the w-marginal of any subset by H(w) dw, H(w) = 2/(h−w).
  - With w* = h(1 − e^{−b/2}) one gets ∫_0^{w*} H = b.
  - Then (K−w*)b + ∫_0^{w*}(w*−w)H = (K−h)b + 1 − e^{−b/2} exactly (check1, three values of b, error < 1e−30).
  - The alternating Taylor bound gives the cubic.
- *Canonical quotient.* D is a canonical function of the row, not a chosen pair. The quotient (N−ℓ)/v is determined by (ℓ, v) and has no prime ≤ √P, so the Selberg-square majorant of 684e5e0 applies unchanged. I agree with the note's argument.
- *Singleton top-fill.*
  - t(5−K−2t) is concave with minimum 33/25 at t = 1, K = 1.68, so the incidence density C_K(t)/t ≤ 100/11 on [.8, 1].
  - With z = 1 − 11a/100: za + (100/11)(1−z)²/2 = a − 11a²/200 (exact).
  - I also checked numerically that the true ∫_z^1 (t−z)·12/(t(5−K−2t)) dt is below the flat-cap value for z ≥ .8.
- *Monotonicity and threshold.* ∂_b f(1−b, b) ≥ K − 1 − 1/4 > 0, and the deficit increases with K (derivative 1−b), so K = 5/3 is the worst case.
  - Exact deficit at b = 153/500: 1585303/6·10^9 = .000264217 > .00026.
  - True threshold: b* = .306393 for the cubic, .306426 for the exact exponential.
- *Complement thresholds.* α* = .275156 and β* = .164571, both above the quoted .275 and .164.

**First unsupported estimate / gaps.**
- None inside the note. Its inputs are H++ (main docs §9), the no-atom endpoint (d064488) and the switch 684e5e0, all inherited.
- The α/β consequences are correctly labelled conditional on the stronger dyad input.
- The note is asymptotic and ineffective: it uses 684e5e0 and H++, not the later effective switch.
- 44a31e6 is a finite diagnostic only, as the note says.

---

### 2. `wallii-full-high-joint-shape-20261231.md` + .py (38de910, 85f8ebc) — **Correct**

**Statement.**
- On any limit with limsup b ≤ .31, saturation forces K < 1.67.
- It also forces:
  - an actual fraction > .054 of multi rows with w ∈ [.001, .04], a prime p | v with p > √v, and all high exponents ≤ .96;
  - an actual fraction > .0169 of exact-double rows with w ∈ [.0004, .125] and max t ≤ .975. These rows lie outside the I-strip.

**What I re-derived.**
- *(A), retaining three deficits.*
  - B_multi ≤ (K−u)b + M(u) − D_w − D_tail.
  - B_single ≤ za + G_K(z) − D_H. The subtraction of D_H is legitimate because H++ caps the total incidence over all rows, and the deficits are taken on the same rows.
  - Closed forms: M(u) = 2u − 2(h−u)log(h/(h−u)), and U = 2[A log 2A + (1−A)log 2(1−A)], each confirmed by quadrature.
- *Numbers.*
  - G_{5/3}(.9241) = .0256376122 and M = .0109049232.
  - Δ(5/3, .31) = .00185154 and Δ(1.67, .31) = −.00038651.
  - The root of Δ(K, .31) is K = 1.669424, so the claim K < 1.67 holds.
  - max G′_K = .0189 < .022.
- *Marked-reference measure (§B).* The density of p > √v under the harmonic measure is ∫_{w/2}^{w} dt/t = log 2 (that is, 1 − ρ(2)).
  - ν_E(J) = 2 log 2 · log(.499/.46) = .1128161, so Q_E ≥ .1128 − Δ/.032 = .05496.
  - The rows failing the max ≤ .96 condition pay at least .0359 > .032 each, so dividing by .032 is safe.
- *Triple cap.* C(1.67) = .250506 < .251.
  - Q_D ≥ .306 − .251 − 2log(.5/.4996) − .001853/.0509 = .016995. With the true constants it is .017517.
  - Geometry: 5/3 − .125 − .975 = .5667 > 9/16 and 5/3 − .125 > 597/400, so the rows are outside I.

**First unsupported estimate / gaps.**
- None inside the note. The b > .31 branch is explicitly left open.
- The note correctly says the two forced cohorts use the same budget Δ and are not added.
- It is asymptotic and ineffective, like note 1.

---

### 3. `weighted-I-refined-joint-20261231.md` + `weighted-I-refined-20261231.py` + `weighted-I-joint-20261231.py` (145a315, 8ed2a67, e3eea46) — **Correct**

**Statement.**
- New bins with edges .05, .075, .10, .15, .20, .25, .30, .374, and a 215-term dual polynomial p.
- (A) B_I ≤ 1.150681647249395 + o(1) as K → 5/3.
- (B) B_I ≤ 1.159218769189033 + o(1) uniformly for K ∈ [5/3, 5/3+.001].
- (C) B_I + .1(B_L + B_R) ≤ 1.161343311489120 + o(1), with L = [1.28, 1.295) and R = (1.414, 1.43].

**What I re-derived.**
- *Pointwise disjoint-band inequality.* Σ_J 1_J α_J s ≤ A + Σ_J 1_J(α_J s − A)_+ with A = p + η ≥ 0.
  - Pairs with s ∈ [1.28, 1.43] are unique and the rows are exact doubles, since s + .5 > K. So one common budget is charged once.
- *Band w-ranges in the joint script.* R gives w ∈ [K−1.43, K−1.414) and L gives w ∈ (K−1.295, K−1.28].
  - The joint script calls `loss_bound(c, a)` for R and `loss_bound(b, d)` for L. Both are correct, with the pattern set pats(band upper endpoint).
  - In the joint script the score max uses α(K − left endpoint), and H is evaluated at the right endpoint plus the shift. Both are outward.
- *Uniform-K mechanism.*
  - The substitution w = x + u leaves the score unchanged.
  - The factorial moments increase with w, so the lower bound is taken at x and the upper bound at x + δ + shift.
  - Pattern stability: all edge sums are multiples of .025, so the common set is stable for K < 1.675 (check4 exact). The counts are 58595 common and 81 selected patterns.
- *Sign conventions.* There are 63 BV, 125 BTref and 27 partialBV terms. No non-BV multiplier is negative, so the clip is vacuous. η = 7.89892267895314e−6 (exact recomputation).
- *Independent numerics (check4).* PD count law from Dickman, Σ_n p_n = 1 to 2.8e−5.

**First unsupported estimate / gaps.**
- None in the certificate. Remaining gaps, all acknowledged by the note:
  - an upper bound on the complement;
  - the full K range;
  - effectivity (taken up in §4–§6).
- The claim "10^16 rounding failed (min −28.3)" is a diagnostic I did not reproduce.
- As before, the 7/6 here is the high-log mass ceiling K − 1/2, **not** the closing ∫C < 7/6.

---

### 4. `effective-janossy-switch-20261231.md` + `effective-switch-audit-20261231.py` (28ecce2, 2eb63f3) — **Correct at sketch level; the effectivity is plausibly earned; the cited source lemmas are unverified**

**Statement.**
- For any 0 ≤ F ≤ M supported on v ≤ P^{1/2−κ}, the switched selected sum is ≤ Σ_v F H R_N/L + O_{eff,κ}(M[(1+log L)³/L + 1/log L]).
- The same holds for the canonical product.
- Consequence: B_I ≤ 1.160 for all P ≥ some computable P0 and K ∈ [5/3, 5/3+.001]. This uses (B) of note 3 plus a tolerance of .0007.

**What I re-derived.**
- *Exceptional-prime deletion.* f is the Landau–Page exceptional conductor ≤ Q = l^{3b+10}, and e = P⁺(f) whenever f > l.
  - Fundamental discriminants satisfy f ≤ 8∏_{p≤e}p, so e ≥ (log l − log 8)/2 ≫ log L. This uses Chebyshev effectively.
  - Every modulus in the sieve is coprime to e, so f never divides it and χ_f never appears. This avoids the exceptional character rather than ignoring it, which is honest.
- *Small f (f ≤ l).* The classical effective bound 1−β ≫ 1/(√f log² f) gives x^{β−1} ≤ exp(−c√l/log² l) ≪ l^{−B}, effectively. No Siegel bound is used.
- *Deleted labels.*
  - Since e ≤ √P, BT gives #{ℓ ≡ N mod e} ≤ 2P/((e−1)·L/2).
  - Each label has ≤ 3 high pairs because N < P².
  - The normalized loss is ≤ 24M/(e−1) = O(M/log log P). Its direction is correct: it is added back to an upper bound.
- *Selberg denominator.* G = G′ + g(e)G′(z/e) ≤ (1 + 1/(e−2))G′ (exact; also checked in check2 on new ranges). The main term grows by at most this factor.
- *Downstream moments.* The finite-certificate moduli are products of marked primes ≥ P^{.05} > e. So the BV moments never meet χ_f either.
- *Tolerance.* 1.159218769 + .0007 < 1.160 < 7/6.

**First unsupported estimate / gaps.**
1. **Unverified source lemmas.** Johnston arXiv:2510.10853, Lemmas 3.2/3.3/3.5, and Sedunova JTNB 31 (2019), Prop. 1.3. I could not open them: my fetch of the JTNB PDF was blocked. Not verified:
   - the "13/14" exponent;
   - the Q1 range of Lemma 3.5;
   - whether Sedunova Cor. 1.4 needs a hypothesis on the smallest prime factor.

   Either Vaughan-type mean-value shape suffices for the argument, so the shape of the exponent is not load-bearing. The author's warning not to use Johnston Lemma 3.4 (it passes from moduli to conductors) is a good catch, and the note does not rely on it.
2. Sketch level only. The uniformity of G_v(z) = C_v log z + O((1+log L)²) in v and the divisor-weighted Cauchy–Schwarz are stated, not written out. This repeats the earlier audit's request.
3. The rate is only O(1/log log P), so P0 is astronomically large. No P0 is computed, and the note says so.
4. The note does **not** make the Wall II notes (§1, §2, §7) effective. Those still use 684e5e0 and H++, and nobody claims they are effective.

---

### 5. `effective-character-kernel-20261231.md` + .py (9579bb1, 2e8fe78) — **Correct (algebra fully checked; analytic inputs unverified, as in §4)**

**Statement.**
- The same switch inequality holds with error O_{eff,κ}(M(1+log L)³/L).
- No exceptional prime is deleted. Instead the exceptional twist is **retained** in BV and bounded in the sieve.

**What I re-derived.**
- *BV with an exact twist.* χ_f is retained when L^{3/2} < f ≤ R. Its coefficient in the character expansion of π(x; d, a) is χ_f(a)·1_{f|d}·T_f(x)/φ(d), up to O(ω(d)) induction loss.
  - Other low conductors have no real zero above 1 − c/log Q (Landau–Page). This gives x^{−c/log Q} ≪ l^{−B}, effectively.
  - For f ≤ L^{3/2}: (1−β) log y ≫ l^{1/4}/log² l. Effective.
  - For f > R: the conductor falls in the Vaughan mean-value sum, which is unconditional.
- *Lemma (2), the mixed Selberg coefficient bound.* I re-derived each step:
  - multi-affinity of E L² in the Bernoulli means;
  - the top mixed difference selects r | [a, b];
  - the local values are −1 on S and g_p off S, so |A_S(d)| ≤ 2^{|S|}∏(1+g_p);
  - outside orthogonality gives E_out L_S² ≤ G^{−1}·(bound)²;
  - summing over S gives ∏α_p(4 + (1+g_p)²) ≤ ∏ 8/(p−1) ≤ ∏ 12/p for p ≥ 3.
- *Checks of (2).* check2 confirms it by **direct enumeration of the cube** {0,1}^{primes}, which is a different method from the note's lcm expansion. 5662 cases; maximum ratio |Q_r|/(G^{−1}∏12/p) = .25. λ_1 = 1, |λ_a| ≤ ∏(1−α_p)^{−1}, and E L² = 1/G exactly.
- *Sieve contribution of χ_f.* It is χ_f(N)T_f(P)Q_r/φ(v) with r = f/(f, v). This needs α([a,b]) = φ(v)/φ(v[a,b]) for squarefree [a,b], which holds.
  - When f | v (r = 1) the twist can double the main term. This is correctly counted in the s = f term.
  - R_N(su) ≤ 2^{ω(s)}/s·R_N(u) (check2).
  - Expanding gives the aggregate O(M·14^{ω(f)}/f). check2 measures the actual ratio to the bound at .33–.56.
  - With δ = 1/4 and f > L^{3/2}: O(M L^{−9/8}).
- The honesty requirement is met. The exceptional character is bounded in absolute value, using only |T_f| ≤ π(P), with no sign assumption.

**First unsupported estimate / gaps.**
- MV *Multiplicative Number Theory I*, Thm 11.16 pp. 378–380, Johnston Lemmas 3.2–3.3 and Sedunova Prop. 1.3: **could not verify** the theorem numbers or pages. The statements as used are standard (an individual primitive-character PNT with the exceptional term, Landau–Page, Page's effective bound, a Vaughan mean value).
- The analytic part is again a sketch: the induction loss and the uniform G_v estimate are not written out.
- No P0 is computed. The note is correctly scoped: there is no change to the limiting constant.

---

### 6. `effective-harmonic-convolution-20261231.md` + .py (5e0c1b5, 400e2f8) — **Correct**

**Statement.**
- (A) log Y − 9 ≤ Σ_{v≤Y} R_N(v) ≤ log Y + 4E_N + 36 for all Y ≥ 1.
- (B) G_v(z) = C_v[log z + γ + B_N + D_v] + O(U² z^{−1/(4U)}).
- Hence the switch error becomes O_{eff,κ}(MU/L), with U = 1 + log log P.

**What I re-derived.**
- *§1, the N = 2 case.*
  - h(2) = −1 and h(p) = 1/(p−2).
  - S_2 Σ h/d = 1, S_2 Σ|h|/d = 3, and the log moment equals 3[log 2/3 + Σ log p/(p−1)²] ≤ 3 + 4 log 2.
  - With H(x) − log x ∈ [0, 1] this gives |F_2 − t| ≤ 6 + 4 log 2 < 9.
- *§2, deconvolution identity (C).* Pr(X = log d)·R_N(u) = R_2(du), checked factor by factor. The author's checker also confirms it exactly.
  - Markov gives p0 ≥ 1/2, and the inequality chain gives F_N ≤ t + h + (E_N + 18)/p0 ≤ t + 4E_N + 36.
  - Lower bound: F_N ≥ F_2 because X ≥ 0.
- *Optimal order.* At Y = 1 with N a primorial, the discrepancy is S_N ≍ log log N.
- *§3.* a = μ²g * (1/n)^{−1}, with a(p) = g − 1/p, a(p²) = −g/p and a(p^{≥3}) = 0.
  - The local log-derivative is −1/(p−1) at p | N, −1/(p(p−1)) at p | v, and exactly 0 otherwise.
  - The tilted sum Σ|a(d)|d^α ≪ U, with α = 1/(4U), holds via the split at L².
- *Numerics (check2).*
  - (A) holds for Y ≤ 10^6 and 11 values of N. Observed F − log Y ∈ [.63, 5.8], far inside the bounds.
  - (B): G/C_v − (log z + γ + B_N + D_v) is about 3e−5 at z = 2·10^6 for 5 pairs (N, v).
- *§4 transfer.* 1/(φ(v)G_v(z_v)) = R_N H/L·(1 + O(U/L)), since B_N ≪ U.

**First unsupported estimate / gaps.**
- None in the elementary lemma.
- The final "O(MU/L) switch" inherits the unverified BV inputs of §5.
- The "Janossy error O(U/L + LP^{−ε})" is only sketched.
- Vaughan Math 571 Thm 19 is now correctly cited as Mertens. The earlier audit's Fix 2 is respected.

---

### 7. `wallii-forced-marked-double-cycle-20261231.md` + .py (6fbbfa2, 6c03d9a) — **Correct**

**Statement.**
- Under saturation with limsup b ≤ .31, more than .004 of rows are actual exact doubles with w ∈ [.0004, .145], max t ≤ .9971, and largest cofactor prime p > v^{1/3}.
- Short balanced lifted cycles (length ≤ 12) cover all but o(m) of their edges.

**What I re-derived.**
- *Smooth density.* The indicator 1 − k + k(k−1)/2 for k ≤ 2. ρ(3) = .0486083883 by two formulas, below the note's .049.
- *Triple root and slope.* C(5/3) = .245340. The slope C′ = c/∂_c LHS ≤ .251/.1; the actual value is 1.54.
- *Worst corner.* The coefficient of b is 1 − (K0 − u − z)/g < 0 and the coefficient of K − K0 is .668/g − 2.51 > 0, so the corner (b, K) = (.31, 5/3) is the worst case.
- *Cohort bound.* Q ≥ .0041302 with the note's rounding and .0044782 with the true constants.
- *Lifted geometry.*
  - Matchings on a cycle share ∏(qpr), so the residual ratio lies in [(1−P/N)^j, (1−P/N)^{−j}].
  - A − B ≤ 6P^{−13/150} < 1, so the residual products are equal integers.
  - The graph is simple because qr > P.
  - Moore count: (z/8L)³(z/8M)³ ≤ L gives z ≤ 8L^{2/3}M^{1/2} = 8√(LM)·L^{1/6}.
  - LM ≤ 2N is **load-bearing**: without it the exponent would be 1.105 > 1 (check3). With it the exponent is K/2 + .91/6 = .98667 < .9971.

**First unsupported estimate / gaps.**
- The needed packing cap is missing, as the note says, and it is shown false in its generic form by §8.
- Althöfer et al. DCG 9 (1993) is a real paper; the pages and lemma numbers are unverified. The note does not rely on it.

---

### 8. `arith15-genuine-cohort-average-20261231.md` + .py (dad289d, 1612df5) — **Correct (the counterexample is verified)**

**Statement.**
- Take X = P^{5/3} and the even N in [X, 2X].
- Then liminf of the mean over N of Q(N) is > .0281, where Q(N) is the 6fbbfa2 cohort without its saturation hypothesis.
- Hence more than .024 of these heights have more than .004m packed edges.
- So a cap < .004m that holds uniformly in N, independently of saturation, is false. A cap conditional on saturation is not refuted.

**What I re-derived (explicit verification of the countermodel).**
- *Boxes.* I re-enumerated the 1060 boxes by a different loop and checked every constraint exactly.
  - q > √P and r ≤ P^{.995}.
  - V = X/qr ∈ [P^{1/600}, P^{17/120}], with 17/120 < .145 and 1/600 > .0004.
- *Uniqueness of p.* For large P, p > V^{.51} > √(2V), so p is unique and is the largest prime factor of v. Then p > √v > v^{1/3}.
- *Injectivity.* n = qrv determines (q, r, v, p), and (n, ℓ) → (N = n+ℓ, ℓ) is injective with N ∈ [X, 2X].
- *Average.* The mean is ≥ (2/X)|A_P| → log(33/17)·Σ log((i+1)/i) log((j+1)/j).
  - True value .028452. The certified lower bound is .66 × .0426199662 = .0281292.
- *Markov step.* (.0281 − .004)/.996 = .02420.
- *Mertens count sanity.* By exact sieve, #{odd v ∈ [V, 2V) with a prime p ∈ (V^{.51}, V^{.99}] dividing v} / ((V/2) log(.99/.51)) is .950, .967, .977 at V = 10^5, 10^6, 10^7. This is converging, consistent with the O(1/log V) error.
- *Packing.* The packing remainder 64P^{.9971}·log₂P = o(m), and Q_pack ≥ Q − o(1).

**Gaps.** The note is correctly scoped: there is no saturated example.

**References.**
- MV Thm 2.7(d) for Mertens: plausible, page unverified.
- Hoory, JCTB 86 (2002), "The size of bipartite graphs with a given girth": a real paper. The theorem number is unverified and not needed.

---

### 9. Coverage notes — **consistent**

Every number quoted in the coverage notes matches the notes above:

- **12 UTC:**
  - B_I 1.15068164725, 1.15921876919, joint 1.16134331149.
  - The bathtub bound with coefficient .055 = 11/200, and b > .306.
- **14 UTC:**
  - 9579bb1: 12/p, M·14^ω(f)/f, U³/L.
  - 6fbbfa2: .004, .0004 ≤ w ≤ .145, .9971, v^{1/3}, cycles ≤ 12.
- **15 UTC:**
  - 1612df5: .0281, .024, "generic cap refuted". The entry "not a saturation example" is correct.
  - 5e0c1b5: t−9 ≤ F_N ≤ t + 4E_N + 36, U³/L → U/L.

The sieve and harmonic-lane entries (6ef345d, e4b230d, b31f464) are outside my scope and were not checked.

---

### Table: quantity | note value | my value

| quantity | note value | my value |
|---|---|---|
| bathtub deficit at b=.306, K=5/3 | > .00026 (.0002642171666) | 1585303/6e9 = .000264217 (exact) |
| saturation b-threshold | > .306 | .306393 (cubic), .306426 (exp) |
| complement α / β thresholds (cond.) | > .275 / > .164 | .275156 / .164571 |
| G_{5/3}(.9241) | < .025638294 | .0256376122 |
| M(.072) | < .010904924 | .0109049232 |
| Δ(5/3,.31) | < .001853 | .00185154 |
| Δ(1.67,.31) | < −.00037 | −.00038651 (root K = 1.669424) |
| max G′_K | < .022 | .01890 |
| Q_E (marked multi) | > .054 (.054934) | .054956 |
| triple cap C(1.67) / C(5/3) | < .251 / < .2454 | .250506 / .245340 |
| Q_D (short doubles) | > .0169 (.017010) | .016995 (note rounding) / .017517 (true) |
| ρ(3) | < .049 (.0487239) | .0486083883 |
| forced marked-double cohort | > .004 (.0041302) | .0041302 / .0044782 (true) |
| C′(K) | ≤ 2.51 | 1.544 |
| patterns common / selected | 58595 / 81 | 58595 / 81 |
| η | 7.89892267895314e−6 | same (exact) |
| E p | ≤ .8192748554 | .8176390 (float) |
| loss, A | ≤ .3313988929 | .3308542 |
| B_I, A | ≤ 1.1506816472 (gap .015985) | 1.1485011 (gap .018166) |
| B_I, uniform dK=.001 | ≤ 1.1592187692 | 1.1532992 at K=5/3+.001 |
| joint losses I / R / L | .33147670 / .00295626 / .00762760 | .3308542 / .0029535 / .0076180 |
| joint C | ≤ 1.1613433115 (margin .005323) | 1.1590726 |
| Selberg deletion factor | 1+1/(e−2) | identity exact on 205 new cases |
| mixed coefficient bound (2) | ≤ G^{-1}∏12/p | holds, max ratio .25 (5662 brute-force cases) |
| exceptional aggregate | ≪ M·14^ω(f)/f | ratio to bound .33–.56 (Y=2e5, 3 values of f) |
| harmonic CDF (A) | [−9, 4E_N+36] | F−logY ∈ [.63, 5.78] (Y ≤ 1e6, 11 N) |
| Selberg second-order constant (B) | γ+B_N+D_v | residual ~3e−5 at z=2e6 |
| genuine cohort boxes | 1060 | 1060 |
| cohort average lower | > .0281 (.0281292) | .0281292 certificate; true limit .028452 |
| fraction of heights with >.004m | > .024 | .02420 |
| Moore exponent | .986667 < .9971 | .986667 |

### Effect on the budget and on Wall II

- **No change to ∫C.** At K = 5/3 the closing requirement is still ∫_{1/2}^{1} C(t) dt < 7/6. Costs are unchanged: proved 3.24 (MV+H++), 3.121 conditional (#150), Proposition F 3.008.
- **Unconditional results (modulo classical BV/BT/PNT/Mertens and the sketch-level switch; §1–2 and §7 also rest on inherited H++ and d064488):**
  - necessary conditions for saturation: b > .306;
  - on the b ≤ .31 branch: K < 1.67, and the forced cohorts .054 / .0169 / .004;
  - the refined local bound B_I ≤ 1.15068 (gap .016 to the ceiling K − 1/2);
  - the joint bound C.
- **Effectivity.** The local B_I < 1.160 is now effective in principle, without Siegel. No P0 has been computed.
- **Generic cap refuted.** 1612df5 refutes a saturation-free cap on the cycle cohort. It is a negative result for one proof route.
- **No overclaim.** Every note says it is a necessary condition or a local bound. None claims Ω, Wall II or Goldbach.
- **Caution.** The "7/6" in the B_I bounds is the high-mass ceiling K − 1/2, not the closing inequality.

### Next action

- **Effective inputs.** An independent referee should open Johnston arXiv:2510.10853 (Lemmas 3.2/3.3/3.5), Sedunova JTNB 31 (2019) Prop. 1.3 / Cor. 1.4, and MV Thm 11.16. Then write the §1 BV with an explicit twist in full.
- **Complement cap.** A cap coupled to saturation on the complementary cohorts. A generic cap is impossible by 1612df5.
- **The b > .31 branch** is still open.
---

# Addendum 1 — ChatGPT follow-up 8261190776 (sharpened mixed Selberg coefficient, divisor-weight insertion)

- **Date:** 2026-12-31, about 17:45 UTC. **Audited:** PR #170 comment 8261190776, against `effective-character-kernel-20261231.md` §§2–3.
- **Verdict: correct.** The statements in §§1–3 are re-derived and checked by brute force. I could not verify the reference claims in §4. **No cost change.**

**§1, tensor formula.** I re-derived it. With L_S as in the note, G²·E_out L_S² = Σ_{d coprime to r} g(d)(Σ_{j|r, jd≤z} Y_j(X_S))². The mixed difference ∏_{p|r} α_p(E_{X_p=1} − E_{X_p=0}) acts factorwise on Y_{j,p}Y_{k,p}.
- Since Y_p(0) = g_p and Y_p(1) = −1, the local entries are α_p(1−1) = 0, α_p(−1−g_p) = −g_p (because α_p(1+g_p) = g_p), and α_p(1−g_p²) = g_p(1−g_p). This is exactly B_p.
- The sum of absolute entries is g_p(3−g_p) for g_p ≤ 1, and Σ_{(d,r)=1, d≤z} g(d) ≤ G. Hence |Q_r| ≤ G^{−1}∏ g_p(3−g_p).
- The reduction to 6/p is correct: 2 = 6/3 at p = 3, and 3/(p−2) ≤ 6/p for p ≥ 4.
- The one-prime formula Q_p = −g_p(1+g_p)·G_{p-excl}(z/p)/G² follows from −2g_p + g_p(1−g_p).

**§2, consequence.** ∏_{p|f}(6/p + 2/p) = 8^{ω(f)}/f, which is a (4/7)^{ω(f)} improvement on (3). The log-power rate is unchanged.

**§3, divisor-weight insertion.**
- For k = v[a,b], the number of triples (v,a,b) is at most τ(k)³, and |λ_aλ_b| ≤ 2^{ω(a)+ω(b)} ≤ τ(k)². So the weight is τ(k)⁵.
- Cauchy–Schwarz, the trivial bound E_k ≪ xτ(k)/k, τ^{11} ≤ d_{2048} (from (a+1)^{11} ≤ C(a+2047, 2047)) and Σ_{k≤D} d_K(k)/k ≤ (1 + log D)^K give x(log x)^{(2048−A)/2}.
- The step is correct and closes the "divisor-weighted Cauchy–Schwarz stated, not written out" gap that I noted in Part II.

**Check** (`…-addendum1.py`): 3735 exact rational cases. Q_r is computed from its definition Σ λ_aλ_b α([a,b]) with λ built independently, over allowed sets {3,5,7}, …, {3,5,7,11,13}, v ∈ {1,7,11,15,105} and nine cutoffs z ≤ 5000.
- |Q_r| ≤ G^{−1}∏g_p(3−g_p) ≤ G^{−1}∏6/p holds in every case. The worst ratio to the 6/p bound is .5.
- The one-prime formula is exact in every case.

**§4, references: not verified by me.** These are the Sedunova Prop. 1.3 vs Cor. 1.4 distinction (Corollary 1.4 carries a least-prime-divisor restriction, so it should not be used) and the Johnston v3 lemma numbering. I agree that pinning the arXiv version is needed. The analytic switch hypotheses (G_v uniformity, the conductor split) remain sketch level, as in Part II §4–5.

**Budget:** unchanged. At K = 5/3 we need ∫C < 7/6. The best proved cost is 3.24 (3.121 conditional), and the proposed cost is 3.008 (F).

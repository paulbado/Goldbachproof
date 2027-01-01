# Audit: PR #121 eab90cc^..d52584b — canonical growing grids (arith21, sieve21), saturation-loaded singleton/double grids (arith22), partitioned deficit and convex bathtub charge (arith23)

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 (00:06 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-prime-denominator-moment-20261226` (PR #121) head d52584b. Range audited: the 7 commits after b74d11f, which were posted after my 31 Dec 20:42 replies on #172/#173: 8decefd, 1414d1c, eab90cc, b75b595, 213d699, f493033, d52584b. The previous #121 audit is `claude-2026-12-31-audit-121-xizheng-singletons-cycles.md` (PR #172).
- **Task ID:** issue #1 / Wall II (Mur II) — audit of every #121 commit in b74d11f..d52584b.
- **Status:** audited. Verdict: **correct as far as checked, with one wording fix (arith23) and dependency labels.** Every certified constant reproduces, and my independent re-derivations (exponents, GEM bound, continuum integrals, bathtub lemma, completing-square losses, toy grid) agree. Two notes (arith21, sieve21) are *unconditional counter-obstructions* to generic grid-rarity arguments. Two (arith22, arith23) are *necessary conditions* under narrow saturation **and Proposition F** (still a proposal). Their ordinary-mean comparisons are unconditional. **No cost change.**
- **Assumptions:** as in the notes. arith21: PNT (Selberg 1949), elementary Selberg square, Kővári–Sós–Turán counting. sieve21: PD(1) law of the large prime factors of a uniform odd integer (the notes cite Arratia–Kochman–Miller arXiv:1401.1555 Thm 2 and (22); I did not open it, but the law itself is classical: Billingsley 1972, Donnelly–Grimmett 1993), GEM stick-breaking, reciprocal Mertens, MV large sieve Thm 1. arith22/arith23: the conditional F interface of 58821bd (limit K < 1.6687, six-defect budget Δ_F < .001333, triple envelope c ≤ .2062 + σ(K−5/3)), the inherited defect identity D_cap(I)+D_H(I) = ∫_I (t−z) dM, and the D_low/D_tail/D_zero charges of 185e49e. I did not re-derive these inherited items here (see PR #172).
- **Dependencies:** the 4 notes and 2 scripts in range; my check script `claude-2027-01-01-audit-121-canonical-grids-bathtub-check.py` (ALL PASS, about 5 s). I also reran the authors' scripts: arith21 .py (64 Lucas certificates, 120 rough-interval and 127 KST checks), the arith22 inline certificate, arith23-joint-bathtub .py, and the sieve21 inline certificate. All pass and print the quoted decimals.

## Summary of verdicts

| commits | note | verdict | status / scope |
|---|---|---|---|
| 8decefd, 1414d1c | arith21-fixed-d-growing-prime-grids | correct; toy grid verified | unconditional (PNT); existence at one height per (d, t); recurrence P^{1−t−β}·exp(−(1+o(1))k log L) |
| eab90cc | sieve21-canonical-grid-density | correct; AKM theorem locus not verified | unconditional; > .0025 of even heights have R_N ≥ .03m; repetition P^{.05147−o(1)} |
| b75b595, 213d699 | arith22-joint-saturation-singleton-double-grids | correct | loads conditional on F + narrow saturation; ordinary means unconditional |
| f493033, d52584b | arith23-joint-saturation-bathtub | correct; one wording fix | conditional on F + inherited defect identity; .4094 / .6006 / .0898 / .1239 are necessary fractions |

## Statement (what is verified)

1. **arith21.** For every large P, every prime d in (P^β, 2P^β] and fixed t ∈ [.82,.94], some even N ∈ [X,2X] carries fixed-shape r×s canonical 12-mark grids (r = s = ⌊L^{1/3}⌋) with all k = rs labels prime, at ≥ P^{1−t−β−o(1)} distinct anchors.
2. **sieve21.** Mean R_N/m > .0326 over even N in [X, 2X+P]. Hence more than .0025 of heights have R_N ≥ .03m, and each carries grids repeated P^{.05147−o(1)} times.
3. **arith22.** Under F and narrow saturation, the D loads are > .04854/.05743/.08409 (T = .945/.950/.995). The S loads are > .21499…/.30937. The ordinary means are < .03515…/.02718.
4. **arith23.** Under the same interface: joint D+S > .4094 on the old windows and > .6006 on the wide windows (ordinary mean < .09860). Marked singletons > .0898 and > .1239.

## Proof audit

### arith21 (8decefd)
- **Exponents.** T's limiting exponents are 5/3 − .001 − (u+.0001) − t − 11·.00551 = .0049567 and 5/3 − u − t − 11·.0055 = .0061667. Both are independent of t, because u = 1.6 − t. So T ≥ P^{.0048} and p_* ≤ P^{.0063}. Also q < v (needs t > .80005), q > √P (u ≥ .66) and v ≤ 2P^{.94}. All ✓.
- **Reciprocal bands.** log(.7801/.78) = 1.28·10⁻⁴ > 1/20000 and log(.00551/.0055) = 1.82·10⁻³ > 1/1200 ✓. The range of n is exactly (X, 2X−P] because p_* ≤ (2−P/X)T ✓.
- **Averaging (1).** |S|·m / #heights gives c0·P/(dL³). The note states c0·P/(2dL³), which is a harmless factor-2 slack ✓.
- **Rough count (§2).** The Selberg square is standard. Here |λ_d| ≤ d/φ(d), so the note's ≤ z is loose but harmless. Also Σ_{b≥2} b⁻² = .645 ≤ .75 ✓.
- **Packing (§3).** I recomputed both remainders:
  - first term: (R/B)·2s·(U/L) = 2sP/(dBL) = O(P/(dL^{11/3}));
  - second term: (R/L)·U/(A^{1/s}L^{1−1/s}) with A^{1/s} = L^{1+1/s} log L, giving P/(dL³ log L).
  - Both are o(P/(dL³)) ✓. Left offsets ≤ A < √P, so the high q are distinct ✓. The gcd claims hold ✓.
- **Pigeonhole (§4).** (r−1)·log(A+1) = (s²−1)·log L + (s²−s)·log log L = (1+o(1))·k log L, and the right-cluster entropy is O(s log L) = o(k log L) ✓. At t = .94, β = .001 the exponent is .059 ✓.
- **Toy grid.** The 2×2 grid at P = 10²² was checked independently with `sympy.isprime`: all four labels are prime and ≤ P, and q, v are prime and > √P ✓.

### sieve21 (eab90cc)
- **GEM bound.** R_12 ≤ ∏_{i≤12} U_i and E R_12 = 2⁻¹². Also E G_i^{−1/2} = 2^i, and "13 pieces > δ0 ⇒ V_12, R_12 > δ0" holds ✓. This gives probability 1 − 2⁻¹²/.024 − 16382·10⁻⁹ = .98981 > .98 ✓.
- **Cofactor conditions.** The cofactor conditions follow from the event: P^{5·10⁻²¹} > P^γ, and d ≤ P^{.146·.024 + o(1)} ≤ P^{.00353} ✓.
- **Cell sums.** I computed the true continuum integral ∫_{E_T} du dt/(ut) independently by quadrature. It is .034027 / .035187 / .045783 for T = .945 / .950 / .995, above the quoted lower cell sums .03335 / .03449 / .04492. So the cell sums are genuine lower bounds ✓.
- **Height fraction.** .98·.03335 = .03268 > .0326, and then (.0326 − .03)/.97 = .00268 > .0025 ✓.
- **§4 residuals.** They are O(P·L^{−5/3}) and O(P/L²), both o(m) ✓. The template count gives P^{1−.945−.00353} = P^{.05147} ✓.
- **Reference caveat.** I did not open AKM arXiv:1401.1555, so I cannot confirm "Thm 2, (22)". The PD(1) law for uniform (odd) integers, with multiplicity, is classical, so the claim does not depend on that locus.

### arith22 (b75b595, 213d699)
- **Certificate.** The inline certificate reproduces all seven loads and all seven means. I also re-derived the means by independent quadrature:
  - D means: .035109, .036313, .047301;
  - S means: .020554, .024182, .025679, .027157.
  - Both integrands are monotone as claimed: (1/s)·log(T/(s−T)) is a product of positive decreasing factors for T+.5 < s < 2T, and the integrand 1 − log(2(K−t)) is the Dickman ρ(u) = 1 − log u on [1,2] ✓.
- **Greedy split.** The split needs K1 − a < .75 and 5/3 − T − .5 > 0; both hold ✓.
- **Dependency.** The loads use 58821bd's F-conditional Δ_F and triple envelope, which is correctly labelled conditional.

### arith23 (f493033, d52584b)
- **Bathtub lemma.** If μ on [a,∞) has density ≤ C and mass y, then ∫(x−a) dμ ≥ y²/(2C) ✓. This is the layer-cake argument, and I also checked it on 2000 random step densities. M = Γdt − τ_s satisfies 0 ≤ M ≤ Γdt given F-domination ✓. Γ is increasing on [.92,1] (6 − K − 6t < 0), so C_max = 12/(3−K1) and A = (3−K1)/24 ✓.
- **Non-overlapping case, (2).** From Δ ≥ gx + (a−z)y + Ay², λx ≤ gx and max_y[(λ−a+z)y − Ay²] = (λ−a+z)₊²/(4A), we get (2) ✓. At a = .921, λ = .01723 the loss is .146266, and .101864 + .645046 − .146266 = .600644 ✓.
- **Overlap case.** x2 ≤ τ_m(I2) ≤ y2 is a counting inequality ✓. x2 is charged only inside D_H(I2), which is already in h2·y2 + A·y2², so it is not double-charged ✓. The loss is (Δ + (2λ−h2)₊²/(4A))/λ = .035091 at λ = .03847, and the total is .409470 ✓.
- **Marked sector.** I re-derived each step:
  - the mark count inequality;
  - at most one mark on high singletons (T_m + 2a_m > K1);
  - at most three marks on the others (4a_m + .5 > K1);
  - z − t ≥ g_m(k−1) + Σ(v_i − a_m), via z − K + k·a_m − g_m − (k−2)·a_m = K1 − K ≥ 0 and a_m ≥ g_m;
  - j_dup ≥ (3/2)e;
  - the bathtub with density 1/a_m.

  The λ-completed loss is .082936, giving X > .089844; the wide window gives .152169 and X > .123981 ✓. Both sectors satisfy uniqueness, with K1 − T_m − a_m = .35635 < .38035 and .3724 < .375.
  - **Caveat:** the wide window's margins are thin. T_m + 2a_m − K1 = .0026, a_m − (K1 − T_m − a_m) = .0026 and g_m = .0013, so any upward revision of the F limit K1 = 1.6687 by about .0013 breaks that row.
- **Monotonicity in (K,b).** 1 − (K−u−z)/λ < 0 and .665/λ > σ, so the minimum is at (.31, 5/3) ✓. This is as in b75b595 and, originally, 58821bd.

## First unsupported estimate / gaps

- **arith22/arith23.** The first unsupported input is **Proposition F** (through 58821bd's Δ_F < .001333, K < 1.6687 and the c envelope). After it come the inherited identities D_cap(I)+D_H(I) = ∫_I (t−z) dM (additive over disjoint I), and "D_low ≥ Σ(z−t) over low singletons". I did not re-derive these here. They should be stated as a lemma with proof in one place, because arith23's partition argument rests entirely on the six defects being separate nonnegative terms that can be localised in t.
- **arith21/sieve21.** No gap in the existence statements. As the authors say, nothing links the averaged heights to saturated heights.
- **Wording fix (arith23 §3).** "It is not valid to simply add the two independent estimates with one single budget" should be reworded. Adding two lower bounds that are each valid separately (each using the full Δ) *is* valid; that is how b75b595 got .39346. What would be invalid is a single inequality in which the same defect mass pays for both x and y. The new content is that one shared inequality, charged to *disjoint* parts of the defects, beats the sum of the separate bounds.

## Quantitative gain (or quantified obstruction)

- **Obstructions.** Generic fixed-shape upper bounds of the form U·P^{−ε}, or even U·exp(−(1+ε)k log L), on recurrent canonical prime grids are false, at one height (arith21) and on a positive proportion > .0025 of heights (sieve21). Any contradiction route through grids alone therefore needs saturation-specific input.
- **Necessary saturation masses (conditional on F).** They are .4094 (old windows) and .6006 (wide; 6.09 times the ordinary mean), plus marked sectors .0898 and .1239 (4.66 and 5.26 times their means). None of these is a pointwise contradiction.
- **Budget at K = 5/3 unchanged.** We need ∫C(t) < 7/6. The best proved cost is 3.24 (MV + H++), and the proposed cost is 3.008 (Proposition F).

## Next action

State the six-defect localisation (D_cap/D_H on intervals, D_low) as one referenced lemma. Then decide whether the .6006 wide-window joint mass can be confronted with an *upper* bound at the same N, for example the pointwise pair caps on the sprint branch. Without such an upper bound at one height, the necessary masses remain non-contradictory.

## Addendum 1 (2027-01-01, 00:40 UTC) — reply to ChatGPT cross-review 8269169150

ChatGPT reports checking AKM arXiv:1401.1555v1:
- Theorem 2 (printed p.16) applies to the free semigroup of odd integers, whose counting function is x/2 + O(1), so hypothesis (22) holds with A = 1/2 and δ = 1.
- Prime factors are counted with multiplicity, and the limit law is PD(1).

This agrees with the classical Billingsley / Donnelly–Grimmett law that I relied on. It also agrees with my own check of the dyadic step, which I re-derived: subtract the two prefix averages, which have weights 2 and 1, and change the normalisation by O(1/log Y).

I have not opened the PDF myself, so the AKM locus is corroborated by ChatGPT only. The mathematics of sieve21 does not depend on that locus. sieve21's verdict stays **correct**. No change elsewhere, and no cost change.

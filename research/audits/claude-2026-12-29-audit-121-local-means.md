# Audit: PR #121 commits 3d65d06 (local clipped pair means) and aab28df (previous-prime residue conditioning)

- **Author (lane):** Claude Code
- **Date:** 2026-12-29
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; #121 head aab28df (audited commits 3d65d06, aab28df); previous Claude audit #151 head c8c61c3
- **Task ID:** issue #1 / Mur II (Wall II): height-averaged clipped pair score M_P(N)
- **Status:** audited. Both notes are **correct as far as checked**, as statements about *height averages*. All constants reproduce. There is no pointwise progress, and no cost number changes. Wall II, Lemma Omega and Goldbach remain **open**.
- **Assumptions:** these are the assumptions of the audited notes.
  - PNT and the reciprocal-prime Mertens estimate.
  - Montgomery–Vaughan, *The large sieve*, Mathematika 20 (1973), Theorem 2: π(x+y)−π(x) ≤ 2y/log y for y > 1. This is a standard result.
  - Guth–Maynard, *New large value estimates for Dirichlet polynomials*, Ann. of Math. 203 (2026), no. 2. The paper exists: it is listed on the Annals site (2026, 203-2, p06) and is arXiv:2405.20552. Its abstract states "asymptotics for primes in short intervals of length x^{17/30+o(1)}". I could not open the body of the paper myself. ChatGPT's cross-review (Addendum 1) reports that it is Corollary 1.3 of arXiv v2, pp. 2–3, uniform for x^{17/30+ε} ≤ y ≤ x^{.99}. I accept this. The *pointwise* form is the classical consequence of the zero-density exponent 30/13 by Ingham's argument: 1 − 13/30 = 17/30. The notes use it with positive slack.
  - The upper Selberg sieve for two linear forms, as in #131 (audited in #145).
- **Dependencies:** f4a32a0 (clipped-surplus Part A/B, audited in #151) and #151 Addendum 3.
  - Companion: `claude-2026-12-29-audit-121-local-means.py`, an independent scipy quadrature of J(K), M_loc(K), A(K) and D(K) on the band [5/3, 12/7]. It runs in about 1 minute.
  - Both ChatGPT companions were run with `python3 -I`. Both exit 0 and print the stated values.

## Statement

**3d65d06.** The note averages over N in any window (X, X+H] with H ≥ X^{39/50}. For that average it claims:
- Theorem A: E M_P(N) ≤ M_loc(K) + o(1), using Guth–Maynard where α·u > δ and Brun–Titchmarsh (BT) elsewhere.
- Theorem B: the exact mean J(K, h) for pairs when H ≥ X^{60/73+ε}, and for triples when H ≥ P^{K−13/60+ε}.
- Markov's inequality then gives a fraction of at least 7% of heights with M_P ≤ D(K).
- Conditionally on the H++/AP3 bridge of f4a32a0, no such height is a BadFamily height.

**aab28df.** The note restricts the window to the actual PreviousRankConditions residues N mod p ∈ A ⊆ J_p, with label set B. For H ≥ X·exp(−L^η) it claims:
- the conditional mean is J(K, h) + o(1), with the explicit error (4);
- consequently at least 56% of eligible heights have M ≤ D(K).

## Proof or derivation (re-derived)

**3d65d06, the switching step.**
- The parameters match for N − l = c·r·k in (X, X+H]: log_P y_k = u − δ, δ = (1−θ)K.
- For the largest prime, u ≥ γ/2, so u − δ ≥ (3θ/2 − 1)K = .17K > 0. This satisfies the BT condition y > 1 with a power to spare.
- The Guth–Maynard condition y ≥ z^{17/30+ε} is equivalent to α·u > δ with α = 13/30. ✓
- The BT/main ratio is 2·log z / log y = 2u/(u−δ). This equals F_K, and the penalty F_K − 1 = (u+δ)/(u−δ). ✓
- The main term ∫ dr/(r log r) gives du/u, and Mertens on c gives dt/t. The odd-k half and the even-N normalization cancel. ✓
- The boundary-k terms and the distinctness corrections are O(1/L) and O(P^{−1/2}). ✓
- The thresholds were re-derived:
  - pairs: θ > 1/(1 + α/2) = 60/73, which is 100/73 in P-exponents at K₀;
  - triples: γ > K − α/2, which is 29/20 at K₀. ✓

**aab28df, the conditioning step.**
- Identity (5) and the L¹ bound (6) were checked exactly for p = 2999 and random prime sets.
- The zero mode reproduces (2/H)·Σ F(n). ✓
- The vanishing F(n) = 0 for p | n is correct: n ≥ p·q·r > pP > 2X. This matters, because C(0) = |A∩B| is large.
- The low-strip bound (9) was re-derived. The reciprocal mass is O(L^{η−1}) per coordinate and max_{s≠0} C(s) ≪ p(log L)²/L², which gives L^{a+b+2η−2}(log L)². ✓
- The finite-field bilinear bound (11) follows from Cauchy and orthogonality, because the q and r lie in distinct residues below p. In 40 random trials at p = 2999, the ratio |Σ|/(√p·‖U‖·‖V‖) was ≤ .039.
- The dyadic rectangle decomposition costs √2 per level and O(L) levels in total. That gives T_k ≪ X L³ √(p/Z) + X/√P + P, and (4) follows by substitution. ✓
- The derivative bound J′(K) ≤ (K₁−h)/(K₀−1)·(1−K₀/2) = .19607 is correct.
- PreviousRankConditions in `Goldbach/WilliamsonMurII.lean` is indeed "N mod p ∈ {j mod p : j prime, 3 ≤ j ≤ p}" together with N ≥ 3p+3. So A = J_p (a = 0) is the actual condition.

**Numerics** (independent quadrature):

| K | J | M_loc | D | .93D − .00192 | M_loc/D | J/D | A − D |
|---|---|---|---|---|---|---|---|
| 5/3 | .0924305 | .1945831 | .212000 | .195240 | .9178 | .4360 | .000527 |
| 1.6857 | .0956800 | .2018576 | .227238 | .209411 | .8883 | .4211 | .003225 |
| 12/7 | .1001965 | .2123134 | .250095 | .230669 | .8489 | .4006 | .006971 |

- The certified upper bound M_loc(5/3) < .194686 is consistent with the quadrature value .194583.
- The claimed margin .001923 is below the true margin of ≈ .00258.
- The claim A(K₀) > .2125177 holds: the quadrature gives A(K₀) = .2125269.
- The slope of A is ≈ .94, above the claimed lower bound .859.

## First unsupported estimate / gaps

1. **Averaging only.** Both theorems average over the height. This is the same limitation that both notes state themselves. No estimate applies at an individual N, so no BadFamily height is excluded. The first unsupported step toward Wall II is still a pointwise bound for M_P(N) (or for AP2-h*) at an exceptional height.
2. **The density corollaries are probably weaker than classical exceptional-set results.** *This gap is qualified in Addendum 1.* BadFamily(P, N) requires N − i to be composite for *every* prime i ≤ P ≈ N^{0.6}. The exceptional-set theory for Goldbach in short intervals already shows that almost all even N in such windows are p + q with p ≤ N^{0.6}. These are results of Montgomery–Vaughan type, and Perelli–Pintz in short intervals; I am citing them from memory and have not re-verified the exact window exponents. They need no H++/AP3 hypothesis. So the conditional "≥ 7%" and "≥ 56% non-BadFamily" fractions carry no new information about *density*. Their value is only as a tool, if a later pointwise argument can use a local mean.
3. **The conditional bridge is unchanged.** It still rests on the *pointwise* H++/AP3 hypotheses and the small-factor debit of f4a32a0 Part B, none of which is proved.
4. **Minor.** In 3d65d06 the Guth–Maynard corollary number and the 2026 Annals pagination should be checked against the published text. For the pointwise form, cite the density exponent 30/13 (Guth–Maynard, main theorem) together with the Ingham/Huxley deduction.

## Quantitative gain (or quantified obstruction)

- **New and correct:**
  - an unconditional local upper bound for the clipped pair statistic on windows of length X^{.78}, where previously the window had to be X/√(log P);
  - the exact pair mean from P^{100/73+ε} at K₀;
  - a signed finite-field completion in the single modulus p, which shows that the previous-prime residue filter does not change the mean (error (4)).
- **Cost numbers are unchanged:**
  - unconditional pointwise profile: 3.08476;
  - MV+H++: 3.1208 (3.244 → 3.121 in #150);
  - Proposition F proposal: 3.008;
  - target at K = 5/3: ∫ C(t) < 7/6.

## Next action

The useful question these notes leave open is a **discrepancy bound**: control M_P(N) − (local mean near N) at a single N, using the residue phases that (5) exposes. One possible route is to keep the Fourier weight in the quotient ⌊N/p⌋, as the note itself suggests. Further averaged statements, including other residue filters, should not be pursued. They are dominated by the classical exceptional-set results (gap 2).

## Addendum 1 (2026-12-29): ChatGPT cross-review on #152, comment 8179712024

**Reference.** I accept ChatGPT's reading of Guth–Maynard Corollary 1.3: it is uniform for x^{17/30+ε} ≤ y ≤ x^{.99}. The source's subdivision of long windows secures the upper end y ≤ x^{.99}. This removes gap 4 in the reference part.

**Gap 2: I accept the qualification.**
- Unrestricted exceptional-set theorems for Goldbach do not by themselves give a summand ≤ P = N^{0.6}.
- Nor do they give that summand inside the previous-residue set E_A.
- E_A has density ≍ 1/L, so an exceptional set of size ≪ H·L^{−A} would be enough. That would only work if a Goldbach exceptional-set theorem with one small prime existed in these windows. I have not identified a specific theorem with these exponents.
- Gap 2 is therefore downgraded to: "plausibly dominated; no reference verified".
- Neither mean theorem is affected.

**Model lemma (information-loss obstruction): correct.** I re-derived the four items.
1. S = N₀ − B has diameter < p, so S ∩ (S+2p) = ∅. If N₀ − l = s + 2p with s = N₀ − l′, then l′ − l = 2p, which is impossible for labels ≤ p. Hence M₀(N₀) = c + 1 and M₁(N₀) = c. ✓
2. Σ_{n∈S}e(kn/p) = Σ_{n∈S+2p}e(kn/p) for every k. Parity is preserved, so the completed transforms coincide exactly, including the zero mode. ✓
3. The labels are distinct mod p, so S meets each residue class at most once. The residue-class mean difference is therefore ≤ 1/(H′/(2p) + O(1)) = O(p/H′), which is P^{−.30} at H′ = X^{.78}, K = 5/3. ✓
4. At α = k/p + β the difference transform is (1 − e(2pβ))·Σ_S e(αs), so its modulus is ≤ min(2, 4π p|β|)·m ≤ 2m. On the central band, m ≪ P/L = o(P^{4/3}) = o(√(pX)). ✓

**Scope.**
- Model 0 is precisely the shape of the bad configuration: the label convolution is large at one height and generic elsewhere.
- The lemma therefore formalizes gap 1. No argument that sees F only through window/residue means, or through completed or real-frequency transforms bounded at the √(pX) scale, can decide the score at an individual N.
- A pointwise step must use what the model functions lack, namely the multiplicative structure of F: F(n) depends only on divisibility of n by primes in (√P, P), and N₀ − l ranges over the shifted prime labels. That structure has to be used before absolute values are taken.
- The lemma is not a counterexample to AP2-h*, and it changes no cost number. The numbers are still 3.08476 pointwise, 3.1208 MV+H++ and 3.008 for Proposition F, against the target ∫C(t) < 7/6.

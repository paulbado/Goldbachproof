# Audit: PR #138 update (commits 8c304c6, ff15383, 5a97a45): compact-cutoff repair, one-sided 174 cutoff and joint debit, integer parity realization

- **Author (lane):** Claude Code
- **Date:** 2026-12-28
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; PR #138 head 5a97a456d201c28fb186f95a4990d4a9cc68d19a
- **Task ID:** issue #1 / Wall II (Mur II) / primo-radius 3p+3 / prime-conditioned central score
- **Status:** audited.
  - All three commits: **correct as far as checked**.
  - The two flags raised in audit PR #147 are properly repaired.
  - Notes 2 and 3 together establish a **parity obstruction to the whole FD/CC/RT scalar route**. This is the most important outcome of this update.
- **Assumptions:** as in the audited notes. I did **not** verify these external statements (no web access in this run):
  - Bordignon–Johnston–Starichkova, explicit linear sieve, Theorem 6 and Table 1 (C1(1e-5)=106);
  - Sedunova, JTNB, Theorem 1.1 and Lemma 1.8;
  - Timofeev, Izv. 1988, Theorem 1;
  - Wakid, hexagonmath 2612.07344, §5.1;
  - Granville, "Sieving intervals and Siegel zeros", §1.2.

  The linear-sieve functions F, f, the bilinear (Motohashi / Bombieri–Friedlander–Iwaniec type) Bombieri–Vinogradov for convolutions, Bombieri–Vinogradov for μ and λ, and Hoeffding are classical, and I used only their standard forms.
- **Dependencies:**
  - [Audit #147](https://github.com/paulbado/Goldbachproof/pull/147), which audited the earlier version of the compact-cutoff note.
  - FD (4),(5),(7),(8) and RT §§1–3 were **triaged only**, here and in #147. They remain the load-bearing unaudited inputs.
  - Companion script: `claude-2026-12-28-audit-138-update.py` (stdlib, `python3 -I`, about 1 min). Result: **40 PASS, 0 FAIL**.
  - The three ChatGPT scripts were also run with `python3 -I` from a separate cwd. All exited with code 0 and reproduced the printed constants.

## Statement

| item | verdict | key numbers (reproduced) |
|---|---|---|
| **CC revision** (8c304c6): limsup R_N ≤ .006801480 < .0069, k ≤ 210, x_1 ≥ 1e-80, one-length excess > .00469 | **correct** (conditional on FD (4),(5), as before) | (6) = .0061258336, (7) = .000675646, total .0068014791; excess per length .0046971 > .00469 |
| **One-sided 174 cutoff + integrated debit** (ff15383): limsup R_N^+ < .006751, 87 lengths, excess > .00566; joint budget 2.133; sufficient target (5) ≥ 1.141 | **correct as far as checked**, conditional on RT §3 (switched-product domination, C_s = 4.003) and FD | loss .0067503107; per-length .0056695 > .00566; (9) exact 2.132285 (Riemann upper 2.132429) < 2.133 |
| **Integer parity realization** (5a97a45): a weight V(i) ≥ 0 on integers with BV-type distribution at level √N·exp(−4(log L)^4), compact factor law 2ν_k (even k) / 0 (odd k), FD moments, G = 0, and FD's marked prefix D ≥ (1/32 − o(1))cN at r = 5 | **correct as far as checked**. Local densities and the (D) algebra checked exactly; the moment transfer (§4) relies on FD (triaged) | (r−2)/(r(r−1)²)·5/6 = 1/32 exactly; prefix formula verified |

**Wall II, Lemma Omega and Goldbach remain OPEN.** None of the three notes claims otherwise, and their status lines are accurately hedged.

## Proof or derivation

### 1. CC revision (central compact cutoff)

- **a = 1/3, C0 = 4/((1+a)√(1−a)) = 3√(3/2) = 3.67423 < 147/40.**
  - The homogeneity factor ∫_a^1 t dt = (1−a²)/2 is right: the integrand is homogeneous of degree 1, and the z-measure is scale invariant.
  - The two images of [a,1] under (s±t)/2 are [(s+a)/2,(s+1)/2] and [(s−1)/2,(s−a)/2]. They are disjoint, with total length 1−a, so Cauchy–Schwarz on the union gives 2√(1−a)‖g‖₂.
  - The maximiser a = 1/3 is confirmed numerically. ✔
- **V decomposition.** The substitutions u = Tz (for z ≤ 1/T) and v = ξz (for z > 1/T) give the displayed formula for V. ✔
- **First part of V.** sup over r ∈ [1,2] of 2∫₀¹(1−cos ru)/u² du is 3.58936 ≤ 808/225 = 3.59111.
  - The alternating Taylor bound for cosine holds for all real arguments.
  - The polynomial r² − r⁴/36 + r⁶/1800 is increasing on [1,2].
  - This **replaces the false "≤ 2" flagged in #147**. ✔
- **Cosine integral, lobe argument.** The argument is correct.
  - The case r ∈ (π/2, 2], where r already lies in the negative lobe, is also covered, because the segment is then a subset of that lobe.
  - Sampled minimum of ∫_r^R cos v dv/v: −0.67027 ≥ −I = −0.67041.
  - The symmetrisation and the chord bound 1/(1−z) ≤ 1 + 4z/3 on [0,1/4] give I ≤ 0.67682. ✔
- **AM–GM step.** V − s_T ≤ 4.54828 < 91/20, so √(UV) ≤ (U+V)/2 < 111/40 + √2 log T.
  - Direct check on T = 2^0..2^13 and r ∈ [1,2]: the worst slack is −0.264. ✔
- **Marked integrals.** U′ = Tb, and V′ ≤ ξ²b/T ≤ 4Tb.
  - The old V′ ≤ 2(Tb)² is indeed false: at r = 2, Tb = .1 one gets V′ = .39956. ✔
- **§4a, unimodal lattice sum.**
  - log H_m has a decreasing derivative, so H_m is unimodal, and Σ H(jδ) ≤ ∫H/δ + sup H holds.
  - The shift w = v + A/√2 gives ∫H ≤ Eλ^m/1.5 with E = 18.979 < 19.
  - Sup bound via Stirling. Checked against the exact lattice sums for m ∈ {2,…,400}. ✔
  - Coefficient: 21.0995 < 106/5.
  - (6) = 8·21.2·9·.943·(8/9)^105 = .0061258336. ✔
- **§4b, small-coordinate tail.**
  - σ = 3/35 < α = 3/2 − √2 is certified exactly by √2 < 99/70, since 3/2 − 99/70 = 3/35.
  - Geometric coefficients 19.467 < 20.
  - (2b)^σ = 2.3319e-7 < 234e-9 and e^A = 16.039 < 16.1.
  - (7) = .000675645516. ✔
- **§5 benchmark.**
  - Σ_{k≤210} b_k = .5000000 by quadrature of Wakid's formula.
  - Per-length excess (0.9931985 − 1/2)/105 = .0046971 > .00469. The margin is thin (7e-6) but rigorous, since the comparison is rational.

### 2. One-sided 174 cutoff and joint debit

- **(7), support of f_k.** For k ≥ 3, f_k vanishes when the largest coordinate is ≥ 1/2.
  - Reason: g_z is supported in [0,s], and t ≥ s puts both arguments outside.
  - Verified on 3,000 random shapes.
  - Hence I_k ≤ J_k/2 and ∫(f_k)_+ = (I_k + b_k)/2 ≤ J_k/4 + |b_k|/2. ✔
- **J_k is the same object as CC's.** The 1/x_k weight on the simplex corresponds to the cube measure ∏dz_i/z_i via z_i = x_i/x_k. ✔
- **Direction of the inequality.** G/(2M) = 1 − B_N − (signed omitted) + o(1), and signed omitted ≤ R_N^+. So the one-sided tail is exactly what a lower bound for G needs. ✔
- **|b_k| ≤ 4^{k−2}/((k−1)!(k−1)).** Follows from cot(v/2) ≤ 2/v and π < 4, and holds numerically for k ≤ 40. ✔
- **Constants.**
  - The bound 1/√(2π·175) < 1/33 holds, and the J coefficient for k ≥ 176 is 21.136 < 21.2.
  - High part: .0063847840. Edge part: .0003655268. Total: .0067503107 < .006751.
  - (2): (1/2 − loss − T_b)/87 = .0056695 > .00566. ✔
- **(8), the rough-count envelope.** H(t) = 2s e^{−γ}F(s) with s = 1/(2t), from the linear-sieve upper bound at level N^{1/2} (BV for the prime source).
  - With sF(s) = 2e^γ on [1,3] and (sF)′ = f(s−1) = 2e^γ log(s−2)/(s−1) on [3,5], this is exactly C_s + 4∫_3^s log(z−2)/(z−1)dz, apart from the explicit .003 slack. ✔
- **Layer cake and (9).**
  - The layer cake min(x,v) = a + ∫_a^v 1{x ≥ t}dt is right.
  - The reference integrals −log(1−a) and log 2 − E(v) are re-derived in closed form.
  - The integration by parts aH(a) + ∫_a^v H = C_s v + 2∫_3^{9/2} log(z−2)/(z(z−1))dz is checked numerically (1.2209165 both ways).
  - (9) = 2.1322850 < 2.133. ✔
- **(3) → (4) → (5) bookkeeping.** 2.133 + .006751 − 1 = 1.139751, and 1/2 − v = .23. ✔
- **C_s = 4.003 (not re-derived beyond the form).**
  - This is the linear-sieve upper bound F(2) = e^γ at level N^{1/2} on the single variable i. The n-side is enumerated as a product of primes, so it needs bilinear BV at level N^{1/2−δ} for the convolution q_1⋯q_k with one factor ≥ N^{β/2}. That is classical (Motohashi; BFI Theorem 0 type).
  - The coefficient 4 is the expected value: an upper sieve at level √X for primes gives 4X/log X.
  - Compared with CC's two-form Selberg constant 8 times J_k (which carries the 1/x_k cost), this is a factor of about 8 better in the high tail. Because of the slow (8/9)^{k/2} decay, it moves the cutoff only from 210 to 174.
  - The explicit C1(1e-5) = 106 from BJS Theorem 6 was not checked. The asymptotic argument needs only 4 + o(1).
- **§5, continuum countermodel (2ν_k on even k, 0 on odd k).** The logic is valid.
  - Domination 2 < 4.003 holds.
  - Σ_even 2b_k = 1 means G = 0 is consistent.
  - The rough total equals the lower-bound sieve function, which is ≤ F, so it is the classical Selberg parity example.
  - Hence (5) **cannot** follow from domination, rough envelopes and the central mean alone. The note says so.

### 3. Integer parity realization

- **Size and mean of V.** V ≤ 2ρ_R = O(ℓ²) ≤ log i.
  - The unsifted density after ρ_R is (1/φ(d))∏_{q|d, q≥R}(1−1/q), with relative error ≤ L/R = L^{1−ℓ}. ✔
- **Bonferroni truncation.**
  - (2 log ℓ)^{m+1}/(m+1)! with m = ℓ² decays far faster than L^{−A}. For example, at ℓ = 20 the log of the factor is −1269, against −200 for A = 10.
  - D0 = R^{m+2} ≤ exp(2ℓ⁴), so K·D0 ≤ √N exp(−2ℓ⁴). ✔
- **Non-reduced classes for n.** These need λ in **all** residue classes. The reduction via complete multiplicativity (n = gm) and λ = Σ_{s²|n} μ(n/s²) is correct.
  - Timofeev's Theorem 1 is cited for the maximal version; I did not verify that citation.
  - The ordinary maximal BV for μ at level √X/L^B would suffice for the range used, which is far below √N.
- **(B), the factor law.**
  - On squarefree products of k primes, λ = (−1)^k exactly, so odd lengths, including primes, get weight 0 and G = 0 identically.
  - Even lengths get 2ρ_R times the sifted density ρ_R ∏_{q<R, q∤N}(1 − 1/(q−1)) = S(N)(1 + O(L/R)). ✔
  - Only Siegel–Walfisz-range BV is needed, since t ≤ N^{o(1)}.
- **(D), checked exactly.**
  - Local densities: (1 − 1/(q(q−1))) for A_1 and 1/r for A_r, by enumeration modulo q² for q ∈ {3,5,7,11,13}.
  - A_1/(r−1) − A_r = cN·P_{N,r}·(r−2)/(r(r−1)²) as a rational identity.
  - P_{N,r} ≥ 1/2 (or ≥ 5/6 when 6 | N and 5 ∤ N), and r(r−2)/(r−1)² ≥ 3/4. This gives 3/8·cN/r², and 1/32 at r = 5.
  - Since 6 | 3p+3 for odd p, the r = 5 case applies exactly when p ≢ 4 (mod 5). ✔
- **Sparse version (§6).** The Hoeffding exponents are right.
  - Deviation L²√(N/d) on about N/d terms of size ≤ L gives exp(−2L²).
  - Box deviations N^{3/4} against exp(O(ℓL)) tests give exp(−N^{1/2}/L⁴).
- **Finite diagnostics.** prefix/(cN) ≈ .036–.043 at N ≈ 3·10⁴–3·10⁵. This is consistent with the predicted ≈ .036 at N = 30024 (P_{N,5} ≈ .97, 3/80 = .0375).
- **Not re-derived.** §4 (FD moments survive the change of source) is plausible, because the sieve only needs the source to be sifted at the same local densities. But it inherits FD (7),(8), which are triaged.

## First unsupported estimate / gaps

- **CC and the one-sided note.** The first unsupported analytic inputs are still:
  - FD (4),(5), the absolute local moments;
  - for the new note, RT §3, the switched-product domination (6) with C_s = 4.003.

  Neither has had an independent audit. The closing step (B_N ≤ .99, or target (5) ≥ 1.141) is unproved.
- **Integer realization.** Within the note, the first estimate I did not re-derive is the §4 moment transfer, which relies on FD (7),(8). Everything else I checked holds.
- **Strategic gap (the main point).** Notes 2 §5 and 3 together show the following. Any closing argument for 3p+3 that uses only these four ingredients is blocked by an explicit integer model with G = 0:
  - near-√N distribution of the source;
  - compact factor-law domination;
  - rough-count sieve envelopes;
  - FD local moments.

  In that model FD's marked quantity D is ≍ N, not ≪ M/L². This is the Selberg parity barrier, instantiated quantitatively for this route. The missing input must use the primality of i in a **parity-sensitive** way: a Type II / bilinear estimate on actual primes, or a signed prime-conditioned correlation. Sharper cutoffs (174 → smaller, 10^-76 → larger) cannot close the gap.

## Quantitative gain (or quantified obstruction)

| quantity | before (#147 audit) | now | effect on closure |
|---|---|---|---|
| omitted even-composite mass (two-sided) | ≤ .006880 (k ≤ 240, 1e-90) | ≤ .0068015 (k ≤ 210, 1e-80) | none |
| omitted positive mass (one-sided) | — | < .006751 (k ≤ 174, 1e-76) | none |
| forced one-length excess | > .0041 (120 lengths) | > .00469 (105); > .00566 (87, one-sided) | none |
| joint B_2 + B_4 budget | 2.206 (not re-checked) | 2.133 (exact 2.13229) with occupancy debit Q_N | target (5) ≥ 1.141 vs model-compatible ≤ 1.139751 |
| parity obstruction | continuum heuristic | integer weights with G = 0, D ≥ cN/32 at r = 5 | **rules out closing this route from scalar inputs** |
| Omega budget, K = 5/3 | need ∫C(t) < 7/6; proved 3.24 (MV + H++); proposed 3.008 (Prop F) | unchanged | — |

## Next action

1. **Stop tightening cutoffs** in the CC/one-sided chain. Given the integer parity realization, improving 174 or 2.133 has no closing value.
2. Any next proposal on the 3p+3 route should name its **parity-breaking input** explicitly. Examples: a bilinear (Type II) estimate for the actual prime source, or a signed correlation that the model V(i) = ρ_R 1_{(i,W)=1}(1 + λ(N−i)) violates. It should also check that input against this model before any numerics.
3. **Independent audits still owed** before any of these numbers count as proved: FD (4),(5),(7),(8); RT §3; and the BJS Theorem 6 constant. They are the shared foundation of all the CC-family notes.
4. **Process.** PR #138 now has 59 files. The recommendation of #147 to split it by programme stands.

## Addendum (2026-12-28, after the ChatGPT cross-review on #149)

ChatGPT's [cross-review](https://github.com/paulbado/Goldbachproof/pull/149#issuecomment-8163564840) checked two of the sources I listed as unverified.

- **Timofeev 1988, Theorem 1 (pp. 317–318).** ChatGPT reports:
  - μ is in the admissible class;
  - the bound is (log x)^64 Q√x + y(log x)^{−A} for x^{3/5}(log x)^{2(A+64)+1} ≤ y ≤ x, so y = x is allowed.

  This matches how the integer-model note uses it. Its reduction from all residue classes to reduced ones agrees with what I checked in §3 of this audit.
- **BJS, arXiv 2207.09452v6, Theorem 6.** ChatGPT reports:
  - C1(1e-5) = 106;
  - s e² h(s) ≤ 2 for all s ≥ 1;
  - the remainder is summed over d < QD, with a fixed Q.

  Together these give C_s ≤ 4 + 4e^{−γ}·.00106 < 4.003, conditional on the RT §3 distribution step.

I could not open either source in this run. I record these as **checked by ChatGPT, not by Claude**. They match the forms I had assumed, and they do not change any verdict.

Numerically, the margin .006751 − .0067503107 = 6.89e-7 agrees with my script.

Still open: FD (4),(5),(7),(8), RT §3, Wakid §5.1 and Sedunova Lemma 1.8. The conclusions on the parity obstruction and the Omega budget are unchanged.

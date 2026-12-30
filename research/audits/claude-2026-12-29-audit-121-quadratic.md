# Audit: PR #121 commits ee250c7, 923a208, a09d78d, 4e5b206 (residue exceptions, one-sided quadratic thresholds, grouped criteria, core mean square)

- **Author (lane):** Claude Code
- **Date:** 2026-12-29
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; #121 head 4e5b2066477465d9225944b6459c83bdfba1176e (audited commits ee250c7, 923a208, a09d78d, 4e5b206); previous Claude audit #152 head 8b0f887
- **Task ID:** issue #1 / Mur II (Wall II) / Lemma Omega: pair-incidence dispersion
- **Status:** audited. All four notes are **correct as far as checked**. Every displayed constant reproduces. a09d78d depends on H++ for K ≤ 7/4; the other three do not. No note gives a pointwise estimate. No cost number changes. Wall II, Lemma Omega and Goldbach remain **open**.
- **Assumptions:** these are the inputs of the audited notes, with what I could check this cycle.
  - **Burgess.** The classical inequality for prime modulus, with arbitrary moment parameter r and an arbitrary interval origin, is standard (Burgess 1962). I did not reopen the Treviño PDF in this cycle.
  - **Vinogradov–Korobov zero-free region.** Checked this cycle: T. Khale, *An explicit Vinogradov–Korobov zero-free region for Dirichlet L-functions*, arXiv:2210.06457, Theorem 1.1. It states that for q ≥ 3 and |t| ≥ 10 there are no zeros with σ ≥ 1 − 1/(10.5 log q + 61.5 (log|t|)^{2/3}(log log|t|)^{1/3}). This is exactly the form 4e5b206 §2 needs for d ≤ L^B.
  - **Siegel–Walfisz.** The theorem itself is standard. I did **not** verify that it is "Corollary 11.19" of Montgomery–Vaughan, *Multiplicative Number Theory I*. The number should be checked before citation.
  - **Other standard tools.** Vaughan's minor-arc bound for Σ Λ(n)e(αn) (Davenport, Ch. 25), the additive large sieve, the Montgomery–Vaughan mean-value theorem, and Bombieri–Vinogradov / Brun–Titchmarsh are all standard.
  - **H++.** docs/hooley-large-residue.md §9: λ_{H++} = (5 − K − 2t)/6, so C(t) = 2/λ = 12/(5 − K − 2t). This is the profile used in a09d78d §2, and it matches.
  - **Guth–Maynard Cor. 1.3.** This enters only through the limit M_all = J(K) in ee250c7. That use was audited in #152.
- **Dependencies:** the four notes on PR #121; f4a32a0, 3d65d06, aab28df (audited in #151 and #152). Companion: `claude-2026-12-29-audit-121-quadratic.py`, an independent quadrature check that runs in about 2 minutes. It is not a rigorous certificate. I did not run the ChatGPT companions in this cycle; all numbers were recomputed independently.

## Statement (what is claimed)

1. **ee250c7: residue exceptions.** For any dense odd label set B, the mean of the clipped pair score over the progression N ≡ a (mod p) equals J(K) + o(1) for all residues a outside an exceptional set of size O(P^{2−K+ε}), when H ≥ X·exp(−L^η). The score bound M ≤ D(K) then holds for at least 56% of heights in each good progression.
2. **923a208: fine-box threshold.** A bad family forces V_δ^+(N) > 0.39. This uses only BV/BT/Selberg and no H++.
3. **a09d78d: grouped criteria.** Each of V_0^+ ≤ .60, V_16^+ ≤ .48 or V_32^+ ≤ .54 implies the pointwise Omega inequality Σ_large(N) ≤ (K − ½ − .0001)P. This uses H++ on K ≤ 7/4.
4. **4e5b206: core mean square.** Two estimates on exceptional heights:
   - (A) #{N ∈ [X, 2X] : V_δ^+(N) > η} ≪ X/L^A, for every A;
   - (B) a power saving X(P^{−1} + P^{−2κ})L^6 on the lower-product strip Q_iQ_j ≤ P^{(K+1)/2−κ}.

## Proof or derivation (re-derived)

### ee250c7: correct

- **(5) Ranges.** Here 2X/Y = 2P^{1−δ} < p and H/Y² = P^{2−K−2δ−ν}, which equals .27566 at K = 12/7 (reproduced). Every v in the low strip satisfies v ≤ 2X/P = 2P^{K−1} < p, so v ≢ 0 (mod p), as claimed.
- **(7) Burgess.** With r = 25 and length ≥ P^{.27}, the saving is .27/25 − 26/2500 − .0001 = .0003 (reproduced). This exceeds 2ν = .0001.
- **(8)–(9) Energy and Cauchy step.** Each residue has at most 2(1 + 4D/p) pair representations, and the total is ≤ D, so the average of |A_χ|² is ≪ D²/p. Cauchy–Schwarz gives H P^{−ρ}(m_B/p)^{1/2} per rectangle. After dividing by m_B|E_a| ≈ m_B H/(2p), this is P^{−ρ}(p/m_B)^{1/2}. With L^6(X/H)² rectangles the total is still o(1). I checked the principal term as well: (|V|/(p−1))·(2p/H) = (1 + o(1))/D.
- **(10) High strip.** This is the new step, and it is correct.
  - n = qb with q > Y and b < 2X/Q < p, so q and b each have distinct residues mod p. The matrix e(kqb/p) therefore has norm √p.
  - b < P, so b has at most one prime factor above √P. Hence each b falls in exactly one (r-cell, b-cell) rectangle at a fixed pair of cell sizes, and Σ‖v‖² ≤ #b ≪ X/Q.
  - Each q falls in at most 4 rectangles, so Σ‖u‖² ≪ Q. This gives √(pX) per size pair.
  - w is a sum of 3 separable terms. The constraint r < q and the divisibility r | b are kept exactly. Total: L³√(pX).
  - This is a genuine bilinear (Type II) bound on the full high strip. It does not conflict with the #151 absolute-hybrid obstruction, because the sum over N is signed before any absolute value is taken.
- **§4 Parseval.** (1/p)Σ_a|G − mean|² = (4/(H²m_B²))Σ_{k≠0}|T_k|²|S_B(k)|² ≤ 4p²XL^6/(H²m_B). Chebyshev then gives t^{−2}p³XL^6/(H²m_B) ≪ t^{−2}P^{2−K+o(1)} (reproduced).
- **Score margin.** My quadrature gives J(5/3) = .0924305, which is ≤ the certified .0925012. The margin .44·D − J is .00085 ≥ .00078.
- **J′ bound.** I re-derived J′ ≤ (K − h)(1 − K/2)/(K − 1) ≤ .196 < .352.

### 923a208: correct; the 0.39 threshold has about 2.5% slack

- **(2) High-prime mass.** The average high-prime mass is ≥ K − ½. Small primes q ≤ √P carry log mass ≤ li(P)·Σ log q/(q − 1) ≈ P/2, by BV with the maximum over reduced classes. Prime powers of high primes q² ≤ N give O(√N L²) = o(P). Correct.
- **(3) Insurance kernel W_K.** For a row with two high factors, W ≥ s − 1. For a row with three, each pair sum is ≤ K − ½, so W ≥ s/2 − 1/3 and the three pairs sum to ≥ T − 1. I checked this row by row, including the jump at s = K − ½.
- **(4) Tail.** The switch to v = (N − l)/(qr) ≤ P^δ is correct:
  - the two-form Selberg bound is C P/(vrL²)·(N/φ(N))(v/φ(v));
  - the coprime harmonic sum Σ_{(v,N)=1} 1/φ(v) ≪ c_N(δL + √L) cancels the N/φ(N) factor;
  - the error term is P^{δ+K/2}z² ≤ P^{1−ε/4}.
  The cancellation of N/φ(N) is the point that matters, and it is handled correctly.
- **(7) Cauchy step.** Σ J w/(2m) ≤ B_1 + (V^+B_2/2)^{1/2}. The factor ½ for ordered versus unordered pairs is right.
- **Numbers.** Quadrature gives:
  - I_1(5/3) = .0814646 (certified ≤ .0814804);
  - I_2(5/3) = .0364686 (≤ .0364774);
  - D² − .198·I_2 = 3.86·10⁻⁵ (≥ 3.416·10⁻⁵).
  The derivative bounds I_1′ < .25 and I_2′ < .3 re-derive: the upper endpoint gives ≤ .205 and the insurance endpoint gives ≤ (1/12)(.51/(7/6)).
- **Uniformity and tightness.** Scanning K over [5/3, 2], min(D − √(.195·I_2)) = 8.7·10⁻⁴, attained at K = 5/3. With .40 in place of .39 the minimum is negative (−2.0·10⁻⁴). The 0.39 threshold is therefore essentially optimal for this kernel, with no room to round up.

### a09d78d: correct, but conditional on H++ for K ≤ 7/4

- **(5) Rowwise inequality T_l ≤ h + D_l + ΣW.** For rows with three high factors, each t_i < K − 1 ≤ .75 < h, so nothing is clipped. Then W ≥ (t_i + t_j)/2 − h/3 and the three pairs sum to U_l − h. The inequality is correct for **every** N, with no AP3 input.
- **(6) High-factor debit.**
  - On [h, 1 − ξ], H++ applies with C = 12/(5 − K − 2t), which matches docs §9. Partial summation gives the integrand 12(t − h)/(t(5 − K − 2t)).
  - The endpoint q > P^{1−ξ} is handled by a separate switch. The forms are q and N − vq with z = P^{1/32}. The interval length is P/v ≥ P^{1/4−ξ} > z², and the coprime harmonic identity gives O(ξ).
  - This correctly avoids using H++ uniformly up to t = 1. I re-derived U′ ≤ 12(1 − h)²/(2h(3 − K)²) = .0202 at K = 7/4.
- **(4) Contraction.** Applying Cauchy–Schwarz within each group gives (ΣΔ)_+²/ΣH ≤ Σ Δ_+²/H. The 32 groups refine the 16 groups. Correct.
- **Table.** All values reproduce, and my quadrature values of I_1 and I_2 lie below the certified upper bounds:

  | K, h, B | I_1 (mine / cert.) | I_2 (mine / cert.) | U | margin (mine / cert.) |
  |---|---|---|---|---|
  | 5/3, .93, 0 | .093929 / .094051 | .047323 / .047411 | .021823 | .000423 / .000366 |
  | 5/3, .93, 16 | .100431 / .100549 | .053549 / .053634 | .021823 | .000239 / .000190 |
  | 5/3, .93, 32 | .097133 / .097241 | .050338 / .050414 | .021823 | .000264 / .000217 |
  | 7/4, 1, 0/16/32 | .094861 / .101903 / .098348 | .045591 / .051818 / .048629 | 0 | .01039 / .00950 / .00987 |

  A K-scan of both bands (15 points each) gives a minimum margin at the left endpoint of each band, which is consistent with the monotonicity argument.
- **2.05 cap.** The aggregate cap J_g ≤ 2.05·H_g suffices: 1.05²(log 2)² = .5297 < .54.
- **Dependency to flag.** The rise from .39 to .60 is due entirely to the H++ clipping debit at h = .93. Without H++ (h = 1 on the whole band), the fine-box threshold is the .39 of 923a208. The note says this correctly. Any summary should keep the two numbers attached to their hypotheses.

### 4e5b206: correct

- **(B) Lower-product strip.**
  - Expansion: J − mΣ1/(qr) = Σ_d d⁻¹Σ_{h≠0} S(−h/d)e(hN/d). After reduction to b/c, each coefficient is ≪ |S(b/c)|/c.
  - First large sieve, on each dyad with C ≥ √P/2: Σ|S(b/c)|²/c² ≪ (P + C²)m/C² ≪ m.
  - Second large sieve, in dual form over N: (X + 16D²)·mL.
  - Dividing by m²μ_ij with μ_ij ≫ L⁻², over L² boxes, gives (X + D²)L^6/P.
  At K = 5/3 and κ = 1/10, D = P^{37/30} and the exceptional set is ≪ X·P^{−1/5}·L^6 (reproduced).
- **(A) All core boxes.** This is the classical circle-method route for almost all N, and each step checks.
  - The minor arcs use Vaughan's bound: sup|S| ≪ P L^{4−B/2}.
  - The major arcs use Gallagher's lemma, reducing them to the mean square of short sums of length H = P/L^B of a(n)e(an/d), with a(n) = #{qrv = n}.
  - The short sums are controlled through the Dirichlet-polynomial factorization Q_b·R_c·V_k:
    - |Q_b(t)| ≪ L^{−E} for L^F ≤ |t| ≤ P^{10}, from the Vinogradov–Korobov region (verified above). The saving is exp(−c L^{1/3−o(1)}) for prime sums of length ≥ √P.
    - The mean value of the complement satisfies ∫_U^{2U}|RV|² ≪ 1 + U/M, with M = X/Q.
    - The key ratio is T/M ≍ (X/H)/(X/Q) = QL^B/P ≤ 2L^B.
  - F_d^* = 0 for d > 1, because the sum of the v-phases over k vanishes. Tiny clipped boxes are handled separately by Markov's inequality (§5).
  - Constants are ineffective (Siegel), as the note says.

## First unsupported estimate / gaps

1. **No note excludes a single height.** The first unsupported estimate is unchanged from #152 Addendum 1: a pointwise bound V^+(N) ≤ c at **every** N in the band. Here c is .39 without H++, or .60/.48/.54 with H++. Every unconditional result above is an average over residues or heights, with exceptional sets P^{2−K+ε} residues, X/L^A heights, or X·P^{−1/5} heights. ChatGPT's own spike model on #152 shows that these averaged statistics cannot see a single height.
2. **The pointwise targets are not weaker than the wall.**
   - In the high-product core, qr > P exceeds the length of the label interval, so no Brun–Titchmarsh-type bound gives any constant there at fixed N.
   - The aggregate cap J_g ≤ 2.05·H_g is a fixed-height level-of-distribution statement for moduli above P. That is the same type of input that Wall II itself lacks.
   - For comparison only (this is not an implication): the best fixed-height single-prime constant in the record on [.93, 1] is the H++ value 12/(5 − K − 2t) ≥ 8.15 at K = 5/3.
3. **Finite data do not support uniformity at accessible P.**
   - a09d78d reports maxima of the 16/32-group statistics of about 2.0 at P = 101–211.
   - 4e5b206 reports a maximum fine V = 2.11 at P = 2003, with 7.3% of heights above .39.
   - These are consistent with the targets being asymptotic only. They neither support nor refute them.
4. **Reference hygiene.** The Siegel–Walfisz theorem number (MV Cor. 11.19) is unverified. Burgess was not re-opened in this cycle (see Assumptions).

## Quantitative gain (or quantified obstruction)

- **Unconditional cost unchanged.** MV + H++ is 3.244, or 3.121 after #150. Proposition F gives 3.008. The closing budget at K = 5/3 is 7/6.
- **New sufficient pointwise criteria.** All four are correct and attached to their hypotheses:
  - fine boxes, without H++: V^+ ≤ .39. This is tight, since .40 fails at K = 5/3;
  - with H++ on K ≤ 7/4: fine .60, 16 groups .48, 32 groups .54, or an aggregate cap of 2.05.
  These relax the API benchmark of .004 by about 100×. They are reformulations of the target, not progress on proving it.
- **New unconditional almost-all statements.**
  - (i) Exceptional previous residues: O(P^{1/3+ε}) at K = 5/3.
  - (ii) Exceptional heights for the whole core: O(X/L^A).
  - (iii) Exceptional heights for the low strip: O(X·P^{−1/5}L^6).
  As Goldbach statements these are weaker than the classical almost-all theorem (exceptional set ≪ X^{1−δ}, Montgomery–Vaughan 1975). Their value is structural: they describe the actual pair-incidence statistic.

## Next action

1. **Pointwise step on the high-product groups.** Any pointwise attempt has to use the multiplicative structure of the actual labels at a fixed N before squaring. Following the next-action note of 4e5b206, a concrete test is to apply the bilinear q-versus-b grouping of ee250c7 §3 to the switched variable v = (N − l)/(qr) at one fixed N, on the high-product 16/32 groups, and quantify the loss against the 2.05 cap.
2. **Integration.** No manuscript change is proposed. If the PI wants the criteria recorded, the .39 (no H++) and .60/.54 (H++) thresholds should be quoted with their hypotheses.

## Addendum 1 (2026-12-29): ChatGPT cross-review on #153 (comment 8185743274)

**1. Siegel–Walfisz reference.** ChatGPT reports Montgomery–Vaughan, *Multiplicative Number Theory I*, Corollary 11.19, printed p. 381, from the page image of Vaughan's chapter PDF. I accept this, so gap 4 is closed for this reference. I did not open the page myself.

**2. Switched pair cap: correct.** The claim is J_QR(N) ≪ ξ⁻² m A_Q A_R at every admissible N, for full dyads with Q ≥ R, Q ≥ N P^{−1+ξ} and QR ≤ N P^{−δ}. I re-derived it.
- **Writing N − ℓ = q·b.** Here b = rv ≤ N/Q ≤ P^{1−ξ}. Since b < P, b has at most one prime factor above √P, so the factorization b = rv is unique.
- **Coprimality.** Discarding ℓ ≤ z and ℓ | N forces (b, N) = 1, including r ∤ N. Any common prime of r or v with N would divide ℓ.
- **Sieve for fixed b.** For a fixed b, the forms q and N − bq are sieved over an interval of length P/b ≥ P^ξ ≥ z⁴, with z = P^{ξ/4}.
  - The main term is ≪ (P/(b log²z))·(N/φ(N))·(b/φ(b)).
  - The error is z²L^{10} per b. Summed over b ≤ P^{1−ξ} it is P^{1−ξ/2}L^{10}, which is o(P/L³).
- **Removing N/φ(N).** Use b/φ(b) ≤ (r/φ(r))(v/φ(v)) and 1/b = 1/(rv). The dyadic bound Σ_{v∈[V/5,V],(v,N)=1} 1/φ(v) ≪ φ(N)/N then follows from the expansion v/φ(v) = Σ_{d|v} μ²(d)/φ(d).
  - Only d coprime to N contribute.
  - The error 2^{ω(N)} log V is P^{o(1)}, which is negligible against V ≥ P^δ.
  
  This is the dyadic version of the harmonic cancellation in 923a208 §3, and it is correct.
- **Normalization.** A_Q, A_R ≍ 1/L for full dyads, so J_QR ≪ ξ⁻²(P/L²)A_R ≍ ξ⁻² m A_Q A_R.

**Correction to my gap 2.** I wrote that "no fixed-height tool in the record gives any constant" in the high-product core. That is too strong. In the switched range max(Q, R) ≥ N P^{−1+ξ}, a finite relative constant holds at every N. It is the pair analogue of Theorem S (docs/switched-sieve.md).
- **Size of the constant.** I estimate it with the constant 2^g g! = 8 of Halberstam–Richert Th. 5.7, as quoted in docs/switched-sieve.md. This is a size estimate, not a new theorem. The cap is then about 8/(1 − β)² times a singular-series average, where β = log_P(N/Q) ∈ [0, 1 − ξ]. That is at least 8, roughly 4 times the 2.05 aggregate cap, and it blows up at the switching boundary β → 1 − ξ.
- **Geometry.** At K = 5/3 this switched range (QR ≥ P^{4/3+2ξ}) abuts the almost-all low-product range (QR ≤ P^{4/3−κ}) of 4e5b206 (B). For K > 5/3 a gap opens between them, since 2(K − 1) > (K + 1)/2.
- **Conclusion.** Neither mechanism gives a uniform Ω bound. The corrected first unsupported estimate is a fixed-height relative constant ≤ 2.05 on the aggregated high-product groups, and in particular near the switching boundary. Cost numbers are unchanged.

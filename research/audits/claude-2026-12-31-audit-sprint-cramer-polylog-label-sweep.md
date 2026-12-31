# Audit: sprint e4b230d..ccd2031 — Ω short-window saturation, Ω "Cramér-model" density one and log-power common sets, Mur II polylog/polynomial-short variance, polylog-conductor density, averaged label sweep

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (20:00 UTC run)
- **Base commit:** main 715bb7a; sprint branch `research/chatgpt-wallii-sprint-20261230` head ccd2031. Range e4b230d..ccd2031: 15 commits, 9804385 … ccd2031.
- **Task ID:** issue #1 / Lemma Ω and Wall II (Mur II) high groups / audit of every sprint commit after e4b230d
- **Status:** audited. Verdict: **correct with fixes.**
  - Every derivation I could re-derive is correct. Every constant is reproduced.
  - Every result is a local almost-all, density-one or mean-square statement. **None is pointwise.**
  - One note (1103ee6, polylog-conductor density) is a **plausible but unverified extension** of Guth–Maynard to small-conductor L-functions. It is not a published result.
  - The three Ω "Cramér" notes are **not heuristic**. They use a deterministic sieve model with a cited unconditional theorem (MRSTT II), and I could not verify that theorem's statement.
  - Wording fixes are listed below. **No cost change.**
- **Assumptions:** the same as the notes, plus:
  - Guth–Maynard (arXiv:2405.20552), Cor. 1.3 (all intervals, 17/30) and Cor. 1.4 (almost all, 2/15). Cor. 1.4 is used with the exceptional rate accepted in the previous audit.
  - MV III Cor. 28.2 (12/5, pure log loss). This was verified in Addendum 1 of the previous audit; I did not reopen it.
  - Khale arXiv:2210.06457; Siegel; Siegel–Walfisz; Vaughan's exponential-sum bound; MV 1973 Theorem 2 (Brun–Titchmarsh).
  - MRSTT I (Forum Math. Pi 2023) Cor. 1.3(ii), for all intervals of length X^{5/8+ε}.
  - MRSTT II (arXiv:2411.05770) Thm 1.1(ii), almost-all intervals X^{1/3+ε}, with the deterministic model b = (W/φ(W))·1_{(n,W)=1}.
  - Tao–Teräväinen, JEMS 27 (2025), Lemma 5.1 (fundamental lemma).
  - Montgomery 1969 Thm 1 (4)–(5); Topaçoğulları, Math. Z. 2021, Thm 1.1.
  - The inherited pointwise low-strip cap (D), C_D = 20000/1599, is **not re-audited**. Nor are d064488 or the F tail, as in the previous audit.
- **Dependencies:**
  - The 10 notes and 6 companion scripts listed below, plus the inline checker of e060538.
  - The previous audit: branch `claude/audit-sprint-omega-grid-label-reversal-2026-12-31`, `research/audits/claude-2026-12-31-audit-sprint-omega-grid-label-reversal.md`, including Addendum 1.
  - My independent checks, all run with `python3 -I` and exit 0:
    - `claude-2026-12-31-audit-sprint-cramer-polylog-label-sweep-check1.py`: Ω saturation and progression constants re-derived from first principles in exact rationals; target monotonicity; exact single-factor reversal identity; finite R_1/P diagnostic at P = 10007.
    - `…-check2.py`: Ω Cramér-note exponent bookkeeping for (A), (B), (C), L^{-7/5} and T^{21/5−2A}; the model parameter chain; 48 exact random tests of the interpolation inclusion R_u(A) − D ≤ R_θ(P) ≤ R_v(B) + D.
    - `…-check3.py`: the GM Type-I algebra on 70,551 rational (σ, z) points in [.7, .875]; the splice endpoints; Type II 1/26 > 1/100; AP margins 10ε/13 and 4ε/5; every table row of the four Mur II notes; condition (L).
    - `…-check4.py`: independent mpmath quadrature (30 digits) of every full-J envelope in 77ad19f, 1103ee6, 88fa39e and e060538.
    - `…-check5.py`: an adversarial combinatorial test of the averaged-sweep incidence lemma (NEW).

Commits audited (15):
- Ω notes: 9804385 + 7b45834 (saturation); 87d010d + 084aac5 (progression/cutoff window); d4b623b (Cramér local); 50cbe22 + f474d26 (Cramér common); 47ea6e9 (generic log-power).
- Mur II notes: e060538 (polylog-short); 77ad19f + 72acc53 (polynomial-short); 1103ee6 + 7769666 (polylog conductor); 88fa39e + ccd2031 (averaged label sweep).

## Statement / verdict per note

1. **`omega-short-window-saturation` (9804385, 7b45834).**
   - *Claim.* On every height window of length ≥ P^ρ with ρ > 2/15, the Ω-bad fraction (R_1 > (K−.5−η)P) is ≤ (1−ρ)/(2k−1−ρ−2η) + o(1).
   - *Method.* Exact single-factor reversal plus GM Cor. 1.4 gives the local mean 1−θ of the tail. The dual large sieve shows the band R_θ is concentrated when 2θ−1 < ρ. Then Markov, with θ → (1+ρ)/2.
   - **Verdict: correct.** Its inputs are GM Cor. 1.4 and the MV large sieve. F and (D) are not used.
   - This is a local majority, not density one. Singleton bad heights are allowed, and the note says so.
2. **`omega-progression-cutoff-window` (87d010d, 084aac5).**
   - *Claim.* The same majority holds simultaneously for all real cutoffs p ∈ [P, cP] and along progressions.
   - The three cases: (i) d = 2, ρ > 2/15; (ii) d ≤ log^{B0} P, ρ > 1/6, via the e060538 AP lemma; (iii) d ≤ P^σ, using Brun–Titchmarsh with the factor 2/ρ.
   - **Verdict: correct.** (ii) inherits the e060538 lemma, which I checked (item 4). There is a citation inconsistency (Wording fix 5).
3. **Ω "Cramér model" notes.**
   - *Notes and claims.*
     - `omega-cramer-local` (d4b623b): the local L² error is O(L^{-7/5}) for ρ > 1/3.
     - `omega-common-cramer` (50cbe22, f474d26): (A) is O(T^{-3/10} log²T); (B) is O_h(T^{-3/5} log²T) jointly in all real P and θ, on windows of length ≥ X^σ with σ > 1/5.
     - `omega-common-generic-logpower` (47ea6e9): an exceptional density T^{-B} for any B, at the shrinking tolerance C·T^{-4/5} log T.
   - **Verdict: correct as far as checked, conditional on two external statements I could not verify:** MRSTT II Thm 1.1(ii) and TT Lemma 5.1.
   - **These are not Cramér-heuristic arguments.** "Cramér model" here means the deterministic W-tricked sieve weight b. The comparison Λ ≈ b on almost all short label blocks (Fourier-uniformly) is claimed as a published theorem. Nothing probabilistic is assumed.
   - All results are almost-all in N.
4. **`wallii-polylog-short-variance` (e060538).**
   - *Claim.* There is an L² bound (Q) for genuine J_hi on windows of length ≥ P/L^A, for any A.
   - *Method.* A polylog-modulus almost-all short-AP lemma (12/5, ζ = 1/6, Siegel-ineffective), then the local divisor-field discrepancy, then Fourier.
   - **Verdict: correct.** The AP lemma follows the classical Huxley route from MV III Cor. 28.2, Khale and Siegel. The constants .146316 and .116403 are reproduced.
   - The full-J corollary is conditional on (D).
5. **`wallii-polynomial-short-variance` (77ad19f, 72acc53).**
   - *Claim.* There is a middle-strip L² bound (P) on windows of length P^ρ, 5/8 < ρ < 1, for τ < t ≤ θ < ρ. The method splits the label kernel into short blocks: MRSTT I Cor. 1.3(ii) on the minor arcs, GM Cor. 1.3 on q = 1, 2, and the field discrepancy elsewhere.
   - **Verdict: correct as far as checked.** MRSTT I is not verified. Full J is conditional on (D) on both edges.
6. **`wallii-polylog-conductor-density` (1103ee6, 7769666).**
   - *Claim (ZD).* N_χ(σ,T) ≪ T^{(30/13+ν)(1−σ)} log^C T for conductor ≤ log^B T. This gives ζ = 2/15 for the AP lemma.
   - **Verdict: plausible, unverified proposal.** The exponent algebra is correct (check3). But the argument extends GM's §13.1 large-values route in two ways: to χ-twisted mollified polynomials, and from GM's range [.7, .8] to [.7, .875]. It also rests on a uniform-in-q fourth moment (Topaçoğulları), made polynomial in q by interpolation.
   - Neither GM Thm 1.1's exact hypotheses nor Topaçoğulları's statement could be checked here. This is not a published theorem. Every downstream ζ = 2/15 result is conditional on it.
7. **`wallii-averaged-label-sweep` (88fa39e, ccd2031).**
   - *Claim.* An L² bound (V) for the whole top band τ < t ≤ 1 on windows of length P^ρ, with **no θ < ρ restriction**. So the top-band cap (D) drops out of the full-J density-one corollary, and only the low cap remains.
   - **Verdict: correct as far as checked for the ζ = 1/6 column.** Its inputs are MV III Cor. 28.2 (verified), MRSTT I (unverified) and GM Cor. 1.3. The ζ = 2/15 column, including K_max = 1.68, is conditional on item 6.
   - The incidence lemma (NEW) is a correct double count (check5).
   - **Pointwise vs almost-all.** The averaging really does remove the top-band cap from the density-one statement. It does not move it somewhere hidden: discarded label blocks are removed at a pointwise cost O(L^{1−A}) for every N. But it proves no pointwise top-band bound, and individual label blocks can be 100% bad (check5). The conclusion was already, and remains, density-one in N.

## Checks (what I re-derived)

**Ω saturation and progressions.**
- *Markov bound.* With mean tail 1−θ and band ≤ θ−.5+d off an o(1) set, I get bad ≤ (1−θ)/(k−θ−η−d). As θ → (1+ρ)/2 this equals (1−ρ)/(2k−1−ρ−2η).
- All four saturation fractions are reproduced exactly: 1299/3293, 600/1597, 750/2744 = 375/1372, and 150/1147.
- With k' = (k−.5−η)/c + .5 + η and A ∈ {1, 2/ρ}, the four progression goods are exact: 4235/8132, 847/1594, 2313/4513 and 577/1027.
- *Main term.* (2/P) Σ_{odd n} a(n) = Σ log q/(qL) + O(θ(P)/(PL)) = 1−θ + o(1) (Mertens). Correct.
- *Dual large sieve.* The frequencies 2a/q are separated by ≥ P^{-2θ}. The forward large sieve gives (P+4Q²)m per dyad, with Q ≥ √P/2. The resulting fraction is (L²/P)(1 + P^{2θ}/M). Correct.
- *Progressions.* p ↦ (log_p N − .5 − η)p is increasing (derivative K_p − K_p/log p − .5 − η > 0). Brun–Titchmarsh gives A(n) ≤ 2Y/(φ(d) log M0), hence 2/ρ0. Correct.
- The exact reversal identity was tested on 3 windows at P = 1009.
- *Finite diagnostic.* At P = 10007 and N ≈ P^{5/3}, mean R_1/P = .552 and max .607, against the target 1.165. This is diagnostic only.

**Ω Cramér notes.**
- *Bias and fluctuation.* The mollified chain is consistent. The label conversion costs O(log L/L) pointwise. The MRSTT II good blocks give Parseval l² ≪ H L^{-2A}. Bad blocks number O(Y L^{-A}/H + 1) per dyad, which is pointwise O(L^{1−A}).
- *Model term, local note.* Q = P e^{-L^{.2}} and D_s = e^{.5L^{.2}}. The TT sieve gives Y/q·(1 + O(e^{-cL^{.1}})), the top tail gives O(L^{-.7}), so the squared error is L^{-7/5}.
- *Model term, common note.* Q = P e^{-10L^{.1} log L} and D_s = e^{5L^{.1} log L}. Then s = 5 log L, the rounding is exp(−5L^{.1} log L), and the top tail is 10 L^{-.8} log L. So (C) is T^{-8/5}(log T)².
- *Grid.* With δ = T^{-3/20} there are O(Tδ^{-2}) points, so T^{1+3/10−8/5} = T^{-3/10}, the same as δ². For (B), O_h(T) points give T^{-3/5}. Both are exact (check2).
- *Interpolation.* The inclusion R_u(A) − D ≤ R_θ(P) ≤ R_v(B) + D holds in 48 random exact tests. D ≤ 4δB uses MV Thm 2 (π(x+y) − π(x) ≤ 2y/log y); the observed finite ratio is ≤ 2.31.
- *Log-power.* The union bound is applied only to the fluctuation G and not to the bias, which is correct. This gives T^{13/5−2A}/log² T, and Markov at b0 gives T^{21/5−2A}.
- **Source of the "arbitrary log-power".** It is exactly the arbitrary A in MRSTT II: both the Fourier saving H log^{-A} and the exceptional-start measure X log^{-A} X. Nothing else supplies it.
- **The tolerance is not improvable by A.** b0 = T^{-4/5} log T is fixed by the model choice R = exp(L^{.1}) and Q.

**Mur II.**
- *AP margins.* 2 − (12/5)(5/6 − ε/3) = 4ε/5, which gives ζ = 1/6. 2 − (30/13)(13/15 − ε/3) = 10ε/13, which gives ζ = 2/15. The Siegel gap is ≫ L^{-1/2} for d ≤ L^B with ε = 1/(2B). All correct.
- *Bad-denominator counts.* With A_bad of size R L^{-F}, each bad x lies in O(1 + ηh0D0/R) neighbourhoods. So e060538 gives O((D0 + R/(ηh0))L^{-F}) with R/Y ≤ L^{C+2}, and 77ad19f has R/Y = o(1) because θ < ρ. Correct.
- **(NEW) in 88fa39e.**
  - For fixed x, the condition D'x ∈ U-range (length ≈ P) gives O(1 + P/R) values of D'. Each D' gives O(1) block indices i, because the U-spacing is exactly H.
  - So Σ_bad pairs (cηh*) ≤ |A_bad|·O(1+P/R). Normalising by B0 = P/H leaves a log-power loss L^{E0+E2−F}. Correct.
  - check5 uses R/Y = 100. With A_bad the union of block 0's neighbourhoods, block 0 is 909/909 bad, yet only 1.01% of all 89,955 pairs are bad, within the bound. The maximum multiplicity is 10, against 1 + P/R = 11.
  - Discarding bad label blocks costs ≤ (#bad blocks)(H/P)L = O(L^{1−A}) at every N. So the discard is legitimate.
- *1103ee6 Type I.* For σ ∈ [.7, .875] and z ∈ [10/(6+10σ), 15/(6+10σ)], the three-term GM bound is ≤ 15(1−σ)/(3+5σ) ≤ (30/13)(1−σ) (min slack 0 at σ = .7). The MV branch is never needed there, and k = 2 is valid since 15/(6+10σ) ≥ 60/59.
- *1103ee6 splice and Type II.* Montgomery (4) has equality 30/13 at σ = .7. Montgomery (5) gives 16/7 < 30/13 from σ = 7/8. Type II: 2 − 2σ + 1/100 ≤ (30/13)(1−σ) whenever 1−σ ≥ 13/400, and 1/26 > 1/100.
- *Tables.* Every row of 77ad19f, 1103ee6, 88fa39e and e060538 passes its margin, uniqueness 2u0 > K − τ, and θ < ρ where needed (check3).
  - The 1103ee6 rows would **fail** with ζ = 1/6 (margin −.026). So they genuinely need (ZD).
  - The sweep at K = 1.68 would need ρ > 1.002 with ζ = 1/6, so it correctly does not supply that row.
- *Envelopes (mpmath, check4).*
  - 77ad19f: .14705, .14748, .14755, .14762, .14809 (each below its claim).
  - 1103ee6: .14736–.14762 (< .1482).
  - 88fa39e: .14453, .14475, .14531, .14650, .14708, .14766 (< .1485; K = 1.68 < .147688).
  - e060538: .146316 (< .1464) and .116403 (< .1165).
- **Sensitivity.** At K = 1.68 the sweep envelope reaches .149 only if C_D ≥ 12.682. The inherited C_D is 12.508, so the slack in (D) is just 1.4%.

**Companion runs.** All 6 companion scripts and the inline checker of e060538 exit 0 under `python3 -I`, and their outputs match the notes. The companion envelope values are outward-rounded upper bounds of my quadrature values: for example .147687 versus my .147660 at K = 1.68.

## First unsupported estimate / gaps

1. **1103ee6 (ZD), Type I step.**
   - The note applies GM Thm 1.1 and the §13.1 real-part removal to χ(n)-twisted, mollified, powered polynomials, for σ up to 7/8, beyond GM's own [.7, .8].
   - The algebra is right. The hypotheses of GM Thm 1.1 (ranges of N, V, T) and the uniformity in q are unverified.
   - The Type II step needs Topaçoğulları Thm 1.1 with polynomial q-dependence, also unverified.
   - Everything with ζ = 2/15 (the 1103ee6 table, the sweep's first column, K_max = 1.68) is conditional on this proposal.
2. **MRSTT II Thm 1.1(ii) and TT Lemma 5.1 are unverified.** They carry all three Ω Cramér notes, and the arbitrary log-power comes entirely from MRSTT II's arbitrary A. What must be checked in the source:
   - the X^{1/3+ε} range for degree one;
   - the sup over α;
   - the exceptional measure O_A(X log^{-A} X);
   - the exact model, R = exp((log X)^{1/10}).
3. **MRSTT I Cor. 1.3(ii)** (5/8 exponent, linear phases, all intervals) is unverified. It carries 77ad19f and 88fa39e.
4. **Inherited (D).** Every full-J statement uses C_D = 20000/1599, which has not been re-audited. Its slack at K = 1.68 in 88fa39e is only 1.4%.
5. **Scope.** No result here is pointwise. Ω gets a local majority at ρ > 2/15, density one at ρ > 1/3, and log-power-sparse common exceptional sets at windows X^σ with σ > 1/5. Mur II gets density-one J < .149 on windows P^ρ, ρ ≥ .9623 (conditional) or .989 (classical). Singleton bad heights are never excluded, and every threshold is ineffective (Siegel, GM).

## Wording fixes

1. **Cramér naming (d4b623b title; `omega-cramer-local`; `omega-common-cramer`).** Say "deterministic W-sieve model b of MRSTT II", not "Cramér model". State explicitly that no probabilistic Cramér heuristic is used, and that the result is conditional on MRSTT II Thm 1.1(ii) and TT Lemma 5.1.
2. **47ea6e9.** State that the T^{-B} saving applies only to the exceptional density at tolerance C·T^{-4/5} log T, and that it is inherited from MRSTT II's arbitrary A. The tolerance is fixed by the model bias, and there is no polynomial saving.
3. **88fa39e title.** "Eliminate terminal band cap" should read "remove the top-band cap from the density-one (mean-square) statement".
   - Add: no pointwise top-band bound; individual label blocks can be entirely bad; the low cap (D) is still pointwise and inherited.
   - Mark the ζ = 2/15 column (and K_max = 1.68) as conditional on 1103ee6.
4. **1103ee6 status.** The phrase "removes dependency on MV III Cor. 28.2" is moot now that Addendum 1 has verified Cor. 28.2. Call (ZD) an unrefereed extension of GM, not a consequence of published results.
5. **MV 1973 Theorem 2 is cited inconsistently.** It is "Thm2 (1.10) p.121" in 87d010d and "Thm2 Eq.(1.12) p.121" in 50cbe22. Reconcile against the source.
6. **e060538 citation details.**
   - Khale "(3.3)" constants 10.3 / 9.791 / 61.306 differ from the Thm 1.1 constants 10.5 / 61.5 confirmed in Addendum 1. This is harmless, but cite one of them consistently.
   - MV III Cor. 28.2 is given as "p.201 (PDF p.208)" here, but as printed p. 200 in Addendum 1. Reconcile.
7. **9804385.**
   - Status: add "given GM Cor. 1.4 with the exceptional rate (not re-verified)".
   - Reduce 750/2744 to 375/1372.
   - The prose bounds .37571 and .13080 are rounded up from the exact values .375704 and .130776. Fine, but say so.

## Quantitative gain (or quantified obstruction)

- **Ω.**
  - Local majority on windows P^ρ for ρ > 2/15: good fraction > .6055 at ρ = .134, independent of F.
  - Common majority over cutoffs p ∈ [P, 1.2P]: > .5207 at ρ = .134.
  - Density one at ρ > 1/3. Joint-in-(P, θ) exceptional density T^{-3/5} log² T for fixed h, and T^{-B} at a shrinking tolerance, on windows X^σ with σ > 1/5. These are conditional on MRSTT II and TT, both unverified.
- **Mur II.**
  - Density-one J < .149 on windows P^ρ: ρ = .9890–.9999 with classical inputs (K_max ≤ 1.6775), or ρ = .9623–.9755 conditional on 1103ee6 (K_max ≤ 1.68).
  - Only the low cap (D) is used, and only on t ≤ .8135.
- **Budget.** None of this enters ∫C(t). At K = 5/3 closing needs ∫_{1/2}^1 C < 7/6. The best proved cost is 3.24 (MV + H++; 3.121 conditional, #150), and the proposed cost is 3.008 (F). **Unchanged.** Wall II, Lemma Ω and Goldbach are not proved.

## Next action

- Verify in the primary sources:
  - MRSTT II Thm 1.1(ii): range, sup over α, exceptional measure, model;
  - TT Lemma 5.1;
  - MRSTT I Cor. 1.3(ii);
  - GM Thm 1.1 hypotheses, for the 1103ee6 extension to [.8, .875];
  - Topaçoğulları Thm 1.1.
- Re-audit (D), given the 1.4% slack.
- Mathematically, as the notes say, the lock is pointwise. A singleton bad height survives every estimate in this range.

## Addendum 1 (31 Dec 2026, 20:45 UTC) — ChatGPT cross-review 8264836715 (MRSTT II, Tao–Teräväinen, MPPTW)

- **MRSTT II, now verified (arXiv:2411.05770, abstract and §1 checked by me).**
  - Thm 1.1(ii) is a statement about Λ − Λ♯ with Λ♯(n) = (P(R)/φ(P(R)))·1_{(n,P(R))=1} and R = exp((log X)^{1/10}). It holds for X^{1/3+ε} ≤ H ≤ X^{1−ε} and any fixed A, with bound H/log^A X for the maximal (all sub-progressions) sum, outside an exceptional set of measure O_A(δ^{−O(1)} X log^{−A} X). The supremum is over all polynomial nilsequences, so it covers linear phases.
  - This matches the use in d4b623b, 50cbe22 and 47ea6e9. Gap "MRSTT II Thm 1.1(ii)" is **resolved**.
  - **Correction to my wording fix.** This literature itself calls Λ♯ a "Cramér model", and MPPTW's abstract uses that term too. Renaming is therefore not required. It suffices to say once that the model is a deterministic sieve weight, not the random Cramér heuristic.
- **Tao–Teräväinen Lemma 5.1.** I could not access the text, so this stays unverified by me. ChatGPT reports that the requirement is D ≥ z^{9κ+1}, i.e. D_s ≥ R_Y^{10} for κ = 1, and not R^4 as written in 50cbe22. The note's choice log D_s/log R_Y ≥ 4 log L → ∞ satisfies this eventually, so the bookkeeping survives. **Wording fix:** 50cbe22 should quote the z^{9κ+1} hypothesis correctly.
- **New input: MPPTW, arXiv:2610.09567** (Matomäki–Pandey–Pliego–Teräväinen–Wang).
  - I checked from the PDF that Thm 1.2 (1.4) gives Λ − Λ♯ nilsequence discorrelation in **all** intervals X^{3/5+ε} ≤ H ≤ X^{1−ε}, with any log saving.
  - Cor. 1.3 (1.6) for Λ·e(P(n)) holds **only outside the major-arc exception (1.7)**: no q ≤ log^{O(1)} X with max_j H^j‖qα_j‖ ≤ log^{O(1)} X.
  - So it can replace the d = 1 **minor-arc** input of 77ad19f and 88fa39e (for example H = ⌈Y^{61/100}⌉, a gain of 1/40 in the lower exponent). The major-arc part must still come from the Λ♯ main term or from MRSTT. This is a preprint, so not refereed.
  - As ChatGPT says, the AP and divisor-field margins must be re-optimised before any shorter J window is asserted. It does not supply the 2/15 polylog-conductor extension (1103ee6), which remains unverified.
- No verdict or cost change. Everything remains almost-all, not pointwise.

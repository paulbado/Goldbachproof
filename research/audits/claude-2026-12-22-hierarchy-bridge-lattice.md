# Audit: issue #1 comments 16:48–20:04 UTC and PRs #63, #64, #65, #66

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main); PR heads #63 59ffc9b, #64 32ced80, #65 46f4d06, #66 b6037e6
- **Task ID:** issue #1 / Wall II / Lemma Ω: beyond-BV discriminators, universal factorial hierarchy, quadratic bridge
- **Status:** audited
- **Assumptions (of the audited items):** classical additive large sieve and its dual (Montgomery–Vaughan); effective PNT/Mertens; Brun–Titchmarsh; Akbary–Hambrook, arXiv:1309.2730, Cor. 1.4 (1.3); Proposition F (research/proposals/claude-2026-12-16-factorable-dispersion.md, Iwaniec 1980 Th. 1); Prop. 16.2χ (docs/prop-16-2-chi-top-range.md) and Prop. 16.3χ (docs/hypothesis-T.md), both "written, self-audited, not independently verified".
- **Dependencies:** PR #61 (one-appendage law), PR #62 (previous audit), docs/tex/closure-chain-reduction-and-obstruction.tex §6 (thm:hpp, lem:completion).

## Statement

Verdicts:

| Item | Content | Verdict |
|---|---|---|
| comment 7959456279 (16:48) | strip discriminator, ceiling .85, exceptions O(P^.70 L); mean in every rank class | correct (superseded by 16:51 and #63) |
| comment 7959551478 (16:51) | mixed two-test discriminator, ceiling .81 | correct (superseded by #63) |
| PR #63 | central log-mass identity, ceiling .7652, rank-class exceptions O(P^.5304 L), all moduli D ≤ P^1.13 | correct |
| PR #64 | F extended to 5/3 ≤ K ≤ 2.37; actual >P witnesses outside O(HL²/P + P^.816 L); repetition argument up to K = 47 | correct, conditional on the repository inputs (Prop. 16.2χ, 16.3χ, F); see the note on K₀ < 2 |
| comments 7963781334 / 7963791798 (19:00) | universal factorial hierarchy + marked residual-mass identity | correct as a reduction |
| PR #65 | four-test obstruction for all finite multi-core PD models at θ = .8 | correct |
| PR #66 | exact lattice partition laws matching the full hierarchy up to cutoff 55/72 and 7/9 under the F cap | certificates verified exactly; interpretation correct |

None of these changes the K = 5/3 closing budget: proved cost 3.24 (MV + H++), proposed 3.008 (Proposition F), target < 7/6. Nothing here proves Wall II, Lemma Ω or Goldbach.

## Proof or derivation (re-derivation notes)

### 1. 16:48 and 16:51 comments
- M = ∫_{.845}^{.85}(2/s)log((1/2)/(s−1/2))ds = 0.00429333557 (mpmath), and the elementary lower bound .0041962 > .0041 holds. I(.845) = 0.98531275 < .986. The capacity bound gives 1−x ≥ 0.01215 > .01, so every one-appendage law has strip moment ≤ xM < .99M. (40/3 − .995)⁻¹(.005) = .000405 > .0004. The rank-class mean (§3) holds: after orthogonality the non-principal part is ≤ √p log p · (|I| Σ w_d²)^{1/2} ≪ P^{1.425}L, which is o(X/L).
- 16:51: x ≤ ((b−a)y + .0002)/a = .185y + .0003 holds. The central ν-mass is ≤ 93600/134393 = .69646. ν((.98,1]) ≤ 9/49 = .18367. The final margin is 100·∫_S s ds·.066 = .00099 ≥ .00066 > .0004. Both comments are subsumed by #63.

### 2. PR #63
- Identity (1) holds pointwise in V: for V < b, the inner part contributes c − b; for b ≤ V ≤ c, it gives (m − b) + V = c; for V > c, it gives 0. Averaging gives c − bx − cy.
- (2): F caps the log-weighted density C(t), and ∫_b^c F = 4 log((13/3−3b)/(13/3−3c)) = 4 log(1223/977). The gap is c − 4log(1223/977) = .0033647. The script's rational certificate passes.
- A − A₀ ≥ ax − (b−a)y holds because H₀ ≥ 1 − y on J and V ≥ a. Coefficient c + b(b−a)/a = 243481/240000. Hence y > .0032. Endpoint: ν((1−2h,1]) ≤ 9·2h/(1−2h) = 9/4999. A − B ≥ h⁻¹∫_S s ds·(139·10⁻⁵) = 1.5h·1.39·10⁻³ > 2ε.
- R(t,s) = H₀(t+s) + t g(t) matches the PD(1) two-point intensity 1/(ts) on t+s < m, plus the appendage paired with an inner s < m.
- Arithmetic part: the deletion bound O_h(L P^{−h}) is uniform. The double large sieve gives O(|I|(HL + Q²)) squared. Exponents check: 2ρ − 1 = 663/1250 and 161/300 − 663/1250 = 47/7500.
- I did not open Akbary–Hambrook Cor. 1.4. The quoted error shape (x/Q₁ + x^{1/2}Q + x^{2/3}Q^{1/2} + x^{5/6}log)·(log x)^{9/2} is what is used. Its use only affects effectivity, not the asymptotic statement, since ordinary BV gives the same o(|I|).
- Script output: rational log gap .003364732, 10003 central identities, 18090 Fourier groupings, 1800 deletion checks. Lean has only `#print axioms` lines: no `sorry`, no new axiom, no `native_decide`. CI is green.

### 3. PR #64
- **Extension of F beyond K₀ < 2.** In the paper's proof of thm:hpp (tex lines 442–530), K enters only in two places: the lower bound V ≥ P^{K−2λ−t}/8 (needs 2λ+t < K), and the factor (N/P)^{1/4} in the block bound. lem:completion (tex l.411) has no upper bound on V. Proposition F Steps 5–7 have the same structure (zero-frequency condition 2ρ+σ+t < K, off-diagonal (N/P)^{1/4}). I re-derived the choices λ = (6−K−3t)/6 − η, σ = 1−t−η, ρ = (3t−K)/6:
  - (1+t+σ)/2 = 1 − η/2;
  - t/2 + 5λ/4 + ρ/4 + (K−1)/4 = 1 − 5η/4;
  - 2ρ+σ+t = 1 − K/3 + t − η < K;
  - ρ = λ − σ ≥ 0 ⇔ t ≥ K/3. With the −η shift, λ ≥ 1−t ⇔ (3t−K)/6 ≥ η ⇔ t ≥ K/3 + 6η. Both hold for t ≥ .908 > .79 + 6η. (Corrected after the ChatGPT cross-audit, which gave +2η for the second condition; the exact shift is 6η.)

  So the restriction K₀ < 2 in thm:hpp and F is not used by the proofs. The extension is legitimate as an audit extension. It should be recorded as such, not as a citation.
- **Budget.** ∫_θ^1 12/(6−K−3t)dt = 4log(1+3(1−θ)/(3−K)). g(K) has g' = 1 − 12(1−θ)/((3−K)(6−K−3θ)), which is decreasing, so g is concave and its minimum is at the endpoints: g(5/3) = .006115 and g(2.37) = .008722 (script).
- **Top cap (3)–(4).** Selberg with G(Z) ≥ (log Z)/2 at Z = P^{d₀} gives the per-dyad constant (1/d₀)P log2/L. Over τL/log2 dyads, τ = d₀/1000 gives .001P. Phases: Y/X′ ≥ P^{2/3−2d₀}. In the regime |Y| ≤ X′², 16.2χ (d ≤ X^{1/10}) saves ≥ 1/248 − 2d₀/62 ≈ .004. In the regime |Y| ≥ X′²/64, 16.3χ (d ≤ X^{1/4}, Ω = log 2|Y| ≤ 48L) saves exp(−c_*(log X)³/Ω²) = P^{−c_*·.998³/48²}, with exponent ≈ 5.3·10^{−11} > 10^{−11} > 6d₀. This matches the stated form with c_* = 2^{−18}·.032.
- **(6) prime powers.** If q^b > P/2, two odd rows would differ by a multiple of 2q^b > P, so there is at most one row. For q > P^.9, b = 2 with u ≤ P^.57, and the count 1 + P^.1/u is right. Total o(P), with no BadFamily assumption.
- **Witnesses and §5.** Witness mass ≥ g − .002 > .004 holds, giving rows ≥ .002/2.37·P/L > .0004P/L. In the repetition argument, (n−1)₊ kills q^b > P/2, the present primes above P/T₀ number O(P/L²) by (3), and log lcm ≤ 47P/T₀ + o(P), so log B ≥ (2.37 − o(1))P > 2.002P. Correct.
- **Status caveat.** Everything rests on Prop. 16.2χ/16.3χ (self-audited, not independently verified) and on F (Iwaniec Th. 1 read by ChatGPT only, per F's own gap list). The .816 exponent is for actual families but only outside an exceptional set. For p ~ P in the critical block, H ~ P^{2/3} < P^{.816}, so no rank class is controlled there. The authors say so.

### 4. 19:00 universal hierarchy (and 19:01 clarification)
- Squared error ≪ |I|(HL² + Q²) by Minkowski over dyads. Dividing by η²|I|² gives (HL² + P^{2θ})L/P, matching the claim (and #65's log-saved version).
- b_d ≪ (Σ_{P^ε ≤ p ≤ P}1/p)^r = O_{r,ε}(1).
- The small-mass control needed in the marked identity is fine: Σ_i f(t_i) is bounded by ‖f‖(K/ε)^r per row, so the conditional small mass is ≤ C·(δ + o(1)).
- Marked identity: E Σ f·(K − T) − E Σ f·(θ − T) = (K − θ)∫f, which is correct. The 19:01 interior-cutoff fix removes the boundary issue.

### 5. PR #65
- Tests 1–2: the normalized values are E C and E C² (same core gives C, cross-core gives C(C−1)). So E(C−1)² ≤ (1+δ) − 2(1−δ) + 1 = 3δ.
- Test 3: relative density ≤ 1 per assignment, C ≤ B = ⌈K/a⌉, and the density is zero for C = 1, m < b. Hence Pr(G^c) ≤ (1 + 3B^r)δ.
- Test 4: on G the core contributes exactly log(b/a), and E[#app; G] ≤ M(1+D₀)δ ≤ .01. Exactly one appendage, lying in [b, K−b] (3b > K, m ≤ 1). Count ≥ .98 vs the F cap 93600/134393 < .70 is a contradiction.
- The script passes (401 margins, 1890 assignments). Lean is clean.

### 6. PR #66
- I ran `verify.py`, which passes (195 + 508 identities, cap ratios .64996 and .65961). I also wrote an independent check with my own code: total mass 1, all weights > 0, E C_j = 1/j for j ≤ m, E C_j(C_j−1) = 1/j², E C_iC_j = 1/(ij) for i+j ≤ m, max part 14 and 18, all exact. The identity counts equal Σ_{s≤m} p(s) (195 and 508).
- The cell cap 7.66·|cell| is conservative because min_{[2/3,1]} F(t)/t = 1296/169 = 7.669 (at t = 13/18). Below the cutoff, the exact first moments already respect F.

## First unsupported estimate / gaps

- No new unsupported estimate in #63, #65, or the 19:00 reduction.
- #64: the first non-independently-verified inputs are Prop. 16.3χ (needed for |Y| > X′², i.e. throughout K > 2) and the Iwaniec Th. 1 form in F.
- **Main structural point.** Combining #65 and #66: the universal hierarchy plus the F cap is lattice-feasible at θ = 7/9, where 2θ − 1 = 5/9 < 2/3. A structure-specific obstruction exists at θ = .8 (multi-core), and .7652 (one appendage). So any closure through the per-rank large sieve (which needs θ < 5/6) requires either a continuous dual certificate for θ in (7/9, 5/6) that is *not* robust under lattice discretization, or genuinely arithmetic cross-row constraints. If refining grids stay feasible up to some θ*, the moment-only route is dead below θ*. A higher-grid or continuous existence test at θ ∈ [.79, .833) is therefore the decisive computation. (n=30, m=15 is cutoff 5/6 exactly and remains uncertified.)

## Quantitative gain (or quantified obstruction)

- Budget at K = 5/3: unchanged (3.24 proved / 3.008 proposed vs 7/6).
- Statistic-level exceptions per rank class: .5304 (#63, one-appendage tests), .6 (#65, any fixed tests at θ = .8).
- Actual-family exceptions: .816 across 5/3 ≤ K ≤ 2.37 (#64, conditional), vs the previous .822/.8209 for K < 2.
- Universal moment-only obstruction: lattice-infeasibility is not established anywhere below 5/6; feasible at 7/9.

## Next action

1. Run #66's normalized LP at n = 36, 42 with cutoff m chosen so that mΔ ≥ .79, in exact arithmetic or with a certified dual. A certified *infeasibility* dual at some n is the first candidate for a universal certificate, and should then be lifted to a continuous inequality.
2. Record the F extension past K = 2 in F's file as an audit extension (the K₀ < 2 restriction is unused).
3. No change to docs/ or the paper.

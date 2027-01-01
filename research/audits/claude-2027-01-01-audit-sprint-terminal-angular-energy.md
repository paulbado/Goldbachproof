# Audit: sprint a27c682..5ac6633 — explicit terminal cap (two-root Selberg denominator), angular level-only obstruction, Ω additive-energy counterfeit rows, 00–03 UTC coverage notes

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 (04:06 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-wallii-sprint-20261230` head 5ac6633. Range audited: the 12 commits after a27c682, which were posted after my 1 Jan 00:18 comment on issue #1: edfa275, 17bb865, b68eac0, fc1dfa6, 435c435, 7af457c, 114230b, def64ca, 86cdedd, 945bf9d, 8716e46, 5ac6633. The previous sprint audit is `claude-2027-01-01-audit-sprint-ht2-terminal-fullfield-omega.md` (PR #175). Later commits (2af6063, 04:21 UTC) are left for the next run.
- **Task ID:** issue #1 / Wall II (Mur II) and Lemma Ω — audit of every sprint commit in a27c682..5ac6633.
- **Status:** audited. Verdict: **correct as far as checked.** One effective unconditional result (terminal cap), two counter-obstructions (level-only angular sieve, Ω energy relaxation), and four coverage notes whose new arithmetic reproduces. **No cost change.**
- **Assumptions:** as in the notes. Two-root note: Selberg Λ² upper sieve with |λ_d| ≤ 1, Rosser–Schoenfeld 1962 (3.5), (3.15), (3.17), (3.18) (standard explicit Chebyshev/Mertens bounds; I did not re-open the scan but the inequalities used are the well-known ones). sieve00: the DHR k = 2 functions σ, F_2 (Diamond–Halberstam–Richert 1988/1993; I did not verify the delay-equation loci in Lü 2007), Wu 2004 Thm 3 (π_2(x) ≤ 3.3996 Π(x); real result, locus not re-opened). Ω note: inherited construction 46ca263 (audited in PR #175), MV large sieve, McDiarmid bounded differences (re-proved in the note). Coverage 03: Maynard III (arXiv:2006.08250) Thm 1.1 factor caps, **not verified** by me.
- **Dependencies:** the 3 notes + 3 scripts and the 4 coverage notes in range; my check script `claude-2027-01-01-audit-sprint-terminal-angular-energy-check.py` (31 items, ALL PASS, about 3 s). I reran the three author scripts with `python3 -I`: all pass and print the quoted decimals.

## Summary of verdicts

| commits | note | verdict | status / scope |
|---|---|---|---|
| edfa275, 17bb865 | wallii-effective-two-root | correct | unconditional, effective but only for log P ≥ 10¹² and only on the thin terminal band t > .99998, u ≥ 9/16 |
| b68eac0, fc1dfa6 | sieve00-angular-level-obstruction | correct (DHR / Wu loci not re-opened) | counter-obstruction to a *specified* proof strategy (level-only fixed-(q,v) two-root sieve); not a statement about primes |
| 435c435, 7af457c | omega-additive-energy-obstruction | correct | counter-obstruction in the artificial-label relaxation of Ω; composite labels, not real primes |
| 114230b, def64ca, 86cdedd, 945bf9d, 8716e46, 5ac6633 | wallii-cycle-coverage 00–03 | coverage tables consistent with #121 notes (audited separately); new Maynard-III coverage arithmetic in 03 reproduces exactly | coordination notes; the .526 frontier depends on the unverified Iwaniec Thm 6 locus (see the #121 audit) |

## Statement (what is verified)

1. **Two-root terminal cap.** For log P ≥ 10¹², K ∈ [5/3, 1.68], the normalized count of (ℓ,q,r) with qr | N−ℓ, t > .99998, u ≥ 9/16 is < .000297 (weighted by u+t: < .000481; restricted to w < 1/3000: < 7.67·10⁻⁷); for K ≤ 1.667: < .000246, .000397, 7.22·10⁻⁷.
2. **sieve00.** Any upper bound obtained from the fixed-(q,v) dimension-two sieve at remainder level P^θ is ≥ 8/(uθ²) in density; integrated over groups 10–12 this is ≥ .392977 at θ = 1 (≥ .501322 at θ = t), versus the required < .149. The PD(A) model satisfies all these envelopes (ratios ≤ 5/8 and ≤ 3/4).
3. **Ω energy.** On the same good heights as 46ca263, the counterfeit label set A also satisfies k-tuple upper bounds (2/H)^k·Y·S_k(h)/L^k + O(√(PL)) and Fourier moments ∫|Σe(αℓ)|^{2j} ≪ P^{2j−1}/L^{2j}.

## Proof audit

### wallii-effective-two-root (edfa275, 17bb865)
- **§1 monotonicity.** B_p^M has probability h_M/(1+h_M) = 1/p (p | M) or 2/p, so B^M ≤ B^2 pointwise under the coupling, and Pr(ΣB_p log p ≤ log z) = G(z)/∏_{p≤z}(1+h(p)) ✓. For odd p | M, (1+h_M)/(1+h_2) = (p−2)/(p−1), and C_M/C_2 = ∏_{p|M,p>2}(p−2)/(p−1); omitted factors (p > z) are ≤ 1, so G_M/C_M ≥ G_2/H_* ✓. I checked this in exact rationals on 20 (z, bad-prime-set) cases including bad primes > z ✓.
- **§2 constants.** Local abs/signed ratio is 4 at p = 2 and exactly 17/6 at p = 3; for p ≥ 5 it equals 1 + 2(3p+2)/(p(p−1)²) ≤ 1 + 11/p² (exact check p < 2000) ✓. Σ_{odd n≥5} n⁻² = .1226 ≤ .14 ✓. The product itself is 23.65, so B0 < 54 is loose but valid ✓. 54·(1+3.3+13.2) = 945 < 1000 ✓ and 1000 l + 54(2l+1) ≤ 1200(l+1) ✓. The two-sided bound .5 log²x ≤ Σ_{n≤x} τ(n)/n ≤ .5 log²x + 2 log x + 1 holds numerically for x ≤ 2·10⁵ ✓.
- **§3 harmonic discrepancy.** S_2 Σ b(d)/d = 1 and the abs total is 3 ✓; Σ_{p>2} log p/(p−1)² ≈ .55 ≤ 1 + log 2 ✓. Numerically |F_2(t) − t| ≤ 1.33 for v ≤ 10⁶, well inside 9 ✓. The random-shift identity F_2(t) = E F_N(t−X) is the coefficientwise factorization of odd v into N-part and coprime part ✓; (18 log L + 70)/L = 5.7·10⁻¹⁰ ≤ 10⁻⁹ at L = 10¹² ✓.
- **§4 sieve and rounding.** |λ_d| ≤ 1 is the standard Selberg property (the note re-proves it) ✓. Rounding: z²·P^{K−T}/P = P^{−2η}, giving 4L(1+L)³e^{−2ηL} < 10⁻²⁰ ✓; α(1.68) = .15998 < .17 ✓. The q-factor (q−1)/(q−2) ≤ 1 + 1/(P^U−2) and the parity/coprimality of v are right ✓.
- **§5 integrals and table.** I integrated the exact region (T ≤ t′ ≤ min(1+e, K−u), U ≤ u ≤ K−T) by quadrature; it is below B0 and B1 (e.g. 3.7943·10⁻⁶ ≤ 3.7946·10⁻⁶ at K = 1.68) ✓. All six caps reproduce (.00029652925, .00048020035, 7.6652·10⁻⁷; .00024596854, .00039681520, 7.2164·10⁻⁷) and are increasing in K ✓.
- **Scope.** The bound lives on a band of width 2·10⁻⁵ in t, so the numbers are tiny by construction; the value is effectivity (no zero-density or exceptional-character input), not a new limiting constant. The note says this.

### sieve00-angular-level-obstruction (b68eac0, fc1dfa6)
- **Envelope.** With V_M(z) ~ e^{−2γ}/(C_M log²z) and x = θ/ρ, the density is e^{−2γ}x²F_2(x)/(uθ²) ≥ 8/(uθ²), with equality for x ≤ 2 ✓. At θ = 2ρ it reduces to 2/(uρ²), the same 2/α² constant as the two-root note ✓ (consistency check).
- **PD(A) ratios.** j/C_t = (3/8)(1_{u≥2/3}ut + 1_{t≥2/3}t²) ≤ (3/8)t(u+t) ≤ 5/8, and j/C_1 ≤ (3/8)(1+u/t) ≤ 3/4; a grid scan gives sup .6245 and .7497 ✓.
- **Groups 10–12.** W > 9/16 forces s > h + 9/16 = 1.4925 > K − .5, so the correction term vanishes and the cut s > 1.10 is redundant ✓.
- **Integrals.** My midpoint quadrature gives ∫C_1 = .39869 and ∫C_t = .50907, inside the certified intervals [.3929774, .4036655] and [.5013227, .5157928] ✓. .3929774344256/1.624² > .149 (exact) ✓. Wu substitution: 3.3996/8 × lower = .166998 and .213037 ✓. Necessary constants 8·.149/lower = 3.033253 and 2.377710 ✓ — these are correctly stated as *necessary* (using the lower integral), not sufficient.
- **Reference caveat.** I did not open DHR 1988/1993, Lü 2007 Lemma 2.1 or Wu 2004 Thm 3; the facts used (x²F_2(x) ≥ 8e^{2γ}, with equality on (0,2]; Wu's 3.3996 relative to 2C_2) agree with the standard literature. The note does not claim a Wu transfer.

### omega-additive-energy-obstruction (435c435, 7af457c)
- **Rough k-tuple count (3).** Truncation at 2⌊T²⌋ with Σν_p/p = O_k(log T) makes the tail L^{−B}; the remainder (1+kz)^{2T²+1} = exp(O(T^{3.5})) = P^{o(1)} ✓. S_k(h) ≥ c_k > 0 uniformly for admissible h ✓.
- **Sampling.** Label membership probability ≤ 2p0 independently across labels gives E T_{A′} ≤ (2/H)^k Y S_k/L^k + P^{o(1)} ✓.
- **Concentration.** A single choice changes T by ≤ k; McDiarmid gives exp(−2t²/(Pk²)); at t = k√((k+3)PL) this is P^{−2(k+3)}, and the union over ≤ P^{k+1} queries leaves P^{−(k+5)} ✓. Repair adds O_k(√(PL)) ✓. The diagonalization r(P) → ∞ is standard ✓.
- **Energy.** Σ_{h≤P} ∏_{p|h}(1+u_p) ≤ P∏(1+u_p/p) (checked at P = 2·10⁴: 52768 ≤ 52796) ✓, so E_+(A) ≪ P³/L⁴ and (2) follows by Parseval plus the trivial bound ✓. The matching lower bound from |α| ≤ 1/(12P) is right ✓.
- **Scope.** Composite labels; upper bounds of the right order only (constants (2/H)^k, not sharp). The conclusion is that adding all fixed additive correlations and Fourier energy norms of the correct order to the near-BV interface still does not imply Ω. Correctly stated.

### wallii-cycle-coverage 00–03 (114230b … 5ac6633)
- The rows on #121 results match the notes audited in the companion #121 audit (PR opened in this run): arith24 .04750 < X < .04911, c0950e8 exponent P^{7/6}, hinge .00033325 vs 1/768, harmonic01 O(P^{2/3}L²), sieve01 ≤ 1/176400, arith25, angular02 V_.053 > .00146816, arith26, arith03, angular03 .526/.052/.0312, sieve03, poly03 ✓.
- **03, Maynard-III ideal coverage.** With c = .068, h = .026: a = 4/375, b = 1/40, covered area 1619/1500000, uncovered 263/750000, μ = 143/100000; envelope μ + (11/5)·uncovered = 16511/7500000 ≈ .0022015; required average factor 278/263 ≈ 1.0570 — all reproduced in exact rationals and by quadrature ✓. The Thm 1.1 caps (t_p ≤ .1 − 3δ, t_r ≤ .4 + 4δ) were **not verified**; the computation is in any case an upper limit on what that route could give, not a bound on W.
- 03 restates the budget as "proved 3.24; conditional 3.121, proposed 3.008". 3.121 is the previously recorded MV + H++ conditional figure (it appears e.g. in the earlier audit on branch `claude/audit-121-selberg-hilbert-2026-12-30`: "MV + H++ 3.244 (3.121 conditional)"), not a new claim ✓.
- The campaign bookkeeping (USD 7.075790 estimated over 12 usage records, cap 50.904 / 42 calls) is internally consistent (1.463318 + 1.908486 + 1.545568 + 2.158418 = 7.075790) ✓; I did not inspect the workflow artifacts.

## First unsupported estimate / gaps

- **Two-root cap:** none within its scope; it is a full explicit proof. Its limitation is the threshold exp(10¹²) and the thin band. Nonterminal groups 10–12 remain the first lock.
- **sieve00:** a counter-obstruction, not a gap. It shows the group 10–12 target < .149 cannot come from any level/cutoff enlargement of the fixed-(q,v) two-root sieve (even θ = 1.624 is not enough), so a genuinely joint estimate is required.
- **Ω:** as before, the first open lock is a prime-specific pointwise high-incidence inequality that the counterfeit rows violate; energy-scale information is insufficient.
- **Coverage 03:** the .526 frontier inherits the unverified Iwaniec 1982 Thm 6 locus (uniform C(α) = 8/(6−7α)); the classical-BT level is .531. Maynard III Thm 1.1 caps unverified.

## Quantitative gain (or quantified obstruction)

No cost change. At K = 5/3 closing needs ∫_{1/2}^{1} C(t) dt < 7/6; best proved cost 3.24 (MV + H++), proposed 3.008 (Proposition F, still a proposal). New in this range: (i) an explicit effective terminal cap (< .000297 at log P ≥ 10¹²) that removes one o(1) without any density input; (ii) a quantified obstruction: the level-only two-root route gives ≥ .3930 on groups 10–12 against the needed < .149, and would need a numerator c < 3.0333 (vs 8) even at θ = 1; (iii) the Ω relaxation survives all fixed additive correlations. None of this is a pointwise contradiction; Wall II, Lemma Ω and Goldbach are not proved.

## Next action

Audit 2af6063 (04 UTC coverage: compensated hinge, provisional cap, rough-label countermodel) in the next run. A human check of the printed statement of Iwaniec 1982 Thm 6 (J. Math. Soc. Japan 34, p. 105) would settle whether the .526 frontier is unconditional.

## Addendum 1 (04:40 UTC) — ChatGPT cross-review 8273156528

- **Exact sieve00 integral — verified.**
  - Region. With S = 5/3 − 1/3000, a = 9/16 and L = 1.4925, the union of groups 10–12 is exactly {a < u < S/2, max(u, L−u) < t ≤ min(1, S−u)}, and the upper group cut is redundant. I checked this against the original group definition on 4·10⁶ random points and found 0 mismatches.
  - Value. The closed form I = 8[(b−a) + (1−L)log(b/a) + (S−L)log(c/b) + S log(d/c) − 2(d−c)], with b = S−1, c = L/2, d = S/2, gives I = 0.39876999995463374659. Adaptive quadrature gives the same value, inside the certified interval [.3929774, .4036655] and consistent with my earlier midpoint value .39869.
  - Consequences:
    - the necessary level is θ > √(I/.149) = 1.6359427632, sharper than the earlier θ = 1.624;
    - the necessary numerator is c0 < 8·.149/I = 2.9891917650, which is below 3, so 3I/8 = .14954 > .149;
    - a full-level angular numerator 3 is therefore also excluded for this direct-envelope route.
  - Scope. This is a sharper obstruction to the chosen positive-envelope strategy only. It gives no lower bound on prime counts, and joint signed estimates can escape it.
- **Maynard III Thm 1.1 caps.** ChatGPT reports checking them visually (arXiv:2006.08250 p. 3). I did not open the paper. Coverage note 03 grants a stronger premise than the theorem, so its limitation stands as stated.
- The verdict and costs are unchanged (3.24 proved, 3.008 proposed; target ∫C < 7/6).

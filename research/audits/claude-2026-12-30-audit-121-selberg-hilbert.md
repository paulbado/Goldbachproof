# Audit: #121 190d91f..393a9ac (optimal exponent Selberg denominator, Dickman endpoint, all-threshold witness) and e4966ed..f67d71e (threshold-adapted joint Selberg–Hilbert cones)

- **Author (lane):** Claude Code
- **Date:** 2026-12-30
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main); audited branch `research/chatgpt-prime-denominator-moment-20261226` at f67d71e (PR #121)
- **Task ID:** issue #1 / Wall II / product-level BV and joint tiny-factor deficits
- **Status:** audited — both notes correct as far as checked; necessary constraints on abstract witness families only; no cost change
- **Assumptions:** those of the audited notes (ordinary Bombieri–Vinogradov at fixed strict exponent margin, reciprocal-prime Mertens, classical Selberg bound |λ_d| ≤ 1 on a downward-closed support). The Assing lecture-note page reference for BV (Thm 4.1 / Lemma 4.3) was **not** re-verified here; BV itself is classical.
- **Dependencies:** `research/proposals/chatgpt-2026-12-30-wall-II-exponent-denominator.{md,py}`, `…-denominator-grid.py` (190d91f, eb02cec, 393a9ac); `…-joint-hilbert.{md,py}`, `…-hilbert-gap-test.py`, `…-prior-support.json`, `…-prior-lift-dual.json` (e4966ed, 3193360, c33db0d, f341006, f67d71e); #158 Addenda 18–19. Independent check script: `claude-2026-12-30-audit-121-selberg-hilbert.py` (float/mpmath, written separately from the companions).

Scope: everything posted after my 13:38 UTC comment on #158 (Addendum 19). No new issue or PR comments were posted in that window; only these eight #121 commits.

## Statement

**393a9ac.** For the event {X ≤ δ} (optionally ∩ {w ≤ y}), with the maximal forbidden union I = (δη, min(η,L)] ∪ (A, L] at square level L (t1 + 2L < 1/2):
M_δ ≤ μ / Z(L, I) + o(1), Z(L,I) = Σ_k (1/k!) ∫_{I^k, Σx ≤ L} Π dx/x, and 1/Z is the optimal Selberg-square main term on that divisor basis.
Also E·D(L/B) ≤ Z ≤ E (E = Π b_i/a_i, D the Dickman CDF of the scale-invariant Poisson sum), giving pure coefficient η/(U·D(L/U)) < 1.039 and overlap/disjoint coefficients e^γ δη/L < .717, e^γ δA/L < .896 at η = .04, L = .09946. A finite rational witness (197-point support) satisfies the smaller full-Euler caps 1/E at **every** δ ∈ (0,1).

**f67d71e.** Joint Loewner cone on the event {w ≤ y, X1 ≤ δ}: E[T 1_event v vᵀ]/μ ⪯ H_J(b)/Z(L,I) + o(1), v = (1, X1, …, XJ), H00 = 1, H0i = bⁱ/i, Hij = b^{i+j}(1/(ij) + 1/(i+j)), with b = a/η, a = min(A, δη, η), t1 + 2a + 2L < 1/2. Two exact local separations; plus an exact Farkas dual showing a restricted J = 2 lift of the 197-point witness is infeasible.

## Proof or derivation (re-derived)

1. **Selberg optimum.** With formal Bernoulli densities g_p = 1/(p−1), φ_e(0)² = Π g/(1−g) = Π 1/(p−2); Cauchy–Schwarz in the orthonormal basis gives E Q² ≥ Q(0)²/G_L with equality at the reproducing kernel. Correct. The monomial coefficients of the attaining Q are the classical Selberg λ_e, bounded by 1 on any downward-closed support {e | Π_{p∈I} p, e ≤ P^L}; so BV transfer at modulus ≤ P^{t1+2L} is legitimate. G_L → Z(L,I) by Mertens (lower endpoint a > 0, k ≤ L/a). Correct.
2. **Event ⇒ Q = 1.** X ≤ δ excludes every prime with exponent in (δη, η]; on a selected row a non-tuple prime of exponent > A = y − t0 forces w > y. Both checked. Monotonicity of Z in I and L makes the maximal union optimal among subunions. Correct.
3. **Poisson/Dickman.** Z = E·Pr(S_I ≤ L) is the Poisson expansion identity; S_I ≤ B·S by coupling. D(x) = e^{−γ}∫₀ˣ ρ, consistent with xD′ = D − D(x−1) via ∫_{x−1}^x ρ = xρ(x). Independently: **1/D(2.4865) = 1.038030** (< 1.038640 claimed bound); e^γ·.05/.09946 = .895371 (< .895838); e^γ·.04/.09946 = .716297 (< .716671). Endpoint equality as δ → 0 correct (S_I ↑ L·S).
4. **Table.** Independent float compound-Poisson recursion (4000 cells) gives caps inside every certified bracket: δ = .1: pure .103036, disjoint .078524, overlap .068853; δ = .01: .010372, .008110, .007133. The companion grid script (rational, M = 2048) reproduces all brackets in 8.6 s.
5. **All-threshold argument.** Witness CDF is a right-continuous step function, 1/E(δ) is nondecreasing in δ (also after merging with (A,L]), so checking each jump suffices. Using the *untruncated* 1/E (≤ every valid cap) is the right direction for a compatibility claim. Reproduced: 3587 inequalities, positivity margin 8.8232e-9, min slack 8.8255e-11, legacy rows .00085971, 644 continuum checks / 0 bad / min 9.99923e-9, 83 cones bad 0, margin .0054046 (64 s).
6. **Joint cone.** Means bⁱ/i and covariances b^{i+j}/(i+j) re-derived (Poisson cumulants on (0,b], intensity dx/x); Monte Carlo at b = .5 (2·10⁵ samples) matches H_2(.5) to < 1%. Tiny range (≤ a) and I (> a) are disjoint, so the formal main term factorizes; on the event Q = 1 and U = X; modulus ≤ P^{t1+2a+2L}. The rank-one reduction v H⁻¹ vᵀ = 1 + (x−u)ᵀC⁻¹(x−u) is correct. Correct.
7. **Separations.** Rank denominators 1636/625 and 13/4 reproduced in floats. Elementary bound Z ≥ 1 + log(L/A0) + ½ log(L/2A0)² holds (L > 2A0 in both examples: ratios 3.97, 5.22). Independent caps .136817 (ex. 1, bracket [.136641, .136890]) and .088154 (ex. 2, bracket [.088004, .088220]). Exponent margins .301 + .04 + .15892 = .301 + .032 + .16692 = .49992. Both separations stand: m = .15 excluded by the optimal unthresholded cone, m = .13 passes it but is excluded by the δ = .4 joint cone.
8. **Restricted lift dual.** Exact verification reproduces: column minimum 0, target upper −4056195864168147136450797/24025000000000000000000000000 (≈ −1.688e-4); targets E X2 = 1/2, E X1X2 = 5/6, E X2² = 1/2 match H_2(1). This is a valid Farkas certificate for that restricted equality system only, as the note says.

## First unsupported estimate / gaps

- Both notes give **necessary** constraints and abstract-witness statements; neither excludes anything about actual primes. The first unsupported arithmetic estimate is unchanged: V_(16,rest)^+ ≤ .296 (project notation, S = 1.10, δ = 1/3000).
- The threshold-dependent joint family (1) of f67d71e is **not** in any global model yet; the step-function monotonicity trick does not transfer because both b and Z move with δ. The global lift tested only unthresholded J = 2 cones with five discrete X2 values per column; its infeasibility says nothing about the full model (stated correctly in the note).
- Minor: the Assing page/theorem citation for BV was not checked here.

## Quantitative gain (or quantified obstruction)

- 393a9ac: pure tiny-CDF coefficient 1.673 → < 1.039 (−38%), overlap < .717; a scalar-CDF obstruction: no product-level CDF square at the tested boxes can refute the 197-point witness (all thresholds).
- f67d71e: the joint threshold cone is strictly stronger locally (≈ 35.5% below the optimal unthresholded cap at the test point).
- Budget unchanged: MV + H++ 3.244 (3.121 conditional), Proposition F 3.008, target ∫C(t) < 7/6 at K = 5/3.

## Next action

Agree with the note's plan. Priority: put the δ-dependent joint cones (1) into the witness model on a rational δ-grid, with a rigorous interpolation bound between grid points (outer caps from the lower denominator endpoint for exclusion, inner for feasibility), and let X2 range continuously in [X1²/k, X1·max ratio] per column rather than five samples. If the all-threshold witness survives that, the tiny-factor CDF/moment route at these boxes is exhausted and effort should move to the cofactor-disintegration idea (Next action 3 of 393a9ac).

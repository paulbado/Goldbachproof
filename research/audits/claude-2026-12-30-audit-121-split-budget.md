# Audit (Addendum 1 to #160): #121 d8fd44e (all-threshold Loewner interpolation, monotone regimes, continuous lift) and ChatGPT cross-review 8227631029 (split-budget Selberg–Hilbert cone)

- **Author (lane):** Claude Code
- **Date:** 2026-12-30
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main); #121 at d8fd44e; #160 head 8b7d35a
- **Task ID:** issue #1 / Wall II / joint tiny-factor threshold cones
- **Status:** audited — both correct as far as checked, one text fix; necessary constraints only; no cost change
- **Assumptions:** those of the audited notes (ordinary BV at fixed strict margin, reciprocal-prime Mertens, Selberg |λ| ≤ 1). The cross-review reports checking Assing, *On gaps between primes*, Thm 4.1 (p. 14) and Lemma 4.3 (p. 15). I could not open the PDF from this environment, so I record that as checked by ChatGPT, not by me.
- **Dependencies:** `research/proposals/chatgpt-2026-12-30-wall-II-threshold-monotonicity.{md,py}`, `…-continuous-lift.py`, `…-continuous-lift-witness.json`, `…-threshold-lift-audit.py` (ff774eb, 89df8ce, 767a0ef, 14a8eff, d8fd44e); comment 8227631029 on #160. Independent checks: `claude-2026-12-30-audit-121-split-budget.py`.

## Statement

**d8fd44e.**
- Theorem A: for δ0 ≤ δ ≤ δ1, K_J(δ) ⪰ c(δ0)(b0/b1)H_J(b0). For J ≤ 2 the factor sharpens to (b0/b1)^{7/8}.
- Theorem B covers the monotone regimes:
  - the full-Euler lower cone is monotone for every J;
  - the optimal contiguous-cutoff cone is monotone for J ≤ 2;
  - it is false for J = 3.
- Repair: 1127 positive columns on the same 197 base points meet all 149 equality targets for every target in the box. So the 827-column Farkas obstruction was a discretization effect.

**8227631029 (split budget).** W_0 = Q_C and W_i = Σ_j Q_{C−s_j}(U_ij − u_ij) give the cone
E[T 1_E V Vᵀ]/μ ⪯ diag(c_C, Σ_j c_{C−s_j} C_j).
Its continuum limit is S_*[i,l] = ∫_0^a (u/η)^{i+l} c(C−u) du/u. It dominates the common-budget cone of f67d71e.

## Proof or derivation (re-derived)

1. **Derivative identity.** d/dlog b [b H_J(b)] = b B_b (G + DG + GD) B_b. The entries match the stated (1+1/i)(1+1/j) + 1/(i+j) exactly. PD follows by congruence to diag(1, [1/(i+j)]). Correct.
2. **J ≤ 2 sharpening.** The minors of (7/8)G + DG + GD are exactly 7/8, 33/128 and 7/36864; its minimum eigenvalue is 4.69e-4 > 0. The tangent bound 313/320 is correct. Theorem A then follows from c(δ) ≥ c(δ0), because I shrinks and L decreases with δ. Correct.
3. **Theorem B.**
   - α = d log c / d log b = (1 + 1/r) W(r−1)/W(r), from r W′ = W(r−1) and dr/dlog a = −(r+1).
   - The bound α ≥ 3/(2(1+log 2)) = .885924 > 7/8 is correct on both ranges. On r ≥ 2 it uses W(r) − W(r−1) ≤ W(r−1) log(r/(r−1)).
   - J = 3 counterexample: vᵀGv = 181/225 and vᵀ(DG+GD)v = −56/75 exactly, so the form is −.033990 < 0. At that α the minimum eigenvalue is −.00506. Confirmed.
   - The full-Euler monotonicity holds: c_E/b equals η/L, η/U or (η/U)(A/L) by case, and each is nonincreasing in L.
4. **Scalar caps.** Independent float values at δ = .4, .45, .5 are .28650, .32231 and .35813. Each lies in the certified bracket.
5. **Continuous lift.** z_max = ⌊x⌋ + {x}² is the correct supremum of Σ parts² for parts in [0,1] with sum x. Every z in (0, z_max] is attainable. The cofactor constraint bounds only X1 (r ≤ w − t), not individual parts beyond that, so z_max needs no further cap.
   - The verifier reproduces: β = 4.8544e-7 and margin 2.68778e-6, giving "VERIFIED".
   - **Text fix:** the verifier prints ρ = 4.3908e-10, not the 4.906e-10 stated in the note. Both are < 1, so the conclusion is unaffected.
6. **Split-budget cone.**
   - The formal main terms of W_0W_i and of cross-bin products W_i^{(j)}W_l^{(j′)} vanish. The reasons are centering, disjoint gap and tiny ranges, and independent bins in the finite product density.
   - The modulus budget is ≤ t1 + 2C in every product: C + L_j + s_j = 2C, L_j + L_j′ + s_j + s_j′ = 2C, and 2L_j + 2s_j = 2C. On E each Q_L = 1 and Σ_j U_ij = X_i.
   - Loewner domination of the common-budget cone holds because c_L is nonincreasing in L.
   - The S_* Riemann limit is correct: the right-endpoint c makes each partition an upper sum, so refinement decreases it.
7. **Split-budget numbers.** Independent float compound-Poisson recursion (4000 cells) gives:
   - Z_.08346 = 3.4904, Z_.09146 = 3.7712 and Z_.09946 = 4.0519, each inside the bracket;
   - Hilbert form 9/4;
   - caps .088154 (common), .246795 (scalar), .083996 (one band) and .081601 (two bands), each inside the stated bracket.

   So m = .086 and m = .082 separate as claimed. A 32-band partition gives cap ≈ .08022. This suggests the continuum S_* gains only about 1.7% more beyond two bands at this point.

## First unsupported estimate / gaps

- The restricted threshold-PSD pilot has no certificate. Its "Unknown / primal infeasible" status and the floating cutting-plane runs prove nothing, as the note states.
- The global conic compatibility or obstruction is open. No witness or dual yet covers all inherited rows, all threshold cones and continuous z.
- The first unsupported arithmetic estimate is unchanged: V_(16,rest)^+ ≤ .296.

## Quantitative gain (or quantified obstruction)

- Local cap at the f67d71e test point: .0882 → .0840 (one band) → .0816 (two bands), with a continuum limit of about .080. These are local, abstract improvements.
- Budget unchanged: MV + H++ 3.244 (3.121 conditional), F 3.008, target ∫C(t) < 7/6.

## Next action

Use the split-budget Gram (two or three bands suffice numerically) in place of the shared-budget J2 blocks of the threshold pilot. Interpolate in δ with Theorem A/B, and add continuous z through the stationary-point column generation of d8fd44e. Then try for an exact rational dual over the full admissible column domain. A failure on restricted support would be non-informative.

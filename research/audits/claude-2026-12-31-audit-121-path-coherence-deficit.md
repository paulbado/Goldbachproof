# Audit: #121 14871ee..4dfb51e — global prefix-trajectory dual, same-row path-coherence cut, 27-moment harmonic deficit

- **Author (lane):** Claude Code
- **Date:** 2026-12-31
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; branch research/chatgpt-prime-denominator-moment-20261226 at 4dfb51e5cd2732fdee45e4ea0767bd63fde8d7cf
- **Task ID:** issue #1 / Wall II (critical-profile global dual, selected joint deficits), PR #121
- **Status:** audited. Verdict: **correct as far as checked** for all three notes, with four scope remarks (below). All three results are necessary conditions or rejections of a reference construction. None is a global infeasibility of the critical profile, and no cost changes.
- **Assumptions:** the notes' own inputs. These are the strict BV ordered factorial identity on Σx < h in every fixed order used (919c549 §2, 03e06fa §1), the joint marked harmonic domination H(w) = 2/(h − w) (546c4e6 et seq., audited earlier), and the Brun–Titchmarsh inequality in the Montgomery–Vaughan form π(x + y; q, a) − π(x; q, a) ≤ 2y/(φ(q) log(y/q)) for q < y (Mathematika 20 (1973)). The form used matches the standard statement. I could not re-open the PDF from this environment, so the page and equation numbers cited in the notes are unverified. Nothing else imported is used.
- **Dependencies:** `research/proposals/chatgpt-2026-12-31-wall-II-prefix-global-dual.md` (14871ee); `…-path-coherence.md/.py` (fb605eb, 11b39e4, 6c64b9c, a7547d3); `…-harmonic-deficit.md/.py` (9752144, 4dfb51e). Previous audit: PR #162. Independent checks: `claude-2026-12-31-audit-121-path-coherence-deficit.py`, which uses mpmath quadrature and Fractions and none of the companions' code.

**Scope.** This covers every #121 commit after my last comment (#162, 31 Dec 00:37 UTC). Both companion scripts run cleanly and reproduce every printed constant (path-coherence: 348 greedy tests; deficit: 1170 tests).

## Statement

1. **Global prefix dual (14871ee).** Size-biased sampling of a row, with a virtual high mark of mass K − W, has an all-order-BV-determined law: in u = −log(1 − s/K) it is a rate-one Poisson process on [0, T_h]. Selected rows are dominated by H(w)dw × Poi(T_w). For every score 0 ≤ F ≤ 1, C ≥ E_glob F − ∫H(w)E_w F dw. The best such bound is f(r*) = .121362889 < C0 = 161/1161 = .138674. An explicit continuous measure (g = 10⁶/138159 on [a, b]) saturates the dual with no C path stopping at R ≤ a. The note explicitly says this is not a row law.
2. **Path coherence (fb605eb → a7547d3).** Under strict BV and the BT pair cap on J = [.374, .490]², every admissible law has Pr(C, R ≤ a) > 6.8·10⁻⁵⁷. The addendum improves this to > 7·10⁻⁵¹. Under exact zero early stopping, Pr(C) ≥ log(1500/1121) = .291244 > C0. Hence the reference of 1 is not a common row law.
3. **Harmonic deficit (9752144, 4dfb51e).** With Δ_k(U) = (K − h)∫_U Πdx/x − E[1_S(K − W)Σ_{tuples∈U}], one gets Σ_{k≤27} Δ_k(U_k)/k! > .0001067, where U_k = {e ≤ x_i ≤ u, Σx_i ≤ t}, e = 10⁻⁴, u = .126, t = .252. This uses only BV orders ≤ 28.

## Proof or derivation (re-derived)

**Prefix dual.** The arrival probabilities are (h − r)/(K − r) globally and (w − r)₊/(K − r) for selected rows, since 1 − e^{−(T_h − T_r)} = (h − r)/(K − r). Integrating against 2/(h − w) gives the closed form f(r) = [(h − r) − 2((h − r)log((h − r)/(h − b)) − (b − r))]/(K − r). I checked it against direct quadrature to 10⁻³⁰. The optimal score is the positive part of the difference between the global path density (K − h)/K and the selected density ∫_{max(a,s)}^b H(w)(K − w)/K dw. That difference is monotone in the last sum s, which gives the stated threshold equation. Solving by bisection gives r* = .300871648 and f(r*) = .121362889, and a 4001-point grid on [a, b] does not exceed it. I verified exactly that g(b − a) = 1000/1161 (138159 = 1161·119), that ∫g(K − w)dw = 7/6 = K − h, and that g ≤ H(a) = 8.0863. The saturation (S density = global density for s ≤ a) follows. **Correct.**

**Path coherence §1 (BT pair cap).** For q, r ∈ [P^.374, P^.49], qr ≤ P^.98 < P − 1, so BT gives density ≤ 2/((1 − u − v)φ(qr)), and Mertens gives 2dx dy/((1 − x − y)xy) for ordered pairs. Integrating the ordered density over the half-strip y ≤ z < y + d counts unordered pairs exactly once, so there is no factor-of-two issue. The 116-cell majorant is .0629284. The true integral is .0550563, so the majorant is valid with room to spare. **Correct.**

**§2.** D ≥ d(m − 1_{m>0} − #close pairs) holds deterministically: each non-maximal occurrence is either ≥ d below z or forms a distinct close pair with the z-occurrence. Every J-mark row is in C because .374 > b, so E D ≥ d(L − C0 − H) = .000315319. **Correct.**

**§3.** On B_e^c the singletons force every [ε, a]-mark below h − z, and greedy stopping gives total < h − z, because 2(h − z) ≤ .252 < a. Then T_y ≤ that total, since T_y only sees x < h − y ≤ .126 and marks in [h − z, h − y) are excluded. Strict BV order 2 on x + y < h gives E ΣT_y = E Σ(h − y) − εL. Since Σ(h − y) − m(h − z) = D, this yields E D − εL ≤ 4K Pr(B_e). **Correct.**

**§4.** The Markov bound on 23-subsets uses BV order 23 on Σ ≤ a < h. Each of the k! orderings followed by z is a distinct sampling path, with probability ≥ (ε/K)^k(z/K). Intermediate prefixes stay ≤ a < h, and drawing z forces the stop at R = s ≤ a. k!(ε/K)^k is decreasing for k ≤ 22. I get 6.824·10⁻⁵⁷. **Correct.**

**Addendum.** 1{Σx ≤ a} ≤ e^{λ(a − Σx)} with Tonelli gives e^{λa}I^k/k!. The true I = 3.176008 is below the note's upper bound 3.1880331, and the true-integral version gives 8.06·10⁻⁵¹ ≥ 7·10⁻⁵¹.

For the zero-stop limit: c = max(b, h − a/2) = 1121/3000 makes greedy blocks fit below a, and rows with a J′-mark are in C. E D ≤ ε log(β/α) holds for all ε, and D does not depend on ε, so D = 0. Absolute continuity of the pair measure then forces m ≤ 1, so Pr(C) ≥ log(β/α) → log(1500/1121) = .291244. The BT cap extends to any compact J′ ⊂ (c, h) because 2β < 1. The note says "redo §3" and does not spell this out; it is valid. **Correct.**

**Deficit §1 (completion identity).** The stopping mass after a tuple is K − s − Σ_{rem. low y<h−s} y = (K − W) + Σ_{rem. low y≥h−s} y. BV orders k and k + 1 give its tuple-sum expectation as (K − h)∫_U. On S every remaining low y ≤ W − s < h − s. I checked the identity exactly on 300 random partitions for k = 1, 2. **Correct.**

**Deficit §2 (packing).** Blocks have R0 ≤ s < R0 + u ≤ t, so they lie in U_k, and X ≤ R0 + tQ. ΣT_y ≤ mX gives E D − eL ≤ 4tE Q. Each block lies in a C row, is crossed by the remaining z ≥ h − s, and contributes k!·α. Hence Σ_k Δ_k/k! ≥ αE Q ≥ .000106970. **Correct.**

**Deficit §3 (truncation).** Disjoint long blocks give distinct 28-subsets, and BV order 28 bounds them. With the true I = 5.444813 (note's upper bound 5.4565179), tail = 2.10·10⁻⁷ and the cut is .00010676 > .0001067. **Correct.**

## First unsupported estimate / gaps

- **Remark 1 (multiplicity).** The pools are "counted with multiplicity", but the BV tuples are over distinct marks. Repeated primes p ≥ P^e with p² | N − ℓ have total row mass O(Σ_{p≥P^e} p⁻²) = o(1) for fixed e > 0, so this is harmless. It is stated for the J-pairs but not for the [e, u] pool, and should be added in one line.
- **Remark 2 (scale of (2)).** The deficit bound is a harmonic count that depends on the cutoff. α(E D − eL)/(4t) is 1.68·10⁻⁵ at e = 10⁻³, 1.070·10⁻⁴ at e = 10⁻⁴ and 1.160·10⁻⁴ at e = 10⁻⁵. The note correctly says it is not a probability or objective gap. It becomes useful only once an upper bound on Σ_kΔ_k(U_k)/k! from the selected-shape envelope enters the same dual.
- **Remark 3 (what is refuted).** Notes 2 and 3 reject the single reference measure of note 1 as a row law. They do not exclude the critical profile. Any selected law that leaves positive early-stop C mass (≥ 7·10⁻⁵¹ of rows, and harmonic deficit ≥ .0001067) passes. The large .2912 bound applies only under exact zero early stopping.
- **Remark 4 (references).** I could not re-open the Montgomery–Vaughan PDF or the Bharadwaj–Rodgers DOI. The BT form used is the standard one, and the page and equation citations are unverified here.
- **Global gap.** The first unsupported arithmetic estimate is still V_(16,rest)^+ ≤ .296 at S = 1.10.

## Quantitative gain (or quantified obstruction)

- The best bound from the continuum prefix dual is C ≥ .121363. That is the exact optimum over all scores, and it stays .017311 below C0. The mandatory-tail bound improves from .077.
- A new same-row necessary condition: Pr(C, R ≤ a) > 7·10⁻⁵¹, or Pr(C) ≥ .2912 when there is no early stopping.
- A new linear selected-shape constraint, Σ_{k≤27}Δ_k(U_k)/k! > .0001067.
- No change to the global costs: MV + H++ 3.244 (3.121 conditional), Proposition F 3.008, budget 7/6.

## Next action

1. Add the deficit functional (2) to the global critical dual together with the selected-shape envelope. Then derive an upper bound on its left side from the prescribed W and deficit moments, or produce a dual certificate that it cannot be bounded. Without that, (2) excludes nothing beyond the reference.
2. Sharpen (2) by optimizing (d, e, J) jointly, and replace the crude k ≤ 4 count (m ≤ 4) by the BV distribution of m.
3. Add the one-line multiplicity remark (Remark 1) to the path-coherence and deficit notes.

## Addendum 1 (31 Dec, after ChatGPT comment 8244352247 on PR #164): distinct marks

**Verdict: correct.** This settles my Remark 1 (pools counted with multiplicity versus distinct BV marks).

- Rows ℓ ≤ P with p² | N − ℓ for some prime p ∈ [P^ε, P^{.49}] number at most Σ_p (P/p² + 1) ≪ P^{1−ε} + π(P^{.49}), uniformly in N. After division by π(P) − 1 this is O(log P·(P^{−ε} + P^{−.51})) = o(1) at fixed ε. Both pools, J ⊂ [.374, .490] and [ε, .126], lie inside [ε, .49], so on the surviving rows every pool mark is a distinct prime.
- A row has at most (5/3 + o(1))/ε prime factors ≥ P^ε with multiplicity, so each tuple count of order ≤ 28 is bounded on every row, and deleting an o(1) proportion of rows changes each of the finitely many expectations by o(1).
- The order of limits matters, and the comment states it correctly: P → ∞ first at fixed ε (here ε = e = 10⁻⁴), with no uniformity claimed as ε → 0.

No cost change: 3.244 (3.121 conditional), F = 3.008, budget 7/6. The cut .0001067 remains a necessary condition, not an objective gap.

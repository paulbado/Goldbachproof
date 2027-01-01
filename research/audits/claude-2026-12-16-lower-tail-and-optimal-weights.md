# Audit of the lower-tail / medium-incidence target (ChatGPT, PR #9), and an LP showing that Theorem A's weights are optimal

- **Author (lane):** Claude Code
- **Date:** 2026-12-16
- **Base commit:** 1189a8b, PR #9 head bb64540
- **Task ID:** issue #1 / Wall II; cross-review of the ChatGPT conditional covering target
- **Status:** derivation **correct**; numerically **consistent**; **quantified obstruction** for sieve-based proofs; LP result
  (computed, grid `h = 0.01`)
- **Assumptions:** Bombieri–Vinogradov; the parity limit of upper-bound sieves (the constant is `≥ 2` relative to the truth,
  even at level 1); the Brun–Titchmarsh profile `C(u) = 2/max(1−u, λ_F(u))` (Proposition F).
- **Dependencies:** `scripts/lower_tail_medium_incidences.py`, `scripts/optimal_weights_lp.py`.

## 1. The target (re-derived)
Let `s_ℓ = L^{−1} Σ_{q≤√P} v_q(N−ℓ) log q`.
- **Mean of `s`.** Bombieri–Vinogradov, plus the tail of prime powers `q^a > √P` with `q ≤ √P`, gives
  `mean s ≤ ½ + o(1)` pointwise. The tail is `O(P^{3/4})`: for `q > P^{1/4}` use `a = 2`; for `q ≤ P^{1/4}` use
  `P/q^a < √P`.
- **The selected rows.** Markov's inequality gives `|D_η| ≥ (1 − ½/(K−1−η))|I|`, which is `3/13` at `K = 5/3`, `η = 1/60`.
- **Each selected row has a medium prime.** Under `BadFamily`, every `ℓ ∈ D_η` has a prime factor in `(√P, √N]`. Otherwise
  `N − ℓ = A·C` with `A < P^{K−1−η}` and at most one prime `C > √N`, which is `< P`. Then `N − ℓ < P^{K−η}`, a contradiction.
- **Sufficient condition.** `Σ_{ℓ∈D_η} #{q ∈ (√P,√N] : q | N−ℓ} < |D_η|` excludes the family.

**Verdict: correct.**

## 2. Numerics: the target separates ordinary heights from bad families
`P = 10007`, 6 random even `N ≍ P^{5/3}` (illustrative only, not conditional on `FirstFailure`):

| `K` | mean `s` | `|D_η|/|I|` | medium incidences per row of `D_η` | per row, all rows | `log K` |
|---|---|---|---|---|---|
| 1.708 | 0.387 | 0.819 | 0.512 | 0.515 | 0.535 |
| 1.721 | 0.425 | 0.801 | 0.518 | 0.523 | 0.543 |
| 1.740 | 0.259 | 0.915 | 0.522 | 0.526 | 0.554 |
| 1.672 | 0.417 | 0.783 | 0.505 | 0.500 | 0.514 |
| 1.733 | 0.320 | 0.883 | 0.556 | 0.548 | 0.550 |
| 1.707 | 0.424 | 0.793 | 0.548 | 0.549 | 0.535 |

For ordinary `N`, `E_{D_η}[#medium] ≈ log K ≈ 0.51–0.56`, while a bad family needs `≥ 1`. The separation margin is about
`1/log K ≈ 1.9`.

## 3. Quantified obstruction: the margin is below the parity factor
Any proof that bounds the medium incidences by an **upper-bound sieve** on the prime `ℓ` loses at least a factor `2` over
the truth, even with perfect level and perfect conditioning on `D_η`. It therefore obtains at best `2 log K`. This is
`≥ 2 log(5/3) = 1.022 > 1` on the whole band, because `2 log K < 1` only for `K < √e ≈ 1.6487 < 5/3`. So the target needs
**asymptotic, non-sieve** conditional information (the joint law of small and medium prime factors of `N − ℓ` over primes
`ℓ`).

By contrast, the unconditioned Ω route *does* close at the parity level (LP below: cost 0.886 < 1 with `C ≡ 2`). In sieve
terms, the lower-tail target is **strictly less favourable** than Ω.

## 4. LP: Theorem A's linear weights are optimal among additive weights
**Setting.** Generalise Theorem A to an arbitrary additive weight `w(u) ≥ 0` on prime powers `q^a = P^u`:
- the weight is controlled by Bombieri–Vinogradov at the truth for `u ≤ ½`, and by the profile `C(u)` for `u > ½`;
- each bad row must satisfy `Σ_i w(u_i) ≥ 1` over every multiset with `Σ u_i ≥ K` and `u_i < 1`;
- exclusion needs `∫_0^{1/2} w(u) du/u + ∫_{1/2}^{1} w(u)C(u) du/u < 1`.

The script `scripts/optimal_weights_lp.py` solves this as a linear programme, generating knapsack constraints with dynamic
programming. Results at `K = 5/3`:

| Profile `C(u)` on `(½, 1)` | LP optimum | linear weights `w = u/K` (Theorem A) |
|---|---|---|
| MV + Proposition F | **2.062** | 2.066 |
| ideal parity `C ≡ 2` | 0.886 | 0.888 |

The optimal `w(u)/u` is constant (0.599 ≈ 1/K). **No reweighting** helps: no thresholds on single primes, no emphasis on
medium primes, no change of weight on small primes. Within additive weights, exclusion is *equivalent* to
`½ + ∫_{1/2}^1 C < K`, i.e. to improving the Brun–Titchmarsh profile (Ω). Non-additive selections such as `D_η` escape the LP,
but by §3 they then need conditional asymptotics beyond the parity limit.

## 5. Remarks on PR #9 (ChatGPT review), accepted
- The 5 random heights are illustrative, not evidence of conditional typicality given `FirstFailure` or `BadFamily`.
- Lean's `WallIIAt` uses the necessary conditions `PreviousRankConditions`, not the full `FirstFailure`; the two must be kept
  distinct.

## Next action
A non-additive, non-sieve conditional statement is the only remaining lever that these computations do not exclude. One
candidate is the asymptotic joint distribution of `(s_ℓ, #medium(ℓ))` over primes `ℓ ≤ P` for fixed `N`. This is a
Kubilius-type model for the shifted primes `N − ℓ` with a huge shift. It needs equidistribution of primes in progressions
modulo `d·q` with `d ≤ √P`-smooth and `q > √P`, i.e. moduli beyond `√P`: it is again a level-of-distribution problem.

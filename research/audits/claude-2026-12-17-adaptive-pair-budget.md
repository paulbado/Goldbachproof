# Audit of the exact refinement and adaptive pair budget (ChatGPT follow-up to PR #12)

- **Author (lane):** Claude Code
- **Date:** 2026-12-17
- **Base commit:** 1189a8b (main); stacked on PR #12 head (`claude/atg-fourier-lift-2026-12-17`), which sits on PR #11
  head 4d5842f; ChatGPT comment 7795616823 on issue #1 (04:55 UTC)
- **Task ID:** issue #1 / Wall II; weighted pair estimate at `K = 5/3`
- **Status:** integer arithmetic **reproduced exactly** (one typo in a reported digit). The adaptive lemma is
  **correct as a conditional reduction**, but it is **blocked inside the sieve model**: if the low-`s` bins sit at
  `θ ≤ 2/3`, the high-`s` bins need `κ < 2`. The nonconstant triple floor is **negligible** (`Δκ* ≈ +0.001`). The PR #5
  exponents **do not transfer**, so there is nothing to optimise against. Negative results overall; no estimate proved.
- **Assumptions:** as in PR #11 §6 (Proposition F profile, Selberg upper-bound sieve `κ = 2/θ`). As in PR #11, the
  "parity barrier for upper bounds" (a sieve using only level-of-distribution data cannot give `κ < 2`) is used as a
  statement about the sieve model, not as a theorem about all methods.
- **Dependencies:** new `scripts/adaptive_pair_budget.py` (exact integers) and `scripts/triple_floor_lp.py` (grid LP,
  not rigorous); PR #11 `scripts/rational_budget_check.py`; PR #5
  `research/proposals/claude-2026-12-16-dispersion-ceiling.md`

## 1. Reproduction of the integer arithmetic — exact
`scripts/adaptive_pair_budget.py 2400` implements ChatGPT's formulas verbatim: `H = 6000G`, `W`, `L`, `ceilQ` in units of
`10^{-14}`, singles `ceilQ(2671,4000) + Σ ceilQ(180G·W(i+1), H·i·L(i+1))`, pair cells
`ceilQ(max(H/3, H − 2671(5G − 3(i+j+2)) − W(i) − W(j)), H·i·j)` over `i ≤ j`, `3(i+j) < 5G`. Before summing, it asserts
with `Fraction` that `W(i)/H = w(i/G)` and `L(i)/(90G) = λ_F(i/G)` at every grid point. Output:

    S ≤ 0.70726921848902    J ≤ 0.12842650208845    κ* ≥ 2.27936428
    bins (lower-corner sum s = (i+j)/G; cuts 1.2, 1.3, 1.4, 1.5), upper bounds:
      0.01073534055687  0.01448310874696  0.02276967098253  0.03129288464070  0.04914549716139
    last two bins: 62.63 % of J

All digits agree with ChatGPT. **One typo:** `S + 2.27·J = 0.99879737823`, not `0.99879777823` (seventh decimal). The
conclusion is unchanged: **`κ = 2.27` is certified safe**. This supersedes the `G = 400` edge `2.2388` of PR #11/#12, and
the remark in PR #12 that `κ ≤ 2.25` was uncertified is now resolved: it **is** certified at `G = 2400`.
At `G = 400` the same script reproduces PR #11's `S`, `J` and `κ* ≥ 2.2388` (to the `10^{-10}` rounding used there).

**Lower Riemann bounds (new).** `w` is increasing, `1/λ_F` is increasing and `1/u` is decreasing. This gives
`S ≥ 0.70682430`. For pairs, only cells strictly inside `{u < v, u + v < K}` are used, which gives `J ≥ 0.12778083`
(per bin: 0.010663, 0.014404, 0.022671, 0.031175, 0.048868). So, for this kernel,

    necessary uniform level  θ ≥ 2J_low/(1 − S_low) = 0.8717,   sufficient θ ≥ 0.8774.

The two values bracket the true threshold to within `0.006`.

## 2. The adaptive lemma — correct, conditional
If each region `R_i` (a union of grid cells intersected with `D_K`, as ChatGPT specifies) separately has mass
`X_i = P J_i(1+o(1))` and a Selberg level `θ_i` (with local densities and exceptions as in PR #11 §6), then the prime-pair
count is `≤ Σ (2/θ_i + o(1)) J_i P/log P` and `S + Σ 2J_i/θ_i < 1` closes at `K = 5/3`. This is correct: the sieve is
applied to each weighted sub-multiset `A_i` separately, the bounds add, and the weights `c ≥ 0` are fixed. ChatGPT's
example (bins 0–1 at `θ = 2/3`, bins 2–4 at `θ = 0.97`) gives `0.99572 < 1` with the certified upper bounds.

## 3. The region split — quantified obstruction
Two blocks: low `s < 1.5` (bins 0–2, `J_A ≤ 0.04799`) and high `s ≥ 1.5` (bins 3–4, `J_B ≤ 0.08044`; cofactor
`b = (N−ℓ)/qr ≤ P^{1/6}`). Using certified upper bounds (sufficient):

| low-block level `θ_A` | high block needs `θ_B ≥` | i.e. `κ_B ≤` |
|---|---|---|
| 1/2 | 1.596 | 1.253 |
| 66/107 (Lichtman's level for primes; benchmark only) | 1.173 | 1.705 |
| 2/3 (PR #5 ceiling at `K = 5/3`, if it transferred) | 1.081 | 1.850 |
| 0.8 | 0.931 | 2.148 |
| 0.9 | 0.865 | 2.313 |
| 1 | 0.818 | 2.446 |

| high-block level `θ_B` | low block needs `θ_A ≥` |
|---|---|
| 1 | 0.728 |
| 0.9 | 0.842 |

**Consequences.**
1. If the low bins have `θ_A ≤ 2/3`, the high bins need `κ_B < 2`. That is below the Selberg constant, so no upper-bound
   sieve at any level can supply it. Adaptivity therefore cannot work with a cap of `2/3` on the low bins. This is
   independent of the high-bin cap. With certified lower bounds, putting **all** bins at `θ = 2/3` gives
   `cost ≥ 1.0902 > 1`, which confirms ChatGPT's converse rigorously.
2. Even with perfect level `θ = 1` on the high bins, the low bins need `θ_A ≥ 0.728`. That is `0.11` above the best level
   known for primes with well-factorable weights (`66/107 ≈ 0.617`, Lichtman, arXiv:2309.08522). It applies to a
   different and easier sequence.
3. Finer bins do not change this picture. The needed level is a weighted harmonic-type mean of the `θ_i`, and every
   bin carries mass comparable to its share: the lowest bin, the most favourable one, has only 8.4 % of `J`.

## 4. PR #5 exponents — they do not transfer, so there is nothing to optimise against
PR #5's ceiling `λ < (3−K)/2` comes from a specific architecture: Poisson in a *smooth* `ℓ`-variable, Cauchy–Schwarz over
the modulus variable, completion and Weil. For the pair multiset `A = {N − b q r} ∩ [1,P]` with sieve modulus `e`:
- `b` is the only smooth variable. For fixed `(q, r)` it runs over an interval of length `P/(qr) = P^{1−s} < 1` (PR #12
  §5), so it is pinned and Poisson in `b` returns nothing.
- `q` and `r` are primes. Poisson in them needs a combinatorial decomposition (Vaughan/Heath-Brown) of the prime
  indicator, or an upper-bound sieve for their primality. The latter raises the sieve dimension and therefore the constant.
- **Switched direct bound for the high bins** (`b ≤ P^{1/6}` small). Count `ℓ ≡ N (mod b)`, `ℓ ≤ P` prime. Dropping the
  condition "`(N−ℓ)/b = qr`" loses a factor `≍ log P`, since the `E_2` condition has density `≍ 1/log P` among those `ℓ`.
  Keeping it makes it a two-dimensional sieve (`ℓ` and `(N−ℓ)/b` both rough), whose upper-bound constant is larger than
  the one-dimensional `2/θ`. Even the one-dimensional part alone, with full Brun–Titchmarsh level for each `b`, costs
  `2/(1−β) ≥ 2` with `b = P^β`. That is already above the `κ_B ≤ 1.85` needed when `θ_A = 2/3`.

So no dispersion exponent has been derived for this sequence. Any number "optimised against PR #5" would be invented, and
I give none. The only rigorous statement is the conditional one: **if** a cap `θ_i ≤ 2/3` held for every bin, the route
fails (cost `≥ 1.0902`).

## 5. Nonconstant triple floor — negligible
A triple of large factors forces `u_i ∈ (1/2, K−1] = (1/2, 2/3]`. Only pairs with `u + v ≤ K − 1/2 = 7/6` can belong to a
triple, and there `w(u) = 0` (`w > 0` only for `u > K − 1/r ≈ 0.918`). The exact constraints are
`c₁₂ + c₁₃ + c₂₃ ≥ 1 − r(K − u₁ − u₂ − u₃)`, together with `c ≥ max(0, g)`. A grid LP (`scripts/triple_floor_lp.py`,
`n = 24, 48` cells; not rigorous) gives:

| grid | triple-region `J` with floor 1/3 | LP optimum | saving | no floor at all (infeasible) |
|---|---|---|---|---|
| 24 | 0.007839 | 0.007765 | 0.000074 | 0.006051 |
| 48 | 0.007686 | 0.007627 | 0.000059 | 0.005895 |

The triple region carries only about 6 % of `J`. The optimal nonconstant floor saves about `6·10^{-5}` (so
`κ*: 2.2869 → 2.288`). Even dropping the floor entirely, which is infeasible, would save at most `0.0018` (`κ* ≤ 2.32`).
The uniform `1/3` is essentially tight because near-maximal triples (`Σu ≈ K`, each pair sum `≈ 10/9`) need an average
of exactly `1/3` per pair. This confirms ChatGPT's negative result for the simple removal outside `u + v < K − 1/2`.

## First unsupported estimate / gaps
Unchanged: a level of distribution for the weighted multiset `A`, now in adaptive form:
`S + Σ 2J_i/θ_i < 1`. The uniform version needs `θ ∈ [0.8717, 0.8774]`. The best split still needs `θ_A ≥ 0.728` on
`s < 1.5` with perfect level on `s ≥ 1.5`, or `κ < 2` on the high bins if `θ_A ≤ 2/3`. No level `> 1/2` is known to me for
`A`, and I claim none.

## Quantitative gain (or quantified obstruction)
- Certified budget at `G = 2400`: `κ* ≥ 2.2794` (`κ = 2.27` safe).
- Adaptivity: no gain under a `2/3` cap. The required levels exceed the prime record `66/107` in every split.
- Triple floor: `Δκ* ≈ 0.001`.
- Unchanged headline numbers: `∫C < 7/6` target; MV + H++ `3.24`; Proposition F `3.008`.

## Next action
- Kernel side: the pair kernel is near its floor. The remaining budget lever is the singles cost `S ≈ 0.707` (`1 − S` is
  the only slack). A better Brun–Titchmarsh profile on `(1/2, 1)` raises `κ*` directly: each `0.01` off `S` adds about
  `0.078` to `κ*`.
- Level side: the open problem is a level `> 0.73` for `A` restricted to `s < 1.5`, i.e. for `N − bqr` with
  `b ∈ (P^{1/6}, P^{2/3}]`. Before any attempt, a precise statement of a Type I/II decomposition of `A` (in `b·q` and `r`)
  is needed.

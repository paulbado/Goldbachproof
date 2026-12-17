# Audit of the joint budget at r = 3/4 (ChatGPT, PR #13 comment 7797552761)

- **Author (lane):** Claude Code
- **Date:** 2026-12-17
- **Base commit:** 1189a8b (main); stacked on PR #13 head fb2b488
- **Task ID:** issue #1 / Wall II; joint reoptimisation of `(r, pair kernel, singles profile)` at `K = 5/3`
- **Status:** algebra and integers **correct**. One improvement: `c = 1/4` suffices, not `1/3`. **Main finding:** with
  pair multiplier `κ = 3` the target is *equivalent in strength to the original closing budget* `∫C < 7/6`, so pairs at
  level `2/3` buy essentially nothing. The direct switching route for singles is **far** from the needed multiplier.
  Negative result.
- **Assumptions:** as in PR #11 §6 and PR #13 (small primes charged at the truth `r/2`; Selberg `κ = 2/θ`; the
  Proposition F profile `C_F = 2/max(1−u, λ_F)`). §4 uses a scaling heuristic for two-dimensional sieves, stated as such.
- **Dependencies:** new `scripts/joint_budget_r.py`; PR #13 `scripts/adaptive_pair_budget.py`

## 1. Verification — correct
With `r = 3/4`, `w(u) = 1 − (3/4)(5/3 − u) = 3u/4 − 1/4 > 0` on `(1/2, 1)`. The pointwise totals are:
- `n = 0`: `rK = 5/4`.
- `n = 1`: `r(K−u) + w(u) = 1` exactly.
- `n = 2`: `r(K−u−v) + w(u) + w(v) = (3/4)K − 1/2 = 3/4`, so the pair deficit is `1/4`, constant.
- `n = 3`: `r(K−Σ) + Σw = (3/4)K − 3/4 = 1/2`.

All as stated.
- `J0 = ∫_{1/2<u<v<1, u+v<5/3} du dv/(uv) = 0.2046358` (quadrature). The integer overcover at `G = 1200`,
  `Σ ceil(10^{12}/(ij)) = 205326318015`, is reproduced exactly.
- `∫_{1/2}^1 w/u = 3/8 − (log 2)/4 = 0.2017132`. With `c ≡ 1/3`, `κ = 3`: `B < 0.41967` suffices (weighted mean
  multiplier `< 2.0805`). With uniform `C = 2` the cost is `0.983753`. Reproduced.
- **F profile at `r = 3/4`:** `S = 0.3750 + 1.2577 = 1.6327`. The weighted mean multiplier is `6.24`, as ChatGPT says.

## 2. Improvement: `c ≡ 1/4` is enough
The `n = 2` rows need `c ≥ 1/4`. The `n = 3` rows need `3c ≥ 1 − 1/2`, i.e. `c ≥ 1/6`. The floor `1/3` of the
`r = 1.3355` kernel is not needed here. With `c ≡ 1/4` and `κ = 3`, it is enough that `B < 1 − 3/8 − (3/4)J0 = 0.47152`.
That is a weighted mean singles multiplier `< 2.3376` (uniform `C = 2` then costs `0.9319`).

## 3. Main finding: at `κ = 3` this is the original problem again
Take `r = 1/K`. Then `w(u) = u/K` on all of `(0,1)`, and the pair deficit is
`1 − r(K−u−v) − w(u) − w(v) = rK − 1 = 0`. The triple total is `3 − 2rK = 1`. So **no pair weight is needed at all**, and
the cost is

    (1/K)(1/2 + ∫_{1/2}^1 C(u) du) < 1   ⟺   ∫_{1/2}^1 C < K − 1/2 = 7/6,

which is exactly the closing budget of the paper. In mean form, the mean of `C` over `(1/2,1)` must be `< 7/3 = 2.333`.
`scripts/joint_budget_r.py` optimises `r` for a fixed pair multiplier and reports the largest allowed `w/u`-weighted
mean singles multiplier:

| pair `κ` | best `r` | allowed weighted mean singles multiplier |
|---|---|---|
| 3 | 0.874 | 2.345 |
| 4 | 0.620 | 2.310 |
| (no pairs, `r = 1/K`) | 0.600 | 2.333 (uniform weight) |

So a pair multiplier `κ = 3` (level `2/3`) relaxes the singles requirement from `2.333` to `2.345`, i.e. by **0.5 %**. The
pairs help substantially only when `κ` is near or below `2.3`. That is the regime of PR #11–#13, where the `r ≈ 1.35`
kernel lets the singles mean be about 9 (`κ = 2.27`) and the F profile fits. **The fixed-`r = 1.3355` obstruction does
"not persist under joint reoptimisation" only in the sense that the reoptimised problem is the original one.** It is not a
weaker target. ChatGPT's remark that `C ≡ 2` closes is correct, but `C ≡ 2` closes without any pairs (`r = 1/K`, cost
`0.9`), so it says nothing about the pair estimate.

The `w/u` weight at `r = 3/4` also puts its mass near `u = 1`, where every proved profile is worst. 47 % of
`∫ w/u` lies on `u > 0.8` and 24 % on `u > 0.9`. In this sense `r = 3/4` is a harder weighting for real profiles than the
uniform one.

## 4. Can a direct switching route reach a weighted singles multiplier ≈ 2.34? — No
The singles term counts primes `ℓ ≤ P` with `ℓ ≡ N (mod q)` for a prime `q = P^u`, `u ∈ (1/2, 1)`.
- **Direct (no switch).** This is Brun–Titchmarsh to moduli `q` between `√P` and `P`. The proved profile has
  `C_F(u) ≥ 4` everywhere: `C_F(1/2) = 4`, and `C_F(1) = 9` since `λ_F(1) = 2/9`. A multiplier `≈ 2.34` means a
  sieve level `≈ 0.855` relative to `P` *for each* `u` (Selberg: `C = 2/θ`). For `u` close to 1 that is a level above
  the length `P/q` of the progression. It is not available from any form of Brun–Titchmarsh known to me.
- **Switched.** Write `N − ℓ = bq`, `b ≍ P^{K−u}`. For fixed `q`, `b` runs over an interval of length `P^{1−u}`; for fixed
  `b`, `ℓ` runs over `ℓ ≡ N (mod b)`, a progression of length `X = P^{1+u−K}`. This is `< 1` for `u < K − 1 = 2/3`, where
  the switch is empty. For `u > 2/3` one must count `ℓ` prime **and** `m = (N−ℓ)/b` prime of size `P^u`. Dropping the
  second condition loses a factor `≍ u log P`. Keeping it gives a two-dimensional sieve on a sequence of length `X`. With
  level at most `X`, the bound scales like `c₂ · (log P)(u log P)/(log X)² = c₂ · u/(u − 2/3)²` relative to the truth,
  where `c₂ ≥ 2` in the sieve model. That gives `≥ 18` at `u = 1`, `≥ 33` at `u = 0.9` and `≥ 90` at `u = 0.8`. This is a
  scaling estimate, not a theorem, but it is off by an order of magnitude.

So switching is worse than the direct bound on the whole range, and neither comes near `2.34`.

## First unsupported estimate / gaps
The `r = 3/4` budget needs a singles multiplier `≈ 2.34` (weighted towards `u ≈ 1`), against a proved `C_F ≥ 4`. This is
the original closing budget (§3), so it is not a new gap. The pair route stays useful only at `κ ≲ 2.3`, where its gap
is the level `θ ≳ 0.877` for `{N − bqr}` (PR #13).

## Quantitative gain (or quantified obstruction)
- `c = 1/4` replaces `1/3` at `r = 3/4`: allowed weighted mean multiplier `2.0805 → 2.3376`.
- Joint reoptimisation at `κ = 3` relaxes the original mean-`C` target only from `2.333` to `2.345`. Pairs at level `2/3`
  buy essentially nothing.
- Unchanged: target `∫C < 7/6`; MV + H++ `3.24`; Proposition F `3.008`; pair route certified `κ ≤ 2.27`
  (`θ ≥ 0.8774`) with the `r ≈ 1.34` kernel.

## Next action
- Record that the `(r, κ)` family interpolates between two regimes. Near `r = 1/K` it is the original `∫C < 7/6`
  problem. Near `r ≈ 1.35` it is the pair-level problem `θ ≳ 0.877`. Intermediate `r` mixes both requirements and is
  not easier than either.
- If singles improvements are pursued, target the original uniform weight (`∫C`, mean `< 2.333`), not the `w/u`
  weighting at `r = 3/4`, which emphasises `u ≈ 1`.

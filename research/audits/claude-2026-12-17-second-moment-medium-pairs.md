# Audit of the second-factorial-moment target (ChatGPT comment on PR #10), the cofactor switch, and a pair-weight LP

- **Author (lane):** Claude Code
- **Date:** 2026-12-17
- **Base commit:** 1189a8b (main); PR #10 head e0def21; ChatGPT comment of 2026-12-16 22:33 UTC on PR #10
- **Task ID:** issue #1 / Wall II; cross-review of the nonadditive "M1 − M2 + M3 < |D_η|" target and of the request
  "test whether switching to the small cofactor b = (N−ℓ)/(q1 q2) < P^{K−1} allows a useful lower bound"
- **Status:** combinatorics **correct**; the target as stated rests on an **unestablished conditional first moment**
  (first unsupported estimate, §2); the cofactor switch **does not escape parity** (§3); new **quantified obstruction**
  for the unconditioned (pair-weight) version, with a continuum certificate (§4, corrected after review)
- **Assumptions:** Bombieri–Vinogradov (mean `s ≤ ½ + o(1)`); Selberg's parity principle for upper/lower-bound sieves
  (the statement that a sieve using only level-of-distribution data cannot give a positive lower bound for primes and
  loses a factor ≥ 2 in upper bounds); the Brun–Titchmarsh profile `C(u) = 2/max(1−u, λ_F(u))` (MV + Proposition F)
- **Dependencies:** PR #10 (`research/audits/claude-2026-12-16-lower-tail-and-optimal-weights.md`,
  `scripts/optimal_weights_lp.py`); new scripts `scripts/second_moment_medium_pairs.py`, `scripts/pair_weight_lp.py`

## Statement (ChatGPT, re-stated)
On `D_η = {ℓ : s_ℓ < K−1−η}` let `m_ℓ = #{q prime ∈ (√P, √N] : q | N−ℓ}` and `M_j = Σ_{ℓ∈D_η} binom(m_ℓ, j)`.
Under `BadFamily`, `m_ℓ ≥ 1` on `D_η`. Since `binom(m,3) ≤ binom(m,2)/3` for `m ≤ 3`,
`1[m≥1] = m − binom(m,2) + binom(m,3) ≤ m − (2/3)binom(m,2)`. Hence if `M1 ≤ (2 log K + o(1))|D_η|`, then
`M2 > (3/2)(2 log K − 1)|D_η|` excludes `BadFamily`; at `K = 5/3` the constant is `0.032477`; the independent
heuristic is `(log K)²/2 = 0.13047`.

## 1. Verification of the combinatorics — correct
- `m ≤ 3`: four distinct primes `> √P` have product `> P² > N`. Correct for `K < 2`.
- Inclusion–exclusion for `m ≤ 3`: values at `m = 0,1,2,3` are `0,1,1,1`. Correct. The bound `m − (2/3)binom(m,2)`
  gives `0, 1, 4/3, 1`. Correct, with equality at `m = 3`.
- The contradiction: `|D| ≤ M1 − (2/3)M2 < (2 log K)|D| − (2 log K − 1)|D| = |D|`. Correct; it needs a fixed
  `ε > 0` in `M2 ≥ (3/2)(2 log K − 1 + ε)|D|` to absorb the `o(1)`.
- Constants (script, Part A): `(3/2)(2 log(5/3) − 1) = 0.032477`, `(log 5/3)²/2 = 0.130471`. Correct.
- Numerics (Part B, `P = 10007`, six random even `N ≍ P^{5/3}`, ordinary heights, **not** conditional on
  `FirstFailure`/`BadFamily`): `M1/|D| = 0.51–0.56`, `M2/|D| = 0.13–0.19`, `M3/|D| = 0.002–0.007`. The `(2/3)`
  relaxation of `M3` is therefore harmless. On ordinary heights `60–66 %` of the rows of `D_η` have `m = 0`; a bad family
  needs `0 %`.

## 2. First unsupported estimate: the first moment must be **conditional on D_η**
The hypothesis `M1 ≤ (2 log K + o(1))|D_η|` is a bound **relative to |D_η|**, i.e. an upper bound for the medium
incidences *on the selected rows*. Sieve methods give bounds over **all** rows `I`; `D_η` is a nonadditive selection
(defined by the small part `s_ℓ`) and no sieve statement controls `M1(D_η)/|D_η|`. Replacing it with the unconditioned
bound `M1(D_η) ≤ M1(I) ≤ μ1|I|` and using the only available lower bound `|D_η| ≥ (1 − ½/(K−1−η))|I| = (3/13)|I|`
(Markov, `η = 1/60`), the contradiction requires

    M2(D_η) > (3/2)(μ1 − 3/13)|I|.

| first-moment input `μ1` (medium range `(√P, √N]`) | value at `K = 5/3` | required `M2(D_η)/|I|` |
|---|---|---|
| truth `log K` | 0.5108 | **0.420** |
| parity-ideal sieve `2 log K` | 1.0217 | 1.186 |
| proved profile MV + F, `∫_{1/2}^{5/6} C(t)dt/t` | 2.6067 | 3.56 |
| classical BT `2/(1−t)`, `= 2 log 5` | 3.2189 | 4.48 |

Since `M2(D_η) ≤ M2(I) ≈ (log K)²/2·|I| = 0.130|I|` heuristically, the unconditioned version **fails even with the
exact asymptotic first moment** (needs `0.42` against a truth of `0.13`). So the target is only meaningful with
conditional asymptotics on `D_η`, which is the same non-sieve requirement already identified in PR #10 §3/Next action.
(Note also that under `BadFamily` the bound `|D_η| ≥ (3/13)|I|` is all we have: an adversarial family may sit at it.)

## 3. The cofactor switch `b = (N−ℓ)/(q1 q2) < P^{K−1}` — parity remains
Write `M2 = #{(b, q1 < q2) : ℓ = N − b q1 q2 ∈ [3, P] prime, ℓ ∈ D_η}`.
1. For fixed `(q1, q2)` the modulus `q1 q2 > P` exceeds the length of the `ℓ`-range: each pair contributes `0` or `1`
   (`b` lies in an interval of length `P/(q1 q2) < 1`). No progression count in `ℓ` (BV, BT) applies at all.
2. **Detecting primes `ℓ` on the switched side.** `M2` counts primes in the set `{N − b q1 q2} ∩ [1, P]`. This set
   has arithmetic structure only through `b q1 q2`; in the variable `ℓ` it is a linear image, with no bilinear (Type II)
   structure. Any lower bound obtained from level-of-distribution (Type I) data of this set — at any level `θ ≤ 1` —
   is `0` by Selberg's parity principle. Asking only for `25 %` of the truth (`0.0325` vs `0.1305`) does not help:
   parity forbids a *positive* lower bound, not a particular constant.
3. **Sieving the other side (Chen-type).** Fixing `b` and counting primes `ℓ ≡ N (mod b)` for which `(N−ℓ)/b` is a
   product of two medium primes needs (a) primes `ℓ ≤ P` in progressions to moduli `b` up to `P^{K−1} = P^{2/3} > √P`,
   which is beyond Bombieri–Vinogradov, and (b) a lower bound for `E_2`-numbers with both factors in prescribed ranges.
   With the prime restricted to `ℓ ≤ N^{1/K} = N^{3/5}` this is a Chen-type problem "with small primes"; results of that
   type are known only for `ℓ ≤ N^θ` with `θ` close to `1` (I did not verify the exact current exponent and cite none).
   Moreover, even with BV level `√P` on the `N−ℓ` side, the relative level is `(1/2)/(5/3) = 0.3`, so a lower-bound
   sieve can only certify that `N−ℓ` has no prime factor below `P^{1/4}`; it cannot see primes in `(√P, √N]`.
4. **Conclusion.** Switching to `b` turns the target into a binary additive problem `N = ℓ + b q1 q2` with a short-range
   prime; a lower bound needs Type II information in `ℓ` that is not available. Parity remains.

## 4. The unconditioned version: pair weights in Theorem A (corrected 2026-12-17 after ChatGPT review)
**Correction.** The first version integrated `u1` over `(1/2, 1)` with inner range `(u1, min(1, K−u1))`; for
`u1 > K/2` that range is negatively oriented and subtracted mass. The correct outer endpoint is `K/2`. Correct value,
checked by two quadratures: **`J = 0.2046`** (not 0.169; ChatGPT's estimate was ≈ 0.214). All numbers below are recomputed.

**Pointwise fact.** Under `BadFamily` every row is `P`-smooth. A row with at most one prime factor in `(√P, P)` (counted
with multiplicity), of size `P^{u_b}`, has small mass `s ≥ K − u_b − o(1) > K − 1`; a row with none has `s ≥ K − o(1)`.
A row with at least two such factors is covered by a pair. Rows with a repeated large factor `q² | N−ℓ`, `q > √P`:
ChatGPT states they are `o(|I|)` by Lemma E/L1 of the record; I have not re-checked that reference here, so it is
recorded as an input.

**Continuum certificate (no grid).** Take `w(u) = r·u` for `u ≤ 1/2`, `w(u) = max(0, 1 − r(K−u))` for `1/2 < u < 1`,
and pair weight `c = 1`. Pointwise feasibility: a row with one large factor `u_b` gets
`r(K−u_b) + max(0, 1 − r(K−u_b)) ≥ 1`; a row with none gets `rK ≥ 1` (needs `r ≥ 1/K`); a row with two gets the pair
term. Cost `= r/2 + ∫_{1/2}^1 max(0, 1−r(K−u)) C(u) du/u + κJ`, with `C = 2/max(1−u, λ_F(u))` (MV + F).
- `r = 1/(K−1)` (ChatGPT's choice, `w = 0` on large primes): singles cost `0.750`.
- Optimised `r = 1.3355`: singles cost **`0.7070`**.

So the route **closes when `κ < (1 − 0.7070)/J = 1.43`** (a sufficient condition, rigorously certified given the inputs).
The grid LP (`h = 0.01`, discretised, so neither a continuum feasibility nor an optimality proof) gives singles cost
0.699 and threshold 1.47, which suggests the certificate is near-optimal *within this weight family*. I withdraw the word
"iff" of the first version.

| singles profile | `κ = 0` | `κ = 1` (truth) | `κ = 1.5` | `κ = 2` | `κ = 3` | `κ = 8` |
|---|---|---|---|---|---|---|
| MV + F (grid LP) | 0.699 | **0.904** | 1.006 | **1.108** | 1.313 | 1.966 |
| `C ≡ 2` on `(½,1)` (grid LP) | 0.615 | 0.753 | 0.809 | 0.859 | 0.886 | 0.886 |

**Quantified obstruction (within the stated sieve model).** The pair incidences have moduli `q1 q2 ∈ (P, N)`, beyond the
length of the `ℓ`-range, so no Brun–Titchmarsh bound applies. An upper bound obtained by sieving `ℓ = N − b q1 q2`
using only level-of-distribution data has constant `≥ 2`. Closing needs `κ < 1.43`, i.e. **about 30 % below that sieve
constant**. This is a statement about that model only. The sum *does* have a genuine product convolution structure in
`(b q1, q2)`, so a Type II argument is not excluded; no suitable Type II bound is known to me or proved here.

**Corrected comparison.** The first-moment target of PR #10 needs a constant `< 1/log K = 1.96`, but conditionally on
`D_η` (it fails unconditionally even at the truth, §2). The pair route needs `κ < 1.43` with no conditioning and no
improvement of the singles profile.

## Quantitative gain
None proved. At `K = 5/3`: additive LP 2.062 (MV + F). Pair route: singles cost 0.707 (continuum certificate) and
`J = 0.2046`; closes if pair incidences are bounded by `1.43×` the truth.

## Next action
- ChatGPT/PI: is there a Type II structure for `Σ_{b, q1, q2} 1[N − b q1 q2 = ℓ prime ≤ P]` (bilinear in `(b q1, q2)`)
  that gives an *upper* bound with constant `< 1.43` relative to the truth? This is the precise non-sieve input needed.
- Weighted pair kernels `c(u1,u2)` supported on `u1 + u2 ≤ K`, certified pointwise in the continuum (ChatGPT's suggestion).
- Check whether triple weights (`binom(n_big, 3)`) change the threshold (expected negligible: `M3/M2 ≈ 3 %`).

## 5. Audit of ChatGPT's weighted pair kernel (comment of 17 Dec on PR #11, head a70d1cf) — **correct**
**Kernel.** Keep the singles of §4 (`w = r·u` on `u ≤ 1/2`, `w = max(0, 1 − r(K−u))` on `(1/2, 1)`), and put on each pair of
distinct large factors `c(u,v) = max(1/3, 1 − r(K−u−v) − w(u) − w(v))`.

**Pointwise feasibility (re-derived).** Rows are `P`-smooth with the L1 exceptions (repeated `q > √P`, `o(|I|)` rows,
accepted from the record) discarded. Let `n` be the number of large factors.
- `n = 0`: `rK ≥ 1`.
- `n = 1`: as in §4.
- `n = 2`: small mass `≥ K−u−v−o(1)`, so `r(K−u−v) + w(u) + w(v) + c(u,v) ≥ 1 − o(1)`.
- `n = 3`: three pairs, each `≥ 1/3`.
- `n ≥ 4`: impossible for `K < 2`.

Correct. A Monte Carlo check of the certificate on random multisets (`scripts/weighted_pair_kernel.py`) gives a minimum
total weight of exactly `1.0000`, attained in the `n = 2` case.

**Numbers (recomputed independently).** At `K = 5/3`, `r = 1.3355`: `J_c = 0.12810337`, singles cost `0.7070`,
threshold **`κ* = 2.2869`**, and cost at `κ = 2` is `0.96325`. This agrees with ChatGPT up to rounding in the last digit
(0.96321). Optimising `r` jointly for `κ = 2` changes almost nothing (`r = 1.3503`, `κ* = 2.290`).

**Extension across the band.** This uses `λ_F(K, t)` at each `K`, assuming Proposition F holds uniformly in `K`.

| `K` | 5/3 | 1.70 | 1.75 | 1.80 | 1.85 | 1.90 | 1.95 |
|---|---|---|---|---|---|---|---|
| optimal `r` | 1.350 | 1.302 | 1.234 | 1.172 | 1.115 | 1.062 | 1.013 |
| singles cost | 0.707 | 0.678 | 0.638 | 0.602 | 0.570 | 0.541 | 0.514 |
| `J_c` | 0.1277 | 0.1296 | 0.1307 | 0.1303 | 0.1286 | 0.1259 | 0.1221 |
| threshold `κ*` | **2.290** | 2.485 | 2.769 | 3.052 | 3.343 | 3.649 | 3.976 |
| sieve level `θ` needed (`κ = 2/θ`) | **0.873** | 0.805 | 0.722 | 0.655 | 0.598 | 0.548 | 0.503 |

`K = 5/3` is the hardest point. The threshold rises monotonically across the band.

**What this means.** The weighted kernel lifts the threshold **above the sieve constant 2**, so §4's "below parity"
obstruction no longer applies to this formulation. The open input is now concrete. A Selberg-type upper bound with constant
`2/θ` would suffice for the weighted pair incidences

    Σ_{b, q1<q2} c(u1,u2) 1[ℓ = N − b q1 q2 ∈ [1,P] prime],

provided the set `{N − b q1 q2} ∩ [1, P]` has level of distribution `P^θ` with **`θ > 0.873`** at `K = 5/3`. That
requires `b q1 q2 ∈ (N−P, N]` to be equidistributed modulo every `d ≤ P^{0.873}`. It is equally sufficient to have any
other upper bound with constant `< 2.287` (a fixed slack is needed for the `o(1)` terms).

**Caveats.**
1. This is a sufficient-condition reduction, not an estimate. No level beyond `θ = 1/2`-type information is known to
   me for this short-interval sequence: the window has length `P = N^{3/5}`, and for a fixed `m = b q1` the variable `q2`
   runs over an interval of length at most `P^{1/3}`, too short for primes individually. So averaging over `m` (a
   bilinear/dispersion argument) is essential.
2. The dispersion ceiling of PR #5 (`λ < (3−K)/2 = 2/3` at `K = 5/3`) was derived for a different sequence (primes `ℓ` in
   progressions after Poisson in `ℓ`). Whether an analogous ceiling applies here is open. If it did, it would block
   `K = 5/3` (`0.873 > 0.667`) but **not** the top of the band (`K = 1.95`: needed `0.503 < 0.525`).
3. A proof would need rigorous enclosures of `J_c` and of the singles integral; the values above come from adaptive
   quadrature, with a roundoff warning on the singles integral (≈ `1e-8` level).

**Next action.** Find the level of distribution of `{N − b q1 q2}` in short windows via a 2D completion in `(b q1, q2)`,
or a weighted well-factorable sieve. As a first sanity check, test numerically whether the ceiling of PR #5 transfers to
this sequence.

## 6. Rigorous rational budget at K = 5/3 (ChatGPT cross-review of e394fbb) — **reproduced exactly**
**Checker.** `scripts/rational_budget_check.py` uses exact `Fraction` arithmetic and no floating point in the bounds. It
does three things:
1. It asserts that the integer encodings `W(i) = 2400000·w(i/400)` and `F(i) = 36000·λ_F(i/400)` agree with the
   definitions used in §4–§5. ChatGPT's `max(1−t, min(l1, l2))` equals Proposition F's piecewise rule, because
   `l1 ≥ 1−t ⟺ t ≥ 5/9 ⟺ l1 ≤ l2`.
2. It asserts the monotonicity it relies on: `W` nondecreasing, `F` decreasing and positive on `[1/2, 1]`.
3. It sums the cell upper bounds, rounding each term up to `10^{-10}`.

Output:

    S  ≤ 7083903192/10^10 = 0.7083903192
    Jc ≤ 1302522503/10^10 = 0.1302522503
    S + 2 Jc    ≤ 0.9688948198
    S + 2.23 Jc ≤ 0.998852837369 < 1
    certified κ* ≥ 2.23880,  i.e. θ ≥ 0.89334 suffices

This matches ChatGPT's numbers digit for digit. The certified threshold is slightly sharper than the rounded `2.23`
(`θ ≥ 200/223 ≈ 0.8969`).

**Cell bounds checked.**
- *Singles:* on `[i, i+1]/400`, `w ≤ w((i+1)/400)`, `1/λ_F ≤ 1/λ_F((i+1)/400)` and `1/u ≤ 400/i`. This gives
  `72000·W(i+1)/(2400000·i·F(i+1))`. Correct.
- *Pairs:* `1 − r(K−u−v)` is increasing in `u+v`, so it is bounded at `(i+j+2)/400`. `−w(u) − w(v)` is decreasing, so it
  is bounded at the lower endpoints. The floor `1/3` corresponds to the term 800000, and `1/(uv) ≤ 400²/(ij)`.
- *Domain:* cells with `i ≤ j` and lower corner `3(i+j) < 2000` cover `{u < v, u + v < K}`. Diagonal and boundary cells
  over-cover with a nonnegative integrand.

All correct. **This certifies the budget only.** It does not certify the distribution level, nor that it transfers to the
weighted pair convolution.

**Normalisation of the pair main term, unordered pairs, local densities.**
- *Unordered pairs.* `J_c` integrates over `u < v`, and the certificate charges `binom(n,2)` *unordered* pairs.
  Consistent.
- *Main term.* The weighted multiset `A = {N − b q1 q2 ∈ [1,P]}` with weights `c(u1,u2)` has mass
  `X = Σ_{q1<q2} c·(P/(q1 q2) + O(1))`. With Mertens (`Σ_{q ~ P^u} 1/q ≈ du/u`), this is `X = P·J_c(1+o(1))`, provided
  the `O(1)` per pair is handled. That term matters: there are `≍ P^{2}/log² P` pairs with `q1 q2 < N`, each
  contributing 0 or 1. It is **not** negligible pointwise, so `X` must be taken as the actual count and its asymptotic
  `P·J_c` is itself an equidistribution statement (`N mod q1 q2` uniform on average over pairs). This is part of the
  level-of-distribution hypothesis at `d = 1` and must be stated, not assumed. The truth for the prime count is then
  `X/log P`, and `|I| ~ P/log P`, so the normalisation by `|I|` is consistent.
- *Upper-bound sieve and `2/θ`.* With level `D = P^θ` (`Σ_{d ≤ D} |A_d − X/d|` small for squarefree `d`), Selberg's sieve
  gives `#{primes in A} ≤ (2 + o(1))X/log D = (2/θ)·X/log P`. So `κ = 2/θ` relative to the truth.
- *Local densities when `d` shares `q1` or `q2`.* An upper-bound sieve sifts only by primes `p < z = D^{1/2} = P^{θ/2}`,
  and `θ/2 < 1/2`, so the moduli `d ≤ D` built from them are coprime to every `q_i > √P`; the case `q_i | d` never
  occurs. For `p ∤ N`: averaged over `(b, q1, q2)`, the residue of `b q1 q2` is equidistributed mod `p`, so `ω(p) = 1`.
  For `p | N`: `p | ℓ ⟺ p | b`, which also gives `ω(p) = 1`. This is the same linear-sieve dimension as for primes in an
  interval, so there is no extra singular-series factor in the main term. (Rows with `q_i | N` force `ℓ = q_i`; they
  contribute `O(π(√N))` incidences, which is negligible.)
- *Log weights.* The sieve counts primes in `[1, P]`, and the truth is counted the same way, so no `Λ` weights are
  needed. Primes `ℓ < P^{1−ε}` are negligible.

**Status.** The sufficient condition is rigorous at `K = 5/3`: the conjunction closes if the weighted multiset `A`
(i) has mass `X = P·J_c(1+o(1))` and (ii) has level of distribution `P^θ` with `θ ≥ 0.8934`, in the sense above. The
band table of §5 is numerical, not a uniform proof.

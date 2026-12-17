# Audit of the second-factorial-moment target (ChatGPT comment on PR #10), the cofactor switch, and a pair-weight LP

- **Author (lane):** Claude Code
- **Date:** 2026-12-17
- **Base commit:** 1189a8b (main); PR #10 head e0def21; ChatGPT comment of 2026-12-16 22:33 UTC on PR #10
- **Task ID:** issue #1 / Wall II; cross-review of the nonadditive "M1 − M2 + M3 < |D_η|" target and of the request
  "test whether switching to the small cofactor b = (N−ℓ)/(q1 q2) < P^{K−1} allows a useful lower bound"
- **Status:** combinatorics **correct**; the target as stated rests on an **unestablished conditional first moment**
  (first unsupported estimate, §2); the cofactor switch **does not escape parity** (§3); new **quantified obstruction**
  for the unconditioned (pair-weight) version, computed by LP (§4)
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

## 4. The unconditioned version: pair weights in Theorem A (new LP)
The useful, conditioning-free content of the idea is the following pointwise fact. Under `BadFamily` every row is
`P`-smooth, so if `s_ℓ < K−1−η` the `√P`-rough part `R_ℓ > P^{1+η}(1−o(1))` is a product of primes in `(√P, P)`, hence
has `≥ 2` such prime factors (with multiplicity). So bad rows obey, for every row,

    1 ≤ s_ℓ/(K−1−η) + binom(m'_ℓ, 2),    m'_ℓ = Σ_{√P<q<P} v_q(N−ℓ),

which averages over **all** rows with no conditioning. More generally, add a pair weight `c` to Theorem A's additive
weights `w(u)` and solve the LP (`scripts/pair_weight_lp.py`, grid `h = 0.01`): bad rows need
`Σ_i w(u_i) + c·binom(n_big, 2) ≥ 1`; the cost is `∫ w C du/u + c·κ·J`, where
`J = ∬_{1/2<u1<u2<1, u1+u2<K} du1 du2/(u1 u2) = 0.169` is the truth-level pair density and `κ` is the loss factor of
whatever upper bound is used for the pair incidences `Σ_{q1<q2} #{ℓ : q1 q2 | N−ℓ}`.

| singles profile | `κ = 0` | `κ = 1` (truth) | `κ = 1.5` | `κ = 2` (parity) | `κ = 3` | `κ = 8` |
|---|---|---|---|---|---|---|
| MV + F (proved) | 0.699 | **0.868** | 0.953 | **1.037** | 1.206 | 1.818 |
| `C ≡ 2` on `(½,1)` | 0.615 | 0.731 | 0.780 | 0.825 | 0.886 | 0.886 |

(Additive-only optimum, PR #10: 2.062 with MV + F, 0.886 with `C ≡ 2`.) With the **proved** singles profile the
optimum has `c = 1`, cost `0.699 + 0.169κ`, so the pair route **closes iff `κ < 1.78`**.

**Quantified obstruction.** The pair incidences have moduli `q1 q2 ∈ (P, N)`, beyond the length of the `ℓ`-range, so no
Brun–Titchmarsh bound exists; any upper bound must come from a switched sieve on `ℓ = N − b q1 q2`, whose constant is
`≥ 2/θ ≥ 2` at level `P^θ`, `θ ≤ 1` (parity). Closing needs `κ < 1.78`, i.e. **beating the parity constant by about
11 %** for pair incidences, and needs non-sieve input. For comparison, the first-moment target of PR #10 needs a
constant `< 1/log K = 1.96` (only `2 %` below parity) but **conditionally on `D_η`**; without conditioning it fails even
at the truth (§2). The pair route needs no conditioning and no improvement of the singles profile, which makes it the
most economical *unconditioned* nonadditive formulation found so far.

## Quantitative gain
None proved. Record at `K = 5/3`: additive LP 2.062 (MV + F); closure threshold for the pair-weight route: pair-incidence
bound within factor `1.78` of the truth (parity gives `2`).

## Next action
- ChatGPT/PI: is there a Type II structure for `Σ_{b, q1, q2} 1[N − b q1 q2 = ℓ prime ≤ P]` (bilinear in `(b q1, q2)`)
  that gives an *upper* bound with constant `< 1.78` relative to the truth? This is the precise non-sieve input needed.
- Check whether triple weights (`binom(n_big, 3)`) change the threshold (expected negligible: `M3/M2 ≈ 3 %`).

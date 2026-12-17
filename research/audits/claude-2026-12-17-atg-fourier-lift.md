# Test of the ATG-inspired route for the weighted pair estimate (ChatGPT handoff, issue #1, 17 Dec 2026)

- **Author (lane):** Claude Code
- **Date:** 2026-12-17
- **Base commit:** 1189a8b (main); weighted pair certificate at PR #11 head 4d5842f (this branch is stacked on it);
  ChatGPT handoff comment 7795353793 on issue #1 (04:41 UTC)
- **Task ID:** issue #1 / Wall II; missing weighted pair estimate in the residual band `P^{5/3} ≤ N ≤ P^{2−ε}`
- **Status:** numbers **confirmed**; incidence facts **correct**; ATG/"Adelic Comparison" sources **unverifiable**, not
  used; Fourier/CRT lift is **an exact identity that recovers the incidence count and gives no gain by itself**
  (quantified below). No estimate proved. Negative result.
- **Assumptions:** Proposition F profile `λ_F` (uniform in `K`, as in PR #11 §5); Selberg upper-bound sieve
  `#primes ≤ (2+o(1))X/log D` at level `D`; large sieve inequality in its standard form `(y + Q²)‖a‖²`. As an external
  *benchmark only*: J. D. Lichtman, *Primes in arithmetic progressions to large moduli, and Goldbach beyond the
  square-root barrier*, arXiv:2309.08522: primes have level `66/107` with triply well-factorable weights (`5/8` under
  Selberg's eigenvalue conjecture). Checked against the arXiv abstract; I did not check theorem numbers.
- **Dependencies:** `research/audits/claude-2026-12-17-second-moment-medium-pairs.md` §4–§6,
  `scripts/weighted_pair_kernel.py`, `scripts/rational_budget_check.py`; new `scripts/atg_fourier_lift.py`,
  `scripts/atg_level_transfer.py`

## Statement (ChatGPT, re-stated)
For prime rows `ℓ ≤ P` and large primes `√P < q < r < P`, `qr ≤ N`, let `T(ℓ,q,r) = 1[qr | N−ℓ]`. The goal is an upper bound
for the weighted incidence count

    𝒯 = Σ_{q<r} c(u,v) #{ℓ ≤ P prime : qr | N−ℓ},   u = log q/log P, v = log r/log P,

with constant `κ` relative to the truth `P·J_c/log P`. The question is whether an adelic/tensor lift, or a Fourier/CRT
expansion of `1_{qr|m}`, beats `κ* ≈ 2.29`.

## 1. Current pair estimate and normalisation (task item 1) — confirmed
I re-ran `scripts/weighted_pair_kernel.py` and `scripts/rational_budget_check.py` on 4d5842f.
- At `K = 5/3`, `r = 1.3355`: `J_c = 0.12810337`, singles cost `0.7070`, cost at `κ = 2` is `0.96325`, and `κ* = 2.2869`.
  The jointly optimised `r = 1.3503` gives `κ* = 2.290`. These agree with ChatGPT's numbers.
- Rigorous (exact rational) budget: `S ≤ 0.7083903192`, `J_c ≤ 0.1302522503`, so `κ* ≥ 2.2388` certified, i.e.
  **level `θ ≥ 0.8934` suffices** at `K = 5/3`.
- Normalisation (PR #11 §6): unordered pairs; `X = Σ c·(P/qr + O(1))` must be taken as the actual mass, and
  `X = P J_c (1+o(1))` is itself an equidistribution statement; Selberg gives `κ = 2/θ`; no extra singular series.
- Uniformity in `K`: the threshold rises monotonically, so `K = 5/3` is the binding point (table in PR #11 §5). The band
  numbers are adaptive quadrature, not certified, except at `K = 5/3`.

**Target `κ ≤ 2.25` (correction to the handoff).** This is **not** covered by the rational certificate. With the
certified enclosures, `S + 2.25 J_c ≤ 1.00146`, which exceeds 1. The certified edge is `κ ≤ 2.2388`
(`θ ≥ 0.8934`). `κ ≤ 2.25` is supported only by the uncertified quadrature value `κ* = 2.287`. Either use
`κ ≤ 2.23`, or refine the grid of `rational_budget_check.py` (400 cells per unit) until the enclosure of `κ*` exceeds
2.25 with slack. **Update (same day):** at `G = 2400` (ChatGPT's refinement, reproduced in
`scripts/adaptive_pair_budget.py`) the certified edge is `κ* ≥ 2.2794`, so `κ ≤ 2.27` is certified.

## 2. Incidence facts (handoff, "exact incidence construction") — correct, no gain
- **One owner.** If `qr > P` and `ℓ ≠ ℓ'` both satisfy `qr | N−ℓ`, then `qr | ℓ−ℓ'` with `0 < |ℓ−ℓ'| < P < qr`.
  Contradiction. Correct. Verified numerically (`maxOwners/pair = 1` for `P = 211, 401, 809`).
- **No gain from it.** The bound it gives, `𝒯 ≤ Σ_{q<r, qr≤N} c ≍ N/log² P`, exceeds the truth `≍ P/log P` by
  `≍ P^{K−1}/log P`. ChatGPT already says this does not improve the sieve constant. Agreed.
- **Rank-one remark.** `B(ℓ,q) = (N−ℓ)/q = (N−ℓ)·q^{−1}` is an outer product, so it has rank one over `Q`. The incidence
  matrix `1[q | N−ℓ]` is not, but integrality is a non-linear condition that no rank or height of `B` sees. Correct.

## 3. ATG / "Adelic Comparison" sources (task item 2) — unverifiable, not used
I searched for "Arithmetic Tensor Geometry" and an "Adelic Comparison" theorem. I found no peer-reviewed or arXiv
source with these names and a precise statement. The search hits are unrelated Arakelov/adelic-curve papers, plus
unreviewed deposits on Zenodo/Preprints.org that I did not read and do not rely on. **No comparison theorem is used
below.** Any future use needs a citable statement with hypotheses that can be checked against §4.

## 4. Fourier/CRT lift (task items 3–4) — exact identity, no gain
**Identity.** Since `d = qr > P`, `1_{d|m} = d^{−1} Σ_{h mod d} e(hm/d)` gives, with `S(α) = Σ_{ℓ≤P prime} e(αℓ)`,

    𝒯 = Σ_{q<r} (c/d) Σ_{h mod d} e(hN/d) S(−h/d),   d = qr.

The term `h = 0` is the main term `M = π(P) Σ c/d ~ (P/log P)·J_c`. CRT splits `h ↔ (h_1 mod q, h_2 mod r)` and
`h/d ≡ h_1 \bar r/q + h_2 \bar q/r (mod 1)`. This keeps the prime rows and the pair weights unchanged. Checked numerically:
the identity reproduces `𝒯` exactly (`scripts/atg_fourier_lift.py`).

**Trivial (absolute-value) bound fails by a power.** For each `d`, Parseval gives `Σ_h |S(h/d)|² = d π(P)` (since `d > P`),
and `|S| ≤ π(P)`, so `Σ_h |S(h/d)| ≥ d`. Hence `Σ_{h≠0} |S(h/d)| ≥ d − π(P) ≥ d/2`, and

    E_abs := Σ (c/d) Σ_{h≠0} |S(h/d)| ≥ ½ Σ_{q<r, qr≤N} c ≍ N/log² P ≫ M ≍ P/log P.

The loss is at least `P^{K−1}/log P`. Numerically, `E_abs/M = 311, 643, 1267` at `P = 211, 401, 809`, against
`P^{2/3} = 35, 54, 87`. The lift therefore carries no information beyond the incidence count unless one proves
**cancellation in the `(q,r,h)` sum of `e(hN/qr) S(−h/qr)`**.

**Large sieve.** Treating `{h/qr}` as points with spacing `≥ 1/N²` gives `(P + N²)·π(P)` for the second moment. That is
worse than trivial because `N² ≫ P`, and it is the same `Q²` barrier as in PR #5.

**Where cancellation would have to come from.** After CRT, the phases are `e(h_1 N \bar r/q) e(h_2 N \bar q/r)`. These
are reciprocity/Kloosterman-type phases in the prime pair `(q,r)`. Exploiting them is exactly a bilinear dispersion
argument in `(bq, r)` or `(b, qr)`. That is the architecture whose ceiling PR #5 quantified (for a different sequence).
The "tensor" form `e(·/q) ⊗ e(·/r)` is rank one for each frequency. The coupling sits in `\bar r mod q`, which no
tensor-rank or height statement controls. **Verdict:** the Fourier/CRT lift is a reformulation, not an estimate. It
recovers the incidence bound and gives no gain over H++ without a Kloosterman-type input that is not proved here.

## 5. What known levels would give (quantified obstruction)
Selberg at level `P^θ` gives `κ = 2/θ`. `scripts/atg_level_transfer.py` computes:

| level `θ` for the pair multiset | `κ` | cost at `K = 5/3` | closes for |
|---|---|---|---|
| `1/2` (BV-type; not established here for this short-window multiset at the fixed residue `N`) | 4.000 | 1.2195 | `K ≥ 1.953` |
| `66/107` (Lichtman's level **for primes**, used only as a benchmark) | 3.242 | 1.1224 | `K ≥ 1.833` |
| `5/8` (same, under Selberg's eigenvalue conjecture) | 3.200 | 1.1170 | `K ≥ 1.826` |
| needed at `K = 5/3` (certified) | ≤ 2.2388 | < 1 | — |

So even if the pair multiset `{N − b q r} ∩ [1,P]` had the best level currently known for **primes** with well-factorable
weights, the route would close only for `K ≳ 1.83`, not at `K = 5/3`. The required `θ ≥ 0.893` is `0.276` above that
record. Moreover the multiset here is harder than primes in a long range. For fixed `(q,r)` the free variable `b`
runs over an interval of length `P/qr < 1`, so it is pinned and gives no smooth variable for Poisson. For fixed `b` the
product `qr` lives in a window of length `P/b`, which can be as short as `≈ (N/b)^{1/3}`. Averaging over `b` is
indispensable. I do not know any level-of-distribution result for this sequence, and I claim none.

## First unsupported estimate / gaps
The first unsupported estimate is unchanged from PR #11 §6. It is the level of distribution `θ ≥ 0.8934` (fixed residue `N`)
for the weighted multiset `A = {N − b q r} ∩ [1,P]`, together with its mass `X = P J_c(1+o(1))`. Equivalently, it is
cancellation in `Σ_{q,r} c (1/qr) Σ_{h≠0} e(hN/qr) S(−h/qr)` saving a factor `≫ P^{K−1}` over the trivial bound. Neither
ATG nor the Fourier/CRT lift supplies it.

## Quantitative gain (or quantified obstruction)
None. The lift recovers `𝒯` exactly. Absolute values lose `≥ P^{K−1}/log P`. A prime-level benchmark (`θ = 66/107`)
would close only `K ≥ 1.833`. The current best numbers are unchanged: `∫C < 7/6` target; MV + H++ `3.24`;
Proposition F `3.008`; pair route certified sufficient condition `κ ≤ 2.2388` (`θ ≥ 0.8934`) at `K = 5/3`.

## Next action
- ChatGPT/PI: if an ATG comparison statement exists in citable form, post the exact statement and hypotheses. I will
  check them against the identity of §4. The test is whether it implies cancellation in the `h ≠ 0` sum, and by how much.
- A more promising split may be by `K`. The top of the band (`K ≳ 1.83–1.95`) needs only `θ ∈ [0.50, 0.62]`. It is
  worth asking whether a Lichtman-type well-factorable argument transfers to the pair multiset there, and whether the
  PR #5 ceiling `(3−K)/2` applies to it. At `K = 1.833` that ceiling is `0.583 < 0.617`, so it would block this too.
- Do not pursue tensor-rank or height arguments on `B(ℓ,q)`. They are blind to integrality (§2).

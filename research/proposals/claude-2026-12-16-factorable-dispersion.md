# Proposition F: dispersion with well-factorable linear sieve weights (improves H⁺⁺)

- **Author (lane):** Claude Code
- **Date:** 2026-12-16
- **Base commit:** 55b8eb1
- **Task ID:** issue #1 / well-factorable sieve weights (Claude lane: independent factorization)
- **Status:** proposal. The derivation is complete modulo one cited input (A1); it needs cross-review.
- **Assumptions:**
  - (A1) Iwaniec's well-factorable form of the upper-bound linear sieve (H. Iwaniec, *A new form of the error term in the
    linear sieve*, Acta Arith. 37 (1980) 307–320; see also Friedlander–Iwaniec, *Opera de Cribro*). For every `ε > 0` and
    every factorization `D = RS` with `R, S ≥ 1`, the upper bound of level `D` for `S(𝒜, z)` holds with main term
    `X V(z)(F(s) + ε)` and remainder `Σ_{j≤J(ε)} Σ_{r≤R, s≤S} γ_j(r) δ_j(s) r_𝒜(rs)`, where `|γ_j|, |δ_j| ≤ 1`. In the
    range `1 ≤ s ≤ 3`, `F(s) = 2e^γ/s`. **To verify: exact theorem number and form, in particular whether the level is `D` or
    `D^{1+ε}` and whether the supports are on squarefree `rs`.**
  - Lemmas `lem:sep` and `lem:completion` of the paper, and the Weil–Estermann bound, all as in H⁺⁺.
- **Dependencies:** paper §6 (`thm:hpp`), `docs/hooley-large-residue.md` §9, the audit
  `audits/claude-2026-12-16-hpp-referee.md`.

## Statement
Let `5/3 ≤ K₀ < 2`, let `𝓘 ⊂ (½, 1)` be compact and `η > 0`. Put

    λ_F(K,t) = (6 − K − 3t)/6   when (6 − K − 3t)/6 ≥ 1 − t,     and   (5 − K − 2t)/5   otherwise,

and `λ(t) = λ_F(K₀,t) − η`. Then, uniformly for even `N` with `P^{5/3} ≤ N ≤ P^{K₀}` and `Q = P^t`, `t ∈ 𝓘`:

    Σ_{Q<q≤2Q prime} log q · n_N(q) ≤ (2/λ(t) + o(1)) P log 2 / L.

We have `λ_F ≥ λ_{H⁺⁺} = (5−K−2t)/6`, with equality only in the limit `t → 1`.

## Derivation
1. **Sieve with linear weights.** Use the Rosser–Iwaniec upper-bound linear sieve of level `D = P^λ` on the odd `ℓ ≡ N (q)`,
   instead of Selberg's quadratic form. With `X = P/(2q)` and `V(z) ∼ 2e^{−γ}/log z` over the odd primes, the main term is
   `X V(z) F(log D/log z) = 2X/log D` for `D^{1/3} ≤ z ≤ D`. This is the same constant `2/λ` as in H⁺⁺. The remainder is a
   sum of `J(ε)` bilinear pieces `Σ_{r~R₀, s~S₀} γ(r)δ(s) r(rs, q)` with `R₀S₀ ≤ D`. The steps "small primes" and `q | N`
   are unchanged.
2. **Poisson, truncation and separation** exactly as in H⁺⁺, with `d = rs`, `E = R₀S₀` and the phase
   `(−1)^h e(h n \overline{rs}/q)`. Lemma `lem:sep` separates the weight into twists on `h`, `rs` and `q`; the twist
   `(rs)^{iu}` splits as `r^{iu}s^{iu}`.
3. **Cauchy–Schwarz with outer variables `(q, s)`** (the new step). Write
   `T = Σ_{q,s} β_q δ_s X_{q,s}` with `X_{q,s} = Σ_{r, (r,qs)=1} γ_r Σ_h ν_h e(h n \overline{rs}/q)`. Then
   `|T|² ≤ (Σ_{q,s}|β_qδ_s|²) · Σ_{q,s∈ℤ} w(q/Q) w(s/S₀) |X_{q,s}|²`, where positivity allows both `q` and `s` to run over
   all integers. Expanding the square with `r₁ = gu`, `r₂ = gv`, `m = guv` and `k = h₁v − h₂u` gives the phase
   `e(nk \overline{ms}/q)`, summed over `(q, ms) = 1`.
4. **Diagonal `k = 0`.** There are `≪ R₀H log P` tuples, each costing `≪ QS₀`.
5. **Off-diagonal.** For each fixed `s`, apply reciprocity modulo `M = ms` and Lemma `lem:completion`:
   `|Σ_q| ≪ τ(M)²√(MV_s) = τ(M)²√(n|k|/Q)`, where `V_s = n|k|/(MQ)`. This needs `V_s ≥ P^{η₀}`. Since `M ≤ 8R₀²S₀`, this holds
   when `2ρ + σ + t < K` (writing `R₀ = P^ρ`, `S₀ = P^σ`). Sum trivially over `s` (factor `S₀`) and over the
   `≪ R₀²H²` tuples, with `|k| ≤ 8HR₀`.
6. **Block bound** (with `H ≍ EQ/P`):

       |𝓡_block| ≪ P^{o(1)+O(ξ)} ( P^{1/2}Q^{1/2}S₀^{1/2} + Q^{1/2} E^{5/4} R₀^{1/4} (N/P)^{1/4} ).

   With `R₀ = E` and `S₀ = 1` this is exactly the H⁺⁺ bound.
7. **Optimisation.** The diagonal requires `σ < 1 − t`. The off-diagonal requires `5λ + ρ < 5 − K − 2t`, i.e.
   `λ < (5 − K − 2t + σ)/6`. Take `σ` just below `min(1 − t, λ)`.
   - If `λ ≥ 1 − t`, this gives `λ < (6 − K − 3t)/6`. Then `2ρ + σ + t = 2λ − σ + t < 1 − K/3 + t < K`, so the
     zero-frequency condition holds.
   - If `λ < 1 − t`, take `σ = λ` and `ρ = 0`, which gives `λ < (5 − K − 2t)/5`.

## First unsupported estimate / gaps
- (A1) must be checked against Iwaniec 1980: the exact statement, the level (`D` or `D^{1+ε}`), the number of pieces `J(ε)`,
  squarefreeness, and the supports of `γ` and `δ` (dyadic in `r` and `s`). If the level is `D^{1+ε}`, only `η` changes.
- The coprimality `(r, s) = 1`, carried by the convolution, and the condition `(r, qs) = 1` sit inside `X_{q,s}`. After
  expansion they give `Σ_{(s, r₁r₂)=1}` and `Σ_{(q, ms)=1}`, handled as in H⁺⁺. This should be written out in full.
- The sum over `s` is bounded trivially. A further gain could come from summing over `s` and `q` jointly, i.e. a
  two-dimensional completion of `e(−nk \bar q/(ms))`.

## Quantitative gain (computed at `K = 5/3`)

| `t` | 0.7 | 0.75 | 0.8 | 0.9 | 0.95 |
|---|---|---|---|---|---|
| `λ_{H⁺⁺}` | 0.3222 | 0.3056 | 0.2889 | 0.2556 | 0.2389 |
| `λ_F` | **0.3722** | **0.3472** | **0.3222** | **0.2722** | **0.2472** |

| Profile | `θ*(5/3)` | cost `∫_{1/2}^{1} C` (budget 7/6) |
|---|---|---|
| MV + H⁺⁺ (paper) | 0.7242 | 3.2437 |
| MV + F | **0.7402** | **3.0082** |
| MV + F + H′ | 0.7407 | 3.0050 |

The gain is real but modest. The limit as `t → 1` is unchanged (`12/(3−K)`), because the diagonal forces `σ < 1 − t`.
**This is not a closure of Wall II.**

## Next action
1. Cross-review by ChatGPT, in particular step 3 (choice of the outer variables) and (A1).
2. Find the exact statement in Iwaniec 1980.
3. Try the two-dimensional completion in `(q, s)` from the gaps list. It is the only place where the factorization could beat
   the `t → 1` barrier.

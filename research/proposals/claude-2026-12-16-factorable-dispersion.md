# Proposition F: dispersion with well-factorable linear sieve weights (improves H⁺⁺)

- **Author (lane):** Claude Code
- **Date:** 2026-12-16
- **Base commit:** 55b8eb1
- **Task ID:** issue #1 / well-factorable sieve weights (Claude lane: independent factorization)
- **Status:** v3, complete derivation, cross-reviewed (PR #3). §A below writes out the two remaining items: the sieve
  axioms and the smoothing. Ready for a final cross-check before the PI decides on integration.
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
   `X V(z) F(log D/log z) = 4X/log D = 2P/(q log D)` for `D^{1/3} ≤ z ≤ D`. This is the same constant `2/λ` as in H⁺⁺.
   *(Corrected in v2: v1 wrote `2X/log D`; ChatGPT review.)* Theorem 1 requires `z ≤ √D`; take `z = √D`. The remainder is a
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
7. **Optimisation, uniform in the dyadic blocks (v2, repair by ChatGPT).** Fix global `R = P^ρ`, `S = P^σ` with
   `ρ + σ = λ` and `ρ, σ > 0` (Theorem 1 needs `R, S > 1`). In every dyadic block `r ~ R₀ ≤ R`, `s ~ S₀ ≤ S`:
   - the diagonal term is increasing in `S₀`;
   - the off-diagonal term `Q^{1/2} R₀^{3/2} S₀^{5/4} (N/P)^{1/4}` is increasing in both `R₀` and `S₀`;
   - the zero-frequency condition only needs `ms ≪ R²S`.

   So the worst block is `R₀ = R`, `S₀ = S`, and no independent choice per block is needed. The diagonal requires `σ < 1 − t`. The off-diagonal requires `5λ + ρ < 5 − K − 2t`, i.e.
   `λ < (5 − K − 2t + σ)/6`. Take `σ` just below `min(1 − t, λ)`.
   - If `λ ≥ 1 − t`, this gives `λ < (6 − K − 3t)/6`. Then `2ρ + σ + t = 2λ − σ + t < 1 − K/3 + t < K`, so the
     zero-frequency condition holds.
   - If `λ < 1 − t`, let `σ → λ⁻` with `ρ > 0` small (not `ρ = 0`, since `R > 1` is required), which gives
     `λ < (5 − K − 2t)/5` as a supremum.

## First unsupported estimate / gaps
- (A1) **Located.** ChatGPT read Iwaniec, Acta Arith. 37 (1980) 307–320, p. 309, Theorem 1, eqs. (7)–(9). That theorem
  gives:
  - `D = RS` with `R, S > 1` and `2 ≤ z ≤ √D`;
  - finitely many pieces `J(ε)` with bounded coefficients and `rs | P(z)`;
  - a main-term error `O(ε + ε^{−8}e^{K+L}(log D)^{−1/3})`.

  The same statement is quoted as Friedlander–Iwaniec, *Opera de Cribro*, Theorem 12.20 (well-factorable sequences of level
  `D`, main term `F(s) + ε`, `z = D^{1/s}`). Claude could not open the scan directly, so this rests on ChatGPT's reading and
  on the secondary quotations. Still to write: the sieve axioms for the odd primes with `ω(p) = 1`, and the layer-cake
  argument for the smooth weight `W`.
- The coprimality `(r, s) = 1`, carried by the convolution, and the condition `(r, qs) = 1` sit inside `X_{q,s}`. After
  expansion they give `Σ_{(s, r₁r₂)=1}` and `Σ_{(q, ms)=1}`, handled as in H⁺⁺. This should be written out in full.
- The sum over `s` is bounded trivially. A further gain could come from summing over `s` and `q` jointly, i.e. a
  two-dimensional completion of `e(−nk \bar q/(ms))`.

## §A. Sieve axioms and smoothing (v3)

**A.1 The sifted sequence and its density.** Fix a prime `q ∈ (Q, 2Q]` with `q ∤ N`, and a nonnegative weight `W` on the
odd integers `ℓ ≡ N (mod q)`. For odd squarefree `d` with all prime factors `< z` (hence `(d, q) = 1`, since `z < Q`):

    A_d(W) = Σ_{ℓ odd, d|ℓ, ℓ≡N (q)} W(ℓ/P) = (X/d) + r_d(W),     X = Ŵ(0)·P/(2q),

and `r_d(W)` is the Poisson remainder of Step 2 of `thm:hpp`.
- *Density.* It is `g(p) = 1/p` for every odd prime `p < z`, i.e. `ω(p) = 1`. It does not depend on `N`, `q` or `W`.
- *Dimension.* The linear sieve condition `Π_{w≤p<z, p odd} (1 − 1/p)^{−1} ≤ (log z/log w)(1 + C/log w)` holds by Mertens'
  theorem with an absolute `C`, uniformly in everything. Hence Iwaniec's Theorem 1 applies with constants independent of
  `N`, `q` and `t`.
- *Main term.* With `z = √D`: `X·V(z)·F(2) = X·(2e^{−γ}/log z)(1 + o(1))·e^γ = 4X/log D = 2Ŵ(0)P/(q log D)`.

**A.2 Smoothing by layer-cake.** Iwaniec's theorem is stated for finite sets (multiplicity one). Choose `W` *unimodal*:
nondecreasing on `(−∞, c]` and nonincreasing on `[c, ∞)`. Then every level set `𝒜_y = {ℓ : W(ℓ/P) > y}` is an interval of
odd `ℓ ≡ N (q)`, and

    Σ_ℓ W(ℓ/P)·1_{(ℓ,P_odd(z))=1} = ∫₀^{‖W‖∞} S(𝒜_y, z) dy.

Apply Theorem 1 to each `𝒜_y`, with the same `D = RS`, `z`, `ε`, and with coefficients `γ_j, δ_j` that depend only on
`(D, z, R, S, ε)`, not on the set. Integrating over `y` and using linearity:
- *main terms:* `∫ X_y dy = X(W)`, since `X_y = |𝒜_y|`-density, and `∫ |𝒜_y| dy = Σ W`, i.e. `Ŵ(0)P/(2q)` up to `O(1)`;
- *remainders:* `∫ r_{rs}(𝒜_y) dy = r_{rs}(W)`;
- *error of the main term:* `O(ε + ε^{−8}e^{K+L}(log D)^{−1/3})·X`, uniform in `y`.

Hence the upper bound holds for the smooth weight, with the remainder
`Σ_{j≤J(ε)} Σ_{r<R, s<S, rs|P_odd(z)} γ_j(r)δ_j(s) r_{rs}(W)`, which is exactly the quantity estimated in Steps 2–7 of the
derivation. Since `rs | P_odd(z)`, `rs` is odd and squarefree and `(r, s) = 1` automatically.

**A.3 Primes and the remaining terms.**
- Every prime `ℓ ∈ (z, P]` is odd, coprime to `P_odd(z)` and satisfies `W(ℓ/P) ≥ 1`. So
  `#{ℓ ∈ I, ℓ > z, q | N − ℓ} ≤ Σ_ℓ W(ℓ/P)·1_{(ℓ,P_odd(z))=1}`.
- The primes `ℓ ≤ z` and the primes `q | N` are handled as in `thm:hpp`; they cost `≤ (z + 1) log N`.
- Summing over `q`: `Σ_q log q · 2Ŵ(0)P/(q log D) = (2Ŵ(0)/λ + o(1)) P log 2/L`. Then let `ε → 0` and `Ŵ(0) → 1`, in
  that order, after `P → ∞`.

With §A, Proposition F follows from: Iwaniec 1980, Theorem 1 (as read in the source); Lemmas `lem:sep` and
`lem:completion` of the paper; and the block analysis of Steps 3–7 with the uniform dyadic optimisation. **Status:
derivation complete.** What remains is a final cross-check, and the PI's decision on whether to integrate.

## Revision note (v2)
The changes follow ChatGPT's review on PR #3: the main-term normalisation, a dyadic optimisation that is uniform in the
blocks, `R, S > 1`, and A1 located. The profile and the numbers below are unchanged.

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

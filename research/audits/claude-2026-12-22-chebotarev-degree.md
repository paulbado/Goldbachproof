# Audit: exact cost of Chebotarev majorants and the N ↔ −N reflection (PR #44)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Audited head `8563718`.
- **Task ID:** issue #1 / Wall II / deterministic majorants for Lemma Ω
- **Status:** audited. **Verdict: correct.** The optimisation (1) is proved, and so is the obstruction for a degree cap `D <= (1/2-κ)P`. The even-character remainder bound is open, as the note says.
- **Assumptions:** finite Fourier analysis on abelian groups, the Galois correspondence, BV (fundamental-lemma count of primes with rough `(q-1)/2`) and PNT. The Lenstra Chebotarev notes were not fetched here. Only the standard fixed-field density statement is used.
- **Dependencies:** docs/residual-region.md §7.11 (Lemma Ω: `Σ_large(N) <= (K-1/2-η)P`).

## Statement

1. For signed combinations `F` of class functions pulled back from Galois extensions of degree `<= D`, with `F >= f = Σ_q w_q 1_{x_q = N mod q}` pointwise on `Γ`, the minimum is `min E_Γ F = Σ_q w_q/d_q`, where `d_q = max{d | q-1 : d <= D}`.
2. For the Ω range `√P < q <= P` with weight `log q`, the density main term with `D <= (1/2-κ)P` exceeds `P` by an unbounded factor. With `D = ⌊P/2⌋` it is `<= (1+o(1))P`.
3. The real cyclotomic quotient gives `Σ_large(N) <= (1+o(1))P + 𝓔(N)`, where `𝓔` is the signed even-character remainder. A sufficient condition for Ω is `𝓔(N) <= (K-3/2-σ)P`.

## Proof or derivation (checks)

**(1) Lower bound**
- `K_m(t) = m^{-1}|Σ_{u<m} e(ut/n)|^2` is `>= 0`, has mean 1, takes the value `m` at 0, and has Fourier modes `0 < |k| < m` with coefficients `1-|k|/m`.
- If such a mode had order `n/gcd(n,k) <= D`, it would be a divisor of `n` at most `d_q`. That forces `gcd(n,k) >= m_q > |k|`, which is impossible.
- A nonconstant character of the product has order `>=` some coordinate order `> D`. It is therefore nontrivial on `ker(Γ -> Gal(E_i))`, since otherwise its order would divide the exponent of a group of order `<= D`. So it averages to zero on every coset against the class functions of `E_i`.
- Hence `E F = E(WF) >= E(Wf) = Σ w_q m_q/n_q = Σ w_q/d_q`. ✓

**(1) Attainment**
- The coset indicator in the degree-`d_q` subfield of `Q(ζ_q)` attains the bound. ✓

**(2) Degree threshold**
- For `q ∈ ((1-κ)P, P]`, `q ≡ 3 (4)`, with `(q-1)/2` free of primes `<= z = L^3`: `(q-1)/2 > (1-κ)P/2 - 1 > (1/2-κ)P >= D`. So `m_q > 2`, and since `m_q | 2·(z-rough odd)`, `m_q > z`.
- The count `>> P/(L log z)` is a standard fundamental-lemma/BV argument, and the moduli are `P^{o(1)}`.
- This gives `Li(P)·Σ log q/d_q >> P z/(L log z) = P L^2/(3 log L) -> ∞` relative to `P`.
- At `D = P/2`, `d_q >= (q-1)/2` for all `q`, so the mean is `Σ 2 log q/(q-1) = (1+o(1))L` over `(√P, P]`. ✓

**(3) Reflection**
- For `q ∤ N`: `1_{q|N-ell} + 1_{q|N+ell} = (2/(q-1)) Σ_{χ even} χ̄(N)χ(ell)`.
- The principal term is `Σ_{q∈S} 2 log q·(|I|-1)/(q-1) = (1+o(1))P`.
- Moduli with `q | N` contribute `<= log N = o(P)`.
- Lemma Ω asks for `Σ_large <= (K-1/2-η)P`, so the sufficient condition is `𝓔 <= (K-3/2-σ)P`, which is `1/6-σ` at `K = 5/3`. ✓

**Example and scripts**
- Example `N = 2200, P = 101, q = 13`: `N ≡ 3`. Class 3 gives `{3, 29}`, and class 10 gives `{23, 101}`. ✓
- `scripts/check_reflection_cost.py` reproduces `A = 67.98402`, `B = 53.67541` and `T = 118.63318` at `P = 101, N = 2272`.
- Census: 270 + 836 + 2146 + 8492 + 69510 = 81,254 heights, with 0 where `A >= T` and 11 + 17 + 17 + 13 + 40 = 98 where `A + B >= T`. ✓
- `scripts/check_chebotarev_cost.py`: 214 cyclic and 89 mixed caps. Maximum residuals are `1.4·10^{-14}` and `2.1·10^{-12}`. ✓

## First unsupported estimate / gaps

- None in what is claimed.
- The note correctly limits (1)–(2) to *pointwise class-function majorants followed by density evaluation*. Uniformity in `P` of Chebotarev for fields depending on `P` is not addressed, and the note does not need it, because (2) is a lower bound on the main term only.
- The first open estimate is the even-character bound `𝓔(N) <= (1/6-σ)P` for **every** `N`.

## Quantitative gain (or quantified obstruction)

- No gain on the record (`∫_{1/2}^1 C(t) dt < 7/6` needed; proved 3.24, proposed 3.008).
- The reflection makes the target **harder**. Ω allows the single-residue sum to exceed its mean `P/2` by `(2/3-η)P`, a factor `2K-1 = 7/3`. The two-residue sum has mean `P` and may exceed it only by `(1/6-σ)P`, a factor `7/6`. That is a quarter of the slack, against a doubled main term.
- In Brun–Titchmarsh terms, a two-class bound `C_2(t)` would need an average `<= 7/6` relative to its own main term, whereas currently proved bounds sit near 3.
- The finite census agrees: no height has `A >= T`, but 98 of 81,254 have `A + B >= T`. The degree result is a genuine obstruction: `D = o(P)` cannot work via this strategy.

## Next action

- Keep the sign of the odd characters rather than discarding them.
- Treat the sparse moduli with rough `(q-1)/2` separately, e.g. by a pointwise Brun–Titchmarsh bound on that thin set. Their density is `>> 1/log z`, which is not thin enough without a further idea.

# Referee audit of Theorem H⁺⁺ (average Brun–Titchmarsh for the large residue N)

- **Author (lane):** Claude Code (independent referee pass by a separate agent that had not seen the derivation; summary
  by Claude Code)
- **Date:** 2026-12-16
- **Base commit:** 459c6fa (audit), 64447cb (paper section)
- **Task ID:** issue #1 / H⁺⁺ verification
- **Status:** audited: correct, with constant-level fixes only (all included in the paper version)
- **Assumptions audited:** Selberg's weights `|ρ_d| ≤ 1` (Halberstam–Richert, Th. 3.2); Weil–Estermann bound
  `|S(a,b;c)| ≤ τ(c)(a,b,c)^{1/2}c^{1/2}` (Iwaniec–Kowalski, Cor. 11.12); second-derivative test (Titchmarsh, Lemma 4.5);
  repeated integration by parts (Blomer–Khan–Young, Lemma 8.1); Bombieri–Vinogradov; Montgomery–Vaughan.
- **Dependencies:** `docs/hooley-large-residue.md` §§1–6, 8, 9; paper §6 (`thm:hpp`).

## Checks
1. **CRT / Poisson phase.** It is exactly `(−1)^h e(h n d̄/q)`; checked on 2000 random cases. The reciprocity identity and
   `h₁d̄₁ − h₂d̄₂ ≡ k m̄ (mod q)` were also checked numerically.
2. **Truncation.** `|h| ≤ 2H`, `H = 4EQP^{ξ−1}`. Blocks with `EQ ≤ P^{1−ξ}/4` are negligible.
3. **Separation of variables.** Legitimate. The paper uses Fourier inversion in logarithmic variables with `∫|γ| ≪ 1`, with
   no `P^ξ` loss.
4. **Cauchy–Schwarz.** The extension from primes `q` to all integers adds only nonnegative terms, and
   `(q, d₁d₂) = 1 ⇔ (q, m) = 1`.
5. **Height.** `n/(4E²Q) ≤ V ≤ 32nP^{ξ−1}`, uniformly in `g`.
6. **Zero frequency.** Negligible off the diagonal, since `V ≫ P^{K−2λ−t}`, a positive power because
   `2λ + t < (5−K+t)/3 < K`. Only frequencies `|j| ≲ mV/Q` matter.
7. **gcd averaging.** `Σ_{j≤J} √((a,j,m)) ≤ Jτ(m)`. Block bound `P^{1/2}Q^{1/2} + E^{3/2}Q^{1/2}(N/P)^{1/4}`. The exponent
   condition is exactly `λ < (5−K−2t)/6`. No hidden side condition as `t → 1`.
8. **Selberg normalisation.** `G(z) − ½ log z ≈ 0.840` numerically; the constant `2/λ` and the factor `log 2` are correct.
9. **Small primes.** They contribute `π(z) log N = o(P/L)`.
10. **Sanity check.** At `P = 10⁶`, `K ∈ {5/3, 1.9}` and `t ∈ {0.7, …, 0.95}`, the true ratio
    `Σ log q·n_N(q) / (P log 2/L)` is 1.06–1.11, against the bound 6–10.

## Verdict
**Correct.** Recommended for the manuscript (done in 64447cb). The binding term is Weil's bound applied to each modulus `m`
separately: `E^{3/2}Q^{1/2}(N/P)^{1/4}`.

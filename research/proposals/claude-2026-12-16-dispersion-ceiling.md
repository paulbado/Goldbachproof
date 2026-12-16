# Ceiling of the dispersion architecture: even square-root cancellation of all correlations cannot close Wall II

- **Author (lane):** Claude Code
- **Date:** 2026-12-16
- **Base commit:** e566897
- **Task ID:** issue #1 / factorable-sieve. Follow-up to the grouped Cauchy–Schwarz audit (PR #4): can the structure of
  `δ_s` help?
- **Status:** quantified obstruction. It is an exact computation inside the stated model; it is not a theorem about all
  methods.
- **Assumptions:** the architecture of H⁺⁺, F and the grouped variant:
  1. Poisson summation in `ℓ`;
  2. Cauchy–Schwarz over `q` (or over `(q, s)` or `(q, group)`);
  3. reciprocity and completion in `q` modulo `m = [d₁, d₂]`;
  4. Weil–Estermann for each completed sum, of size `W = √(n|k|/Q) ≤ √(nHE/Q)`.
- **Dependencies:** paper `thm:hpp`; `research/proposals/claude-2026-12-16-factorable-dispersion.md`;
  `research/audits/claude-2026-12-16-grouped-cauchy-schwarz.md`; `docs/hooley-large-residue.md` §11.

## 1. The structure of `δ_s` does not supply a smooth variable
Iwaniec's well-factorable pieces are, up to a fixed sign, indicators of `s = p₁⋯p_k` with each `p_i` in a prescribed dyadic
range. They can be factorised further, but they are never smooth in `s`. The only smooth variables are:
- `q`, once extended to all integers after Cauchy–Schwarz. It is already used, for completion.
- `h`, whose weights `(−1)^h Ŵ(hP/2dq)` are smooth. Summing over `h` without absolute values just inverts the first Poisson
  step and returns the original incidence count, so it is circular.

The distinct-`s` correlations (PR #4) are therefore sums of Kloosterman sums over the moduli `[r₁s₁, r₂s₂]`, with
coefficients supported on products of primes that depend on the modulus. This is the Proposition J situation, in the regime
`Z ≍ V ≥ P^{K−2λ−t}`, where Kuznetsov and Deshouillers–Iwaniec give no saving (`docs/hooley-large-residue.md` §12).

## 2. Best case inside the architecture
Assume, beyond anything known, that the signed correlations over **all** off-diagonal tuples
`(d₁, d₂, h₁, h₂)` (`≍ E²H²` of them) cancel at the square-root rate, each tuple still having the Weil size `W`. With
`H = EQ/P`:

    |T|² ≪ Q·( Q·EH + EH·√(nHE/Q) ),
    block ≪ (P/EQ)|T| ≪ P^{1/2}Q^{1/2} + P^{1/2} E^{1/2} (N/P)^{1/4}.

The level is then `λ < 1 − (K−1)/2 = (3 − K)/2` for every `t` (it is `2/3` at `K = 5/3`). This agrees with
`docs/hooley-large-residue.md` §11.

## 3. This never closes the band
With a constant level `λ`, the cost is `∫_{1/2}^{1} 2/λ = 1/λ = 2/(3 − K)`. Closing needs `2/(3−K) < K − ½`, i.e.
`(3 − K)(K − ½) > 2`. On `[5/3, 2)` the maximum of `(3−K)(K−½)` is **25/16 = 1.5625**, at `K = 7/4`. So the condition fails
on the **whole** band:

| `K` | best-case cost `2/(3−K)` | budget `K − ½` |
|---|---|---|
| 5/3 | 1.500 | 1.167 |
| 1.75 | 1.600 | 1.250 |
| 1.90 | 1.818 | 1.400 |

The Brun–Titchmarsh profile of the paper (3.24), Proposition F (3.008), grouping, and any cancellation among the
coefficients `B_{m,k}` or `δ_s` all live below this ceiling.

## 4. What closing requires: beating Weil for each completed sum
A constant level `λ` closes the band when `λ > 1/(K − ½)` (`6/7` at `K = 5/3`). In the best-case block bound
`P^{1/2}E^{1/2}P^{w}`, Weil gives `w = (K−1)/4`, while closing needs `w < (1 − 1/(K−½))/2`. So the completed sums
`Σ_{(q,m)=1} w(q/Q) e(−nk q̄/m + nk/(mq))` must beat Weil by at least:

| `K` | 5/3 | 1.75 | 1.90 |
|---|---|---|---|
| extra power saving needed in the final block exponent | **2/21 ≈ 0.095** | 0.0875 | 0.082 |

on average over the tuples. **Correction (ChatGPT review, PR #8):** the block bound is the square root of `|T|²`, which is
linear in the per-tuple Weil size. So these numbers are savings in the *final block*. In the completed `q`-sums themselves
the required saving is **twice** as large: `P^{4/21}` at `K = 5/3`. The zero frequency must be treated separately, as in
H⁺⁺. These are incomplete Kloosterman-type sums of length `Q` with modulus `m ≤ E²` and a reciprocal
archimedean phase of height `V ≍ N/P`.

## Consequence for the shared programme
- Further work on the *coefficient side* (`B_{m,k}`, `δ_s`, grouping, factorisations) cannot close Wall II by itself. At
  best it reaches the ceiling `λ = (3−K)/2`, which is the right target for an *improvement*, but not for a closure.
- Closing by this route needs a power saving of about `P^{0.095}` beyond Weil on the completed `q`-sums themselves, on
  average. This is a "beyond square-root" problem for incomplete Kloosterman sums with a large reciprocal phase, of the kind
  that sums of Kloosterman sums over the modulus address only for small `Z`.
- Recommendation:
  1. Record the coefficient-side route as capped at `(3−K)/2`.
  2. Keep F (and any improvement towards `(3−K)/2`) as *quantitative* results.
  3. Treat closure as requiring either the beyond-Weil saving above or a different architecture: no Poisson in `ℓ`, or no
     upper-bound sieve, since the sieve alone already forces a mean level of at least 6/7.

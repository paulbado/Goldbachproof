# Theorem LS⁺: double additive large sieve and a polynomial bound for the exceptional set

**Status: proved (classical large sieve, both forms). Exceptional-set statement, not pointwise.** It improves Theorem LS
(`residual-region.md` §7.10) polynomially on each band `N ≍ P^K`. Origin: proposal by I. O. Bado (16 Dec. 2026), audited here.

## Statement

Notation: `I = I_P`, the primes `3 ≤ ℓ ≤ P`; `L = log P`; sums over `q` run over primes. For `½ < θ < 1`, put

    F_θ(N) = Σ_{√P<q≤P^θ} log q · (n_N(q) − |I|/q).

> **Theorem LS⁺.** For every interval `J` of length `Y`, uniformly in its position,
> `Σ_{N∈J} |F_θ(N)|² ≪ (Y + P^{2θ}) P L²`.
> Hence `#{N ∈ J : |F_θ(N)| ≥ ηP} ≪_η (Y + P^{2θ}) L²/P`.

## Proof (checked)

1. **Fourier expansion.** Put `A(α) = Σ_{ℓ∈I} e(−ℓα)`. Then `n_N(q) = q^{−1} Σ_{a mod q} A(a/q) e(aN/q)`. The term `a = 0`
   is `|I|/q`, so `F_θ(N) = Σ_q Σ_{a=1}^{q−1} c_{q,a} e(aN/q)` with `c_{q,a} = (log q/q) A(a/q)`. For prime `q` the fractions
   `a/q` are reduced.
2. **Arithmetic large sieve on the block `q ~ Q`.** We have `Σ_{q~Q} Σ_a |A(a/q)|² ≤ (P + 4Q²)|I|`. Since `Q ≥ √P`, this gives
   `Σ_{q~Q,a} |c|² ≪ PL`. Summing over the `O(L)` blocks gives `Σ|c|² ≪ PL²`.
3. **Dual large sieve in `N`.** Distinct frequencies `a/q ≠ a′/q′`, with `q, q′ ≤ P^θ`, are `≥ P^{−2θ}`-spaced modulo 1. Hence
   `Σ_{N∈J} |Σ c e(aN/q)|² ≤ (Y + P^{2θ}) Σ|c|²`.
4. **Chebyshev's inequality** gives the counting bound. `□`

## Application to Wall II (checked)

A bad family has `M(N) ≥ (K − o(1))P` (Theorem A). Split `M(N)` by the size of the modulus `q`:
- `q ≤ √P`, by Bombieri–Vinogradov, pointwise: `≤ (½ + o(1))P`.
- `√P < q ≤ P^θ`, outside the exceptional set: `≤ (θ − ½ + η)P`, by Mertens and LS⁺.
- `q > P^θ`, by Theorem S (needs `θ > K − 1`): `≤ 8(1/(1+θ−K) − 1/(2−K))P`.

So no bad family lies outside the exceptional set when `θ + 8(1/(1+θ−K) − 1/(2−K)) < K`.

On a band `N ≤ P^{K+δ}` we have `Y ≤ P^{K+δ} < P^{2θ}`. The number of `N ≍ P^K` that can carry a bad family is therefore
`≪ P^{2θ_min − 1 + o(1)}`:

| `K` | Theorem LS (old) | LS⁺ + Theorem S: `2θ_min − 1` |
|---|---|---|
| 5/3 | 1 | 0.981742 |
| 1.8 | 1 | 0.992119 |
| 1.9 | 1 | 0.997772 |
| 1.95 | 1 | 0.999410 |

At `K = 5/3`, `θ_min = 0.990871…` is the Elliott–Halberstam level of Corollary EH, as it should be.

**With H⁺⁺** (`hooley-large-residue.md` §9, audited within its framework). On `t > θ`, the large moduli cost
`∫_θ^1 12/(5−K−2t) dt = 6 log((5−K−2θ)/(3−K))`. The condition `θ + 6 log((5−K−2θ)/(3−K)) < K` gives `θ_min = 0.910451…` at
`K = 5/3`. Hence there are **at most `P^{0.820903+δ}` values `N ≍ P^{5/3}` that can carry a bad family**, among `≍ P^{5/3}`
even integers.

## Limits

- **Not pointwise.** It excludes no individual `N`.
- **No finite check.** Since `P` is unbounded, the exceptional set cannot be removed by a finite verification. Closing would
  need either a structural property preventing a *first* bad family from lying in the exceptional set, or a pointwise estimate.
- **Bands only.** Over all `N ≤ P²` (`Y = P²`), the bound is again `≪ PL²`, as for Theorem LS. The gain concerns the bands
  `N ≍ P^K` with `K < 2θ_min`.

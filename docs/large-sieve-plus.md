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

## Theorem LS⁺⁺: global exceptional set (all ranks at once)

**Status: proved (audited); the exponent with H⁺⁺ depends on H⁺⁺.** Origin: proposal by I. O. Bado.

Let `𝓔(X; K₀, δ)` be the set of even `N ∈ [X, 2X]` for which there is a prime `P` with `(P, N)` a bad family and
`K₀ ≤ log N/log P ≤ K₀ + δ`.

> For every `η > 0` there is `δ > 0` with `|𝓔(X; 5/3, δ)| ≪_η X^{0.589046+η}` (LS⁺ + Theorem S), and `≪ X^{0.492542+η}` with
> H⁺⁺.

**Proof (checked).** Take the grid `x_j = (1+ρ)^j` and, for each bad `P`, the point with `x ≤ P < (1+ρ)x`.

- *Restricted family.* The rows `N − ℓ`, for primes `ℓ ≤ x`, are a subset of the family, and each is `(1+ρ)x`-smooth.
- *Mass.* With `K_x = log N/log x`, their mass is `(K_x − o(1))x`; Lemma L1 applies, since `N − x > x^{3/2}`.
- *Moduli in `(x, (1+ρ)x]`.* Each such modulus divides at most one row, so these moduli cost `≤ (ρ + o(1))x`. This is absorbed by
  the strict margin for small `ρ`.
- *Moduli up to `x`.* Bombieri–Vinogradov, then LS⁺ at level `x` with `J = [X, 2X]`, then Theorem S at level `x`, which holds
  for every `N`.

This gives `|𝓔_x| ≪ (X/x + x^{2θ−1}) log² x` for each grid point. With `x = X^{1/K + o(1)}` and `O_ρ(log X)` grid points, the
exponent is `β(K,θ) = max(1 − 1/K, (2θ_min − 1)/K)`.

**Over the whole residual band `5/3 ≤ K ≤ 2 − ε` (recomputed by covering with finitely many `δ`-bands):**
- with Theorem S, the supremum of `β` is attained at `K = 5/3`: **`X^{0.589046+η}`**;
- with H⁺⁺, `sup β = max(sup_K (2θ_min−1)/K, 1 − 1/(2−ε)) < ½`: **fewer than `X^{1/2}`** heights `N ∈ [X, 2X]` can carry a
  bad family in the whole band. For example, the maximum of `(2θ_min − 1)/K` over `[5/3, 1.99]` is 0.497487.

**Limit (unchanged).** This is still an exceptional set. Closing needs a pointwise contradiction specific to the first failure.

## No-go: the chain of previous ranks is compatible with equidistribution

**Status: proved (audited). A negative result: the first-failure chain alone cannot push `N` into the exceptional set.**
Origin: proposal by I. O. Bado.

*Witnesses.* If `(P, N)` is a first failure, every prime rank `q < P` needs a witness: primes `i, r` with `3 ≤ i ≤ q ≤ r < P` and
`r | N − i`. Indeed, `(q, N)` is not bad, and no row is prime because `(P, N)` is bad.

*Two witnesses suffice.* Take primes `√P < r ≤ 2√P` and `5 ≤ j ≤ √P`, and impose by CRT
`N ≡ 0 (2)`, `N ≡ 3 (r)`, `N ≡ j (p)`, where `p` is the prime preceding `P`. The intervals `[3, r]` and `[j, p]` then cover all
prime ranks `< P`.

*Counting in `[X, 2X]`, `X = P^{5/3}`.*
- Each pair `(r, j)` gives `≍ X/(2rp) ≍ P^{1/6}` integers `N`.
- There are `≍ P/L²` pairs `(r, j)`.
- Multiplicity is bounded: `j = N mod p` is determined by `N`, and `N − 3 < P²` has at most 3 prime factors `> √P`.

Hence `≫ P^{7/6}/L²` integers `N` satisfy the whole chain. This exceeds every exceptional-set bound available
(`P^{0.98}` with LS⁺ + S, `P^{0.82}` with H⁺⁺). It stays true after adding any extra congruence `N ≡ a (M)` with
`M ≤ P^{1/6−δ}`, even `M ≤ P^{0.34}` against the bound `P^{0.82}`.

*Consequence.* A pointwise contradiction must use the joint structure `FirstFailure ∧ BadFamily ∧ MultipleDeficits`: two
deficient rows whose prime powers are all shared with other rows, and `gcd(N−i, N−j) | i − j`. It cannot come from the rank
chain or from local congruences alone.

## Joint deficits: the elementary budgets are correct but never binding

**Status: lemmas audited (all correct and elementary). Assessment: they cannot produce the contradiction.** Origin: proposals by
I. O. Bado.

Notation: `D` is the set of deficient rows, `z = |D|`, and `m_D(q^a) = #{ℓ ∈ D : q^a | N − ℓ}`; `m_I` and `m_C` are the same
counts over all rows and over the rows outside `D`.

**Checked lemmas.**
- *Two deficient rows.* `gcd(N−ℓ₁, N−ℓ₂) = gcd(N−ℓ₁, ℓ₂−ℓ₁) < P`. With the coprime quotients `A, B`,
  `log lcm ≥ 2 log(N−P) − log P`.
- *Common witnesses.* If `d | A` and `e | B` share a witness row, then `de | N − r`, so there are at most `1 + (P−3)/(de)`
  common witnesses.
- *Multiplicity.* `m_D(q^a) ≤ 1 + (P−3)/(2q^a)` for odd `q`, because differences of odd primes are even. Hence an odd prime
  power `> (P−3)/2` dividing a row is a private certificate. So every odd prime power dividing a deficient row is `≤ (P−3)/2`.
  This is consistent with the Lean certificates in `WilliamsonCertificates.lean`.
- *Large certificate.* At most one base with `q^v > √N` per row.
- *Difference budget.* `Σ_{q,a} C(m_D(q^a), 2) log q = Σ_{i<j} log gcd ≤ Σ_{i<j} log|ℓ_i − ℓ_j|`.
  - Discriminant version: `Π q^{2C(m_D,2)} | Disc(F_D)`.
  - Resultant version: `Π q^{m_D m_C} | Res(F_D, F_C)`.
  - High multiplicity: `Σ_{m_D ≥ k} m_D log q ≤ z(z−1) log P/(k−1)`.

**Why they cannot close the wall.**
- *They hold for every `N`.* None of these inequalities uses badness, apart from the trivial consequences of deficiency.
- *They have large slack for ordinary `N`.* With `P = 10007` and random even `N ≍ P^{5/3}`, over all pairs of rows,
  `Σ log gcd / Σ log|Δ|` is between 0.034 and 0.075. The budget is used only at the rate `O(1/log P)`
  (`scripts/joint_deficit_budget.py`).
- *Deficiency needs no extra global mass.* A row `ℓ` is deficient iff every prime power of `N − ℓ` divides another row. For
  example, if `q > √P`, this asks for one prime `ℓ′ ≡ ℓ (mod q)` in `[3, P]`, which is expected about `P/(q log P)` times. For
  a single row, deficiency is therefore not a rare event. Summed over `ℓ ∈ D`, the resultant budget allows `≈ z·|I|·log P`,
  far above the `≈ zK log P` that deficiency consumes.

**Conclusion.** The joint-deficit route reduces, again, to the density of incidences above `√P` (Lemma Ω). The
discriminant/resultant formulation adds no information that would tighten any budget. Further elementary lemmas of this kind
should not be accumulated.

# The exponent of Wall II: smoothness that can be excluded unconditionally

Status: **theorem with a written proof** (classical Chebyshev–Hooley method, adapted). It does **not** close Wall II. It measures
how far the wall is: bad families require all rows to be `P`-smooth (exponent `1`); we exclude rows being `P^θ`-smooth for every
`θ < θ*(K) ≈ 0.72`.

Notation as in `residual-region.md`: `I = {ℓ prime : 3 ≤ ℓ ≤ P}`, `L = log P`, `K = log N / log P`, `n_N(d) = #{ℓ ∈ I : d | N − ℓ}`.

## Statement

Call `(P, N)` a **θ-bad family** if every row `N − ℓ`, `ℓ ∈ I`, has all its prime factors `≤ P^θ`. A bad family is the case `θ = 1`
(up to the boundary prime `P`, which divides at most one row).

> **Theorem E.** Fix `3/2 < K₁ ≤ K₂ < 2` and put
> `θ*(K) = 1 − ½·exp(−(K − ½)/2)`.
> For every `θ < θ*(K)` with `K ∈ [K₁, K₂]`, and `P ≥ P₀(K₁, K₂, θ)` (ineffective, through Bombieri–Vinogradov), no even `N` with
> `log N / log P = K` carries a θ-bad family. Equivalently: for every such `N` some prime `ℓ ≤ P` has `P⁺(N − ℓ) > P^θ`.

| `K` | 1.55 | 1.60 | 5/3 | 1.70 | 1.75 | 1.80 | 1.90 | → 2 |
|---|---|---|---|---|---|---|---|---|
| `θ*(K)` | 0.704 | 0.712 | 0.721 | 0.726 | 0.732 | 0.739 | 0.752 | 0.764 |

Wall II in this band needs the same statement at `θ = 1`.

## Proof

Let `(P, N)` be θ-bad and put `M_θ(N) = Σ Λ(d) n_N(d)`, over prime powers `d ≤ P` whose prime is `≤ P^θ`.

**Lower bound.** Every prime factor of every row is `≤ P^θ`, so
`Σ_ℓ log(N − ℓ) = M_θ(N) + H`, where `H` counts prime powers `q^a > P` dividing rows. Lemma L1 (`residual-region.md` §7.1) applies
verbatim, since its proof uses only that the prime factors are `< P` and that `N − P > P^{3/2}`. It gives
`H ≤ ((2L + 1)P^{K−1} + √(2P))·KL = o(P)` for `K < 2`. With `Σ_ℓ log(N − ℓ) ≥ |I| log(N − P) = (K + o(1))P`:

    M_θ(N) ≥ (K − o(1)) P.

**Upper bound, for every even `N`.**
- *Moduli `d ≤ √P / L^B`.* By Bombieri–Vinogradov (maximum over classes, hence pointwise in `N`), these contribute
  `≤ π(P) Σ_{d ≤ √P} Λ(d)/φ(d) + o(P) = (½ + o(1)) P`.
- *Window `√P/L^B < d ≤ √P`.* Brun–Titchmarsh gives `O(P log L / L)`.
- *Primes `√P < q ≤ P^θ`.* For `(q, N) = 1`, `n_N(q) ≤ π(P; q, N) ≤ 2P / (φ(q) log(P/q))` (Montgomery–Vaughan); otherwise `n_N(q) ≤ 1`.
  Mertens' theorem gives
  `Σ_{√P<q≤P^θ} log q · n_N(q) ≤ 2P ∫_{1/2}^{θ} dt/(1 − t) + o(P) = (2 log(1/(2(1−θ))) + o(1)) P`.
- *Proper prime powers `q^j > √P`, `j ≥ 2`.* They contribute `o(P)`.

Hence `M_θ(N) ≤ (½ + 2 log(1/(2(1 − θ))) + o(1)) P`.

**Contradiction.** This is `< (K − η)P` exactly when `2 log(1/(2(1−θ))) < K − ½`, i.e. `θ < θ*(K)`. The `o(1)` terms are uniform for
`K ∈ [K₁, K₂]`. Hence `θ`-bad families cannot exist for `θ < θ*(K)` and `P` large. `□`

## What it says about Wall II

- **The gap.** Wall II at height `P^K` (`3/2 < K < 2`) requires excluding `θ`-bad families at `θ = 1`. The classical method reaches
  `θ*(K) ∈ (0.70, 0.77)`. The gap is the moduli `q ∈ (P^{θ*}, P)`, where Brun–Titchmarsh loses `2/(1 − θ)` per scale.
- **Where the known improvements stop.** Theorem S (`switched-sieve.md`) handles `q > P^{1−κ}` with a bounded constant. In between,
  any improvement of the average Brun–Titchmarsh constant for prime moduli and the single residue `N mod q` raises `θ*`.
  Reaching `θ = 1` is Lemma Ω.
- **Discriminating structure.** Unlike graphs of shared prime factors (which ordinary `N` also have, since rows with two factors
  above `√P` are automatically `P`-smooth), the *exponent* `θ` measures the one property only bad families have. It is the natural
  quantity to push.
- **Next target.** Replace Brun–Titchmarsh on `(√P, P^θ]` by any bound with constant `c(t) < 2/(1−t)` on a positive-measure set of
  scales `t`, uniformly in the residue. Every such gain increases `θ*(K)` explicitly via
  `½ + ∫_{1/2}^{θ} c(t) dt = K`.

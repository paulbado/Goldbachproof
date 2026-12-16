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

## Exponential sums: Theorem E is Motohashi's bound, and the record methods transfer

**Identification.** At `K = 1` the formula gives `θ*(1) = 1 − ½e^{−1/4} ≈ 0.6105`, which is exactly Motohashi's 1970 exponent for
the largest prime factor of shifted primes `p − a`. Theorem E is the same Chebyshev–Hooley argument with rows of height `P^K`
instead of `P`. The sufficient condition reads, in the normalisation `π(x;q,a) ≤ C(t)·x/(φ(q) log x)` for almost all `q ~ x^t`
with fixed residue:

    ½ + ∫_{1/2}^{θ} C(t) dt < K.

With `K = 1` this is the classical condition `∫ C < ½` used by Hooley, Deshouillers–Iwaniec, Fouvry, Baker–Harman and R. Li
(arXiv:2508.18285, exponent 0.679). Those improvements come precisely from exponential sums: incomplete Kloosterman sums with Weil's
bound (Hooley), sums of Kloosterman sums through the spectral theory of automorphic forms (Deshouillers–Iwaniec), BFI-type level of
distribution and Harman's sieve (Fouvry, Baker–Harman, Li), and trace functions / arithmetic exponent pairs (Xi–Zheng 2024–25).
The weighted sum is the same as ours: `Σ_p log p · π(x; p, a)` over prime moduli.

**Transfer (conditional).** If Li's average constants hold for the residue `a = N` (i.e. `∫_{1/2}^{0.679} C = ½`), Montgomery–Vaughan
beyond `0.679` gives `θ ≥ 1 − 0.321·e^{−(K−1)/2}`: **0.770** at `K = 5/3`, 0.779 at `K = 1.75`, 0.795 at `K = 1.9` (vs 0.721, 0.732, 0.752).
The missing input is **uniformity in `a`**: these theorems are stated for fixed `a`, essentially `|a| ≤ x`; here `|a| = N = x^K` with
`K ∈ (5/3, 2)`. In the switched form `N − ℓ = q·m`, the cofactor `m ~ N/q` is longer than `x/q`, which changes the bilinear
ranges. This is a well-posed problem, not yet done.

**What closing would require.** Wall II in the band follows from an average Brun–Titchmarsh bound for prime `q ∈ (x^{1/2}, x^{1−κ}]`,
residue `N` fixed, with `∫_{1/2}^{1−κ} C(t) dt < K − ½ − 0.02` (Theorem S covers the top). For `K = 5/3` this is a **mean constant
below about 2.3 on the whole range**, whereas the conjectural truth is `C ≡ 1`. Current methods control `C` well only up to `t ≈ 0.68`;
beyond it nothing better than `2/(1 − t)` is known for a fixed residue. Wall II therefore sits on the same scale as the
shifted-prime problem, in its range of large moduli.

See also [`hooley-large-residue.md`](hooley-large-residue.md): Proposition H (uniform in `N`) gives θ*(5/3) ≈ 0.7387.

## Closing programme by this route, and how hard it is

The route requires an average Brun–Titchmarsh bound `C(t)` over prime moduli `q ~ P^t` with the residue `N` fixed, such that
`½ + ∫_{1/2}^{1−κ} C(t) dt < K − 0.02` (Theorem S takes care of `t > 1 − κ`). At `K = 5/3`, a constant `C ≤ 2.3` on the whole range
suffices.

1. **Weil-type input (uniform in `N`).** In the Hooley–Iwaniec method, `N` enters only through `N mod q`, inside incomplete
   Kloosterman sums `S(hN, ·; q)`, and Weil's bound is uniform in the first argument. If Hooley's 1972 constant `6/(2 − t)` (for
   `x^{1/2} < q < x^{4/5}`, fixed residue) transfers with this uniformity, then `θ*(5/3) ≥ 2 − 1.5·e^{−(K−½)/6} ≈ 0.765`.
   *To verify against Hooley's paper.*
2. **Spectral input.** Deshouillers–Iwaniec bounds for sums of Kloosterman sums lose powers of `|m|`, here `m ~ hN`, with
   `N = P^K` and `K > 1`. Making them uniform for `|a| ≤ x^2` is the real research step. Li-type constants would then give
   `θ*(5/3) ≈ 0.770`.
3. **Closing.** This needs `C(t) ≤ 2.3` on average up to `t = 1 − κ`, i.e. a level of distribution `x^{λ(t)}` with `2/λ ≤ 2.3` for
   moduli `q` up to almost `x`, on average over `q`.

**Calibration.** Any method that gives step 3 *uniformly in `a`* also applies to `a = 1`, `K = 1`. There it yields
`½ + ∫_{1/2}^{θ} C < 1` with `C ≤ 7/3`, i.e. `P⁺(p − 1) > p^{0.714}` infinitely often. That beats the current record of 0.679
(R. Li 2025, after Baker–Harman 1998). So, by this route, closing Wall II is at least as hard as a new record on the shifted-prime
problem, unless the method exploits that `N` is much larger than `P` (no such mechanism is known to us).

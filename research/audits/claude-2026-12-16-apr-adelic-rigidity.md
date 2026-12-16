# Audit of APR (adelic and projective rigidity for Wall II, PR #7) and a quantified no-go for the Diophantine routes

- **Author (lane):** Claude Code
- **Date:** 2026-12-16
- **Base commit:** 1189a8b (PR #7 head 4596e4a)
- **Task ID:** issue #1, PI priority "Wall II only"; cross-review of APR, plus an independent exploration of places, S-units,
  heights and joint reduction
- **Status:** APR §§1–2 audited, **correct**. APR §3 **reduces to an existing result** (the large sieve, Theorem LS).
  Classical Diophantine tools: **vacuous (quantified)**, which is a no-go for those tools, not for Diophantine rigidity
  itself. Corrected after PI review.
- **Assumptions:** none beyond the cited classical theorems; the numbers were computed with Python.

## 1. APR §1 (good-reduction reformulation): correct
- **Units.** `R = ℤ[1/q : q < P prime]`. `BadFamily` requires every prime factor of `N − ℓ` to be `< P` (strict, as in the
  repository), so `N − ℓ ∈ R^*`. For distinct odd primes `i, j ≤ P`, `0 < |i − j| < P`, so `i − j ∈ R^*`.
- **Good reduction.** Hence `(∞, I, N)` has pairwise distinct reductions at every prime `q ≥ P` exactly when the support
  condition holds. The boundary is right: `q > P` would encode only `P`-smoothness.
- **S-unit identities.** The cross-ratio S-unit identities are correct. They contain no information beyond the valuation
  budgets, as APR says.

## 2. APR-3 (single-place saturation): correct
The proof is Thue's lemma:
- `M = ⌊√p⌋ < P` because `p < P²`, and the `(M+1)² > p` pairs give two that collide.
- `B = 0` would force `A ≡ 0` with `|A| ≤ M < p`, hence `A = 0`, a contradiction. So `A, B ≠ 0`.
- Then `a ≡ A/B` with `1 ≤ |A|, |B| < P`, and every integer of absolute value `< P` (with its sign) is an `R`-unit.

So the image of `R^*` is all of `𝔽_p^*`. The consequence is stated correctly: no character mod `p ∈ [P, P²)` that is
trivial on `R^*` can separate bad families.

## 3. APR §3 (joint reductions with a height bound) reduces to the large sieve
- **What the reduction condition says.** At a prime `p ≥ P`, a bad family imposes exactly `N mod p ∉ {ℓ mod p : ℓ ∈ I}`, i.e.
  `|I|` forbidden classes. (For `p ≥ P` and `p < P²`, APR-3 shows that the unit side adds no constraint.) The joint
  condition over a set `T` of such primes, with `N` restricted to a height window `[X, 2X]`, is therefore *exactly* an
  arithmetic large sieve problem with sifted classes `I mod p`.
- **What the large sieve gives.** The Montgomery–Vaughan bound is `≤ (X + Q²)/J(Q)`. Since `K < 2`, `√X < P`. So every
  admissible `Q` needs `Q > P`, hence `Q² > X`, and the bound is `≥ P²/J ≫ PL²`. This is Theorem LS of the paper (§5): an
  exceptional set of size `≈ 7.2 PL²`, never below 1.
- **Optimality.** For the forbidden-class formulation, the large sieve is optimal up to constants: Gallagher's larger sieve
  and its variants do not beat it with `|I| ≍ P/L` classes. So joint reduction with a height constraint yields only
  exceptional-set statements, and we already have the sharper LS⁺ and LS⁺⁺.
- **The other reading.** If §3 is read instead as equidistribution of the height-bounded units, i.e. `P`-smooth numbers in
  `[N−P, N]`, in residue classes, it becomes Hypothesis `Sm′_λ` of the paper (§7). That needs level `λ > 2ρ(K) ∈ (0.864,
  0.978]` for smooth numbers in a short interval of length `N^{1/K}`, far beyond any known result.

## 4. Independent exploration: Diophantine routes (S-units, Baker, abc, subspace)
**Size mismatch.** The relevant set of places has `Σ_{p∈S} log p ≈ P`, while the height of the configuration is
`log N ≈ K log P`. Every finiteness or effectivity theorem for S-unit equations depends at least exponentially on `|S|` or
on `Σ_{p∈S} log p`:
- Evertse's bound on the number of solutions is `3·7^{2|S|+…}`;
- the Baker–Wüstholz lower bound for linear forms in `n` logarithms has constant `C(n) ≈ 18(n+1)! n^{n+1} 32^{n+2}`;
- the subspace theorem with moving `S` has no uniform form.

Such theorems are vacuous when `|S| ≫ log N`.

**Restricting to two rows does not help.**
- With only two rows `i, j`, `S′ = {p : p | (N−i)(N−j)(j−i)}` has `|S′| ≤ 3KL/log 2`, which is about 99 for `P = 10⁶`.
- The linear form `Λ = log((N−i)/(N−j))` has `|Λ| ≍ |i−j|/N ≈ P^{1−K}`, i.e. `log|Λ| ≈ −9` at `P = 10⁶`.
- Baker–Wüstholz only guarantees `log|Λ| ≥ −C(n)·(Π log p)·log B`, with `log C(99) ≈ 1178`, i.e. `|Λ| ≥ exp(−e^{1178}·…)`.
- No contradiction is possible: the true size `P^{1−K}` is astronomically above the bound.

**abc.** The radical `rad((N−i)(N−j)(j−i))` is `≈ N` for generic `P`-smooth rows, and L1 does not make the rows powerful.
abc gives no constraint.

**Conclusion (corrected after PI review).** What is shown is a statement about *tools*, not about the mathematics:
- the classical S-unit, Baker, abc and subspace bounds are **vacuous** here, because the height is tiny compared with the
  size of the set of places;
- single-place characters saturate (APR-3);
- joint reduction in the forbidden-class form is the large sieve (§3).

None of this proves that bad families have no Diophantine rigidity. A rigidity statement exploiting, for example, the
*simultaneous* structure of all `|I|` rows, or bounds whose dependence on `S` is through the actual valuations rather than
`|S|`, is not excluded. The information that can separate bad families is the *density* of
incidences `q | N − ℓ` above `√P`, i.e. Lemma Ω again. Within the analytic route, PR #5 gives the ceiling of the dispersion
architecture.

## 5. First failure (corrected after PI review)
The rank-chain no-go (`docs/large-sieve-plus.md`) shows only this: the conditions "every previous rank is not bad", taken
*alone*, are satisfied by `≫ P^{7/6}/L²` heights, more than any exceptional set. The construction does **not** impose
badness at `P`, so it says nothing about the conjunction `FirstFailure ∧ BadFamily ∧ MultipleDeficits`. Whether the full
first-failure condition carries usable information remains **open**.

## Verdict and recommendation
- **APR §§1–2:** correct. Merge as a proposal at the PI's discretion.
- **APR §3:** not a new target. It is the large sieve (Theorem LS), or Hypothesis `Sm′_λ`.
- **Places, S-units and heights:** the *classical* bounds are vacuous because `|S| ≫ log N` (quantified above). This is not
  an impossibility result: a new rigidity theorem of a different shape is not excluded.
- **Recommended Wall II priority:** the only quantitative lever with recorded gains is the analytic one (H⁺⁺ → F), now
  bounded by the PR #5 ceiling. A closure needs either about `P^{0.095}` beyond Weil on the completed `q`-sums, or an
  argument that controls the density of large prime factors of `N − ℓ` without an upper-bound sieve.

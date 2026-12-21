# The full conjunction FirstFailure ∧ BadFamily ∧ MultipleDeficits in the band: what the certificate structure can and cannot add

- **Author (lane):** Claude Code
- **Date:** 2026-12-16
- **Base commit:** main after #6 (1189a8b), plus PR #8
- **Task ID:** issue #1 / PR #8 PI request: full conjunction; joint obstruction from private certificates and shared maximal
  prime powers
- **Status:** (1) an exact reduction (rigorous, modulo the cited Prop. 17.13 of [CC]); (2) a numerical and heuristic
  assessment, **not** an impossibility theorem; (3) the first unproved step is identified.
- **Assumptions:** Lean definitions `BadFamily`, `Private`, `Deficient`, `MultipleDeficits`, `PreviousRankConditions`,
  `FirstFailure` (`Goldbach/WilliamsonMurII*.lean`); the closure identity (17.1) of [CC]; Prop. 17.13 of [CC] for
  `G(N,P) ≥ 3P/(20 log P)` when `N > P^{3/2}` (analytic, not formalised).
- **Dependencies:** `one_add_absent_le_deficient`, `geomAbs_subset_absent`, `previous_prime_private_of_prc`,
  `large_prime_private`; `scripts/deficiency_rates.py`.

## 1. Exact bookkeeping (from the Lean definitions)
Let `I` be the rows, `S` the primes `3 ≤ q < P` (so `|I| = |S| + 1`), `z` the number of deficient rows and `a` the number of
absent primes.
- **Ownership is injective.** A nondeficient row owns a private prime power `r^a`. Distinct rows own distinct primes: if `r`
  owned rows `ℓ, ℓ′` through `r^a`, `r^b` with `a ≤ b`, then `r^a | r^b | N − ℓ′`, a contradiction.
- **The closure identity.** Hence `z = 1 + a + t + e` ([CC] (17.1); the half `z ≥ 1 + a` is `one_add_absent_le_deficient`).
  Here `t` counts the present primes that own nothing, and `e` counts the extra primes owned by rows that own several.
- **Large primes always own.** An odd `q > (P−3)/2` divides at most one row, because two rows `ℓ ≡ ℓ′ (mod q)` force
  `2q | ℓ − ℓ′`. So every such `q` is either absent or an owner, and **deficient rows are `(P−3)/2`-smooth**.
- **Primes above `√P`.** For `q > √P`, `q²` divides at most one row. A present `q > √P` owns nothing exactly when `n_N(q) ≥ 2`
  and no row is divisible by `q²`.

## 2. In the band, MultipleDeficits is implied by BadFamily
For `N > P^{3/2}`, the geometric absences give `a ≥ G(N,P) ≥ 3P/(20 log P)`
(`geomAbs_subset_absent` together with [CC] Prop. 17.13). Hence

    BadFamily P N ∧ P^{3/2} < N  ⟹  z ≥ 1 + 3P/(20 log P) ≥ 2  ⟹  MultipleDeficits P N   (P large).

So on the residual band `5/3 ≤ K ≤ 2 − ε`, the conjunction is equivalent to `FirstFailure ∧ BadFamily` (with PRC), and **at
least ~13–15 % of the rows are deficient automatically**. `MultipleDeficits` carries no independent information there.
Its content is the lower bound `z ≥ 1 + a + t + e`, which is *forced* by the support condition.

## 3. Is the certificate structure itself rare? Numerical test
`scripts/deficiency_rates.py` uses `P = 10007`, random even `N ∈ [P^{5/3}, 2P^{5/3}]`, and computes the exact `Deficient`
relation, with prime powers counted over **all** rows.

| `N` | `P`-smooth rows | deficient rows | deficient among smooth rows | `G/|I|` (bound 0.133) |
|---|---|---|---|---|
| 6643194 | 0.363 | 0.131 | 0.361 | 0.142 |
| 9212328 | 0.341 | 0.115 | 0.337 | 0.140 |
| 5741068 | 0.430 | 0.180 | 0.419 | 0.149 |
| 7750412 | 0.405 | 0.172 | 0.426 | 0.134 |
| 8623652 | 0.401 | 0.173 | 0.432 | 0.138 |

For ordinary `N`, about **34–43 % of the smooth rows are already deficient**. The ownership pattern required of a bad family
(every nondeficient row owns a prime, every deficient row has only shared maximal powers, and `z` at least about 13 % of the
rows) is therefore *typical* among smooth rows. In this sample, the rare event is not the certificate pattern. It is that
**all** rows are smooth, i.e. that `n_N(q)` is large for the moduli above `√P` (Lemma Ω).

## 4. Answer to the PI's question (synchronised residue classes)
Both kinds of certificates are read off the same incidence pattern `{(ℓ, q^a) : q^a | N − ℓ}`.
- A **private** certificate at `q` means that the maximal valuation in the class `N mod q` is attained by one row.
- A **shared** maximal power means that it is attained by at least two rows.

For each prime separately these are complementary events about one synchronised class, so they cannot conflict at a
single `q`. A joint obstruction would have to couple different primes. The only coupling present in the definitions is the
row itself, through `Σ_q v_q(N−ℓ) log q = log(N − ℓ)`, which is the mass identity behind Theorem A.

**First unproved step.** An inequality of the form
"`#{deficient smooth rows}` and `#{owners}` cannot simultaneously reach `z ≥ 1 + a + t + e` with all rows smooth". Any such
inequality controls the joint law of the incidences `n_N(q)` above `√P`, so it implies a pointwise bound of Lemma Ω type at
the corresponding scale. The data above show that at `K = 5/3` the certificate constraints alone hold with positive
frequency among smooth rows. An obstruction must therefore use the *all rows smooth* event, not the ownership pattern.

## 5. What remains genuinely open (not excluded)
- Structure that the random model does not see: correlations between `FirstFailure` (all previous ranks good, i.e. for each
  `q < P` some row has a prime factor `≥ q`) and badness at `P`. §3 tests only the marginal pattern at rank `P`.
- A statement about the exact owner/absent/extra counts `(a, t, e)` for bad families. In particular `t` and `e` are not
  controlled in the formal record. If one could show `t + e ≥ c|I|` *and* bound it above by an incidence count, that would
  be a genuine coupling.

## Corrections accepted from ChatGPT (PR #8)
- PR #5: the saving needed in the completed `q`-sums is `P^{4/21}` (the `P^{2/21}` refers to the final block). Fixed in
  `claude-2026-12-16-dispersion-ceiling.md`.
- The radical of the product of two generic coprime rows is `≈ N²`, not `≈ N`. abc still gives nothing.

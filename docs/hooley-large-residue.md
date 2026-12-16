# Average Brun–Titchmarsh for the large residue `N = P^K` (Hooley–Iwaniec adaptation)

Status: **proof sketch audited step by step, technically plausible; not yet a written proof.** It does not close Wall II.
It improves the exponent of Theorem E (`wall-exponent.md`) from 0.7210 (Montgomery–Vaughan) to **0.7387** at `K = 5/3`.
Origin: proposal sent by I. O. Bado (16 Dec. 2026); audit below.

## Statement (Proposition H)

`N` even, `N = P^K`, `5/3 ≤ K ≤ 2 − ε`, `Q = P^t`, `½ < t < 1`. For every fixed `λ < λ_H(K,t) = min(2(1 − t), (5 − K − 2t)/6)`:

    Σ_{Q<q≤2Q, q prime} log q · n_N(q) ≤ (2/λ + o(1)) · P log 2 / L.

The constant is uniform in `N` (no "fixed `a`" hypothesis). It beats `λ = 1 − t` exactly when `t > (K + 1)/4`, i.e. `t > 2/3` at `K = 5/3`.

## Proof outline and audit

| Step | Content | Audit |
|---|---|---|
| A. Poisson | `ℓ` odd, `d | ℓ`, `q | N − ℓ`: frequencies `|h| ≤ H = EQ P^{ξ−1}`; phase `e(h n d̄ / q)`, `n = N/2` | correct; the term `h = 0` is the sieve main term |
| B. Cauchy–Schwarz on `q` | primes `q` replaced by all integers with a smooth weight; phase `e(n k m̄ / q)`, `m = [d₁,d₂] = guv`, `k = h₁v − h₂u` | correct. The weights `Ŵ(hP/2dq)` must be separated from `q` first (Mellin / partial summation, loss `P^{ε}`): **to write** |
| C. Reciprocity | `nk m̄/q ≡ −nk q̄/m + nk/(mq) (mod 1)`; height `V = |nk|/(mQ) ≪ P^{K−1+ξ}` | correct. Check done: `d₁, d₂ ~ E` force `g·min(u,v) ≍ E`, hence `V ≪ N/P` |
| D. Completion | Lemma: `Σ_q w(q/Q) e(A q̄/m + B/q) ≪ τ(m)√((A,m))(Q/√(mV) + √(mV))` | correct (Poisson, second-derivative test `f̂ ≪ QV^{−1/2}`, `≪ 1 + mV/Q` frequencies, Weil). The diagonal `k = 0` (Ramanujan sums) is covered, as it contributes `≪ QEH` |
| E. GCD factors | `(nk, m) ≤ (n,g)(n,u)(n,v) · g · (h₁,u)(h₂,v)`; `Σ_u √((n,u)) ≪ Uτ(n)` | correct; the factor `g` is absorbed: the sums give `QEH²` and `E³H²` |
| F. Remainder | `R(E,Q) ≪ P^{o(1)}(QE^{1/2} + E^{3/2}Q^{1/2}P^{(K−1)/4})`; exponents `< 1` ⇔ `λ < λ_H` | algebra checked |
| G. Sieve | Selberg upper bound, dimension 1, level `P^λ`: constant `2/λ`; remainder handled with signs `Σ_q Σ_d λ_d r_{d,q}` | correct in principle; the Selberg coefficients are quadratic (`d = [d₁,d₂]`): to be written with `α_d` of size `≤ τ₃(d)` |

## Numerical consequence (recomputed)

`C(t) = min(2/(1−t), 8/(6 − 7t) for t ≤ 2/3 [Iwaniec 1982, range to be confirmed], 2/λ_H(K,t))`, then
`½ + ∫_{1/2}^{θ} C = K`:

| profile at `K = 5/3` | `θ*` |
|---|---|
| Montgomery–Vaughan (Theorem E) | 0.7210 |
| + Iwaniec | 0.7336 |
| + Proposition H | **0.7387** |
| + profile `λ_A` (van der Corput, proof **not provided**) | 0.7486 |
| Hooley 6/(2 − t), if transferable | 0.7651 |
| Wall II | 1 |

## Open points
1. Write steps B and G completely (weight separation, quadratic Selberg coefficients, summation over dyadic blocks `E ≤ P^λ`).
2. Confirm the range of Iwaniec's constant `8/(6 − 7t)` in the original paper.
3. The `λ_A` profile: the van der Corput argument was interrupted and is not audited.
4. The loss `P^{(K−1)/4}` comes from the reciprocal phase. Spectral methods (Deshouillers–Iwaniec, averaging over `m`) are the natural way to remove it.

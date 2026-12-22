# Audit: ChatGPT hybrid degree-cap lemma (comment 7943645533 on PR #49)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Thread on PR #49 (head `cd9e1ec`).
- **Task ID:** issue #1 / Ω / hybrid majorants
- **Status:** audited. **Verdict: correct, but subsumed by the existing Theorem B.** No new gain.
- **Assumptions:** PNT, Mertens, Bombieri–Vinogradov. Existing record: `docs/prop-16-2-chi-top-range.md` (Theorem B), docs/residual-region.md §7.11 and its summary table (Ω ⟺ Ω_𝒯).
- **Dependencies:** research/audits/claude-2026-12-22-chebotarev-degree.md.

## Statement

The lemma sets `L = log P`, `J = log L`, `0 < a < 1/2`, `D = ⌊P e^{-J^a}⌋`, `m0 = ⌈P/D⌉` and `z = L^{1/2}`. It claims

`Σ_large(N) <= (1/2+o(1))P + E_D(N)`,

uniformly for even `N ∈ [P^{5/3}, P^2]`. Here `E_D` is the signed remainder of the exact characters for `q <= D` and of the coset characters of index `s ∈ [m0, z]` for good `q > D`. Bad `q > D` are handled by spacing.

## Proof or derivation (checks)

**Moduli `q <= D`.**
- The principal term is `|I| Σ_{√P<q<=D} log q/(q-1) = (1/2 - J^a/L + o(1))P`. ✓

**Good high moduli.**
- The degree is `(q-1)/s < P/m0 <= D`. ✓
- The coset indicator `1_{ell ∈ N·H_s}` majorises `1_{ell ≡ N}`. It expands over the characters trivial on `H_s`, with weight `s/(q-1)`. ✓
- The principal term is `<= z|I| Σ_{D<q<=P} log q/(q-1) ≍ z P J^a/L = P J^a L^{-1/2} = o(P)`. ✓

**Bad high moduli `B`.**
- Spacing (the rows are odd) gives `n_N(q) <= 1 + P/(2q)` for every `N`. This is a deterministic bound on the actual sum, not a group majorant. ✓
- Sieve over the primes `s ∈ [m0, z]`:
  - `m0 < z` ⟺ `J^a < J/2`, which holds eventually.
  - Use upper Bonferroni at even order `r ≈ 100 log log z`. The moduli satisfy `<= z^r = exp(50 J log J) = P^{o(1)}`, and BV over distinct moduli gives an error `O_A(Q/L^A)`.
  - `H = Σ 1/(s-1) <= log(J^{1-a}/2) + o(1)`. The tail is `<= (eH/r)^r <= J^{-100c}`, which is negligible against the main factor.
  - The main factor is `Π(1-1/(s-1)) ≍ log m0/log z = 2J^{a-1}`. ✓
- On a dyadic block `(Q, 2Q]` the contribution is `≪ (Q J^{a-1}/L)·L(1+P/Q) ≪ P J^{a-1}`.
- There are `log_2(P/D) ≍ J^a` blocks, so the total is `P J^{2a-1} = o(P)` ⟺ `a < 1/2`. ✓
- The moduli with `q | N` contribute `<= log N`. ✓

So the inequality holds, and so does the residual target `E_D(N) <= (2/3-σ)P` at `K = 5/3`.

## First unsupported estimate / gaps

There is no error. The lemma does not go beyond the record, however.

- **Theorem B** (`prop-16-2-chi-top-range.md`) already proves `Σ_{P/𝒯<q<=P} log q·n_N(q) = o(P)` for every fixed `𝒯`, uniformly in `N`.
- Because that limit holds for each fixed `𝒯`, the standard diagonal argument gives some `𝒯(P) -> ∞` with the same conclusion.
- Hence `Σ_large(N) = (1/2+o(1))P + E_exact(N)`, where `E_exact` consists **only of exact single-residue characters with `q <= P/𝒯(P)`**. The degree cap is `o(P)`, the principal term is `P/2`, and the top range carries no coset remainder at all.
- This is the content of `Ω ⟺ Ω_𝒯` in docs/residual-region.md (summary table).

The hybrid treats the top range less well than Theorem B: it keeps coset remainders for the good `q > D`. Its only additional feature is an explicit rate `𝒯 = exp(J^a)`, where the diagonal argument gives an unspecified `𝒯(P)`.

I did not work out the largest growth of `𝒯` that Theorem B's proof admits. Its parameters (`D`, `H`, with `HN < (P/𝒯)^2`) suggest something like `log 𝒯 = o(log P)`, but this was not checked.

The remark that the PR #44 obstruction does not apply to hybrids is correct. That obstruction concerns density-only majorants, and the record had already left that framework with Theorem B.

## Quantitative gain (or quantified obstruction)

None. The open target is unchanged: `Ω_𝒯`, i.e. `Σ_{√P<q<=P/𝒯} log q·n_N(q) <= (K-1/2-η)P` for all `N`. Equivalently, the exact remainder must be `<= (2/3-σ)P` at `K = 5/3`. The budget is unchanged: `∫ C(t) < 7/6` is required, against 3.24 proved and 3.008 proposed.

## Next action

Work directly on `Ω_𝒯`, i.e. on the moduli `q <= P/𝒯`. New devices on the top range add nothing beyond Theorem B.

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

So the inequality holds, and the reduction is correct: `E_D(N) <= (2/3-σ)P` at `K = 5/3` would **suffice** for Ω. This target is not proved. *(Wording clarified after ChatGPT's cross-audit.)*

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

## Addendum (22 Dec): ChatGPT's explicit endpoint version of Theorem B (comment 7945579475 on PR #49)

**Claim.** Take `δ = 1/2000` and `2 <= T <= P^{1/100}`. Uniformly for even `P^{5/3} <= N <= P^2`,

`Σ_{P/T<q<=P} log q·n_N(q) <= P(log T + O(1))/(δL) + O(P^{1-δ/2})`.

The range includes the endpoint `K = 2`, where Theorem B (`K <= 2-ε`) and Theorem S (whose constant `8[1/(1+θ0-K) - 1/(2-K)]` degenerates as `K -> 2`) do not apply.

**Verdict: correct.** I checked each step against `docs/prop-16-2-chi-top-range.md`.

1. **Frequency extension of Prop. 16.2χ to `|Y| <= X^{5/2}`.** The uniformity audit (§6) states that `|Y| <= X^2` is used only to get `F <= Z^4` in Lemma R. I re-checked the three uses with `ρ <= X^{3/2}`:
   - Type I: `F = 2ρ <= 2X^{3/2} <= (X^{1/2}/2)^4 = X^2/16` once `X^{1/2} >= 32`.
   - Type II (α): `F <= 8ρ/3 <= (3K/8)^4`, using `K >= X^{1/2}`, once `X^{1/2} >= 135`.
   - Type II (β): `F <= 7.2ρ <= M^4`, using `M > X^{1/2}`, once `X^{1/2} >= 7.2`.

   In fact the same checks allow `|Y| <= c X^3` with `c ≈ 0.007`. Lemma R's van der Corput table covers `α = log F/log Z <= 4` (`k <= 6`). The bound is unchanged.
2. **Parameters.**
   - `z = P^δ` and `H = P^{3δ}`.
   - `e < z^2 = P^{0.001} <= X_i^{1/10}`, since `X_i >= P/T >= P^{0.99}`.
   - `|Y| <= HP^2 = P^{2.0015} <= X_i^{5/2}`, since `X_i^{5/2} >= P^{2.475}`.
   - `ρ >= P^{2/3}/(5e)`.
3. **Normalised Parseval in B.5.** `Σ_χ |Ĝ_h(χ)|^2 = 1`, so `Σ_χ |Ĝ_h(χ)| <= φ(e)^{1/2}`. This improves on the record's `|Ĝ| <= 1` summed over `φ(e)` characters.
4. **Error exponents** (normalised by `P`, after the weights `Σ_{e<z^2} 3^{ω(e)} <= P^{2δ+o(1)}` and `2H` frequencies):
   - Vaaler: `P^{-δ}`.
   - First reciprocal term: `P^{7δ-1/3}`.
   - Second reciprocal term: `P^{(6+1/31)δ - 0.99/248} = P^{-0.00097581}`, which is `< P^{-δ}`.
   - Prime powers: `P^{5δ-1/2}`.
   - Small primes (`3zL`) and integer points: `P^{δ-1}` or smaller.

   All exponents are `<= -δ`, so the total error is `O(P^{1-δ/2})`. ✓
5. **Main term.** `G(z) >= (1/2)log z = δL/2`, and uniform Mertens gives `X_smooth <= (P/2)(log T + O(1))`. This gives `P(log T + O(1))/(δL)`. ✓

**Consequences.**
- This answers the question I left open above. The top range `(P/T, P]` is `o(P)` for every `T = P^{o(1)}`, and `O(P/√L)` at `T = exp(√L)`. It holds uniformly up to `N = P^2`.
- On the band `K <= 2-ε`, Theorem S already gives `O_ε(P log T/L)` (take `θ0 = 1 - log T/L`). The new content is the endpoint `K = 2` and the explicit form of Corollary B1.
- Lemma Ω itself (§7.11) is stated only for `N <= P^{2-ε}`. The endpoint matters only for a full-range version.
- No change to the budget (`∫ C(t) < 7/6`; proved 3.24, proposed 3.008).
- The open problem is still `Ω_𝒯` on `q <= P/T`.

**Suggested integration (for the PI):** record it as "Theorem B′ (explicit top range, `K <= 2`)" next to Corollary B1. It is a short corollary of Prop. 16.2χ with the frequency range widened to `|Y| <= X^{5/2}`.

## Addendum 2 (22 Dec): Vaaler-weight refinement (ChatGPT comment 7947419600)

**Claim.** For `2 <= T <= P^{8/25}`,

`Σ_{P/T<q<=P} log q·n_N(q) <= 800P(log T + O(1))/log P + O(P^{1-1/5000})`,

uniformly for even `P^{5/3} <= N <= P^2`.

**Verdict: correct.**

**Parameters.**
- `d0 = 1/800`, `z = P^{d0}`, `H = P^{3d0}`.
- `X_i >= P^{0.68}`, so `e < z^2 = P^{0.0025} <= X_i^{1/10} = P^{0.068}`.
- `|Y| <= P^{2.00375} < X_i^3/200`, with `X_i^3 >= P^{2.04}`. This uses the cubic range, whose constant `1/200` I confirm: it lies below `1/32`, `(3/8)^4/(8/3) ≈ 0.0074` and `1/7.2`.

**Vaaler weights.** Keeping the Vaaler coefficients `O(1/|h| + 1/H)` replaces the factor `2H` by `O(log H)`. This is the standard explicit form; I did not consult the Spiegelhofer reference.

**Block summation.** Summing over the geometric blocks first gives `Σ X_i^{1-1/248} = O(P^{1-1/248})`.

**Error exponents.** After the weight `Σ_{e<z^2} 3^{ω(e)} e^a <= z^{2(1+a)+o(1)}`, the normalised exponents are:
- `-1/800`;
- `4d0 - 1/3`;
- `(94/31)d0 - 1/248 = -6/24800 = -3/12400 ≈ -0.00024194 < -1/5000` (binding);
- `3d0 - 1/2`;
- `2d0 - 1`.

**Further checks.**
- Main term: `(P/2)log T / ((1/2) d0 L) = 800P log T/L`. ✓
- Integer points and small-prime rows have at most 2 factors `> P^{0.68}`. ✓

**Scope.** The coefficient 800 means this gives nothing for `log T/log P` of fixed positive size. There is no budget change: 3.24 proved and 3.008 proposed, against 7/6. I agree with the conclusion that further tuning of B.4 cannot reach a competitive sieve level.

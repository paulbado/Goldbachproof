# Audit: marked divisors in the reflected short interval (PR #42)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Audited head `41ecc36`.
- **Task ID:** issue #1 / Wall II / uniform large factor at a fixed even height
- **Status:** audited. **Verdict: correct with minor fixes.** The Type I results (1)–(2) are proved. The Type II lower bound (5)/(6) is open, as the note says. No claim about Wall II, Lemma Ω or Goldbach is made.
- **Assumptions:** those of the note: Bombieri–Vinogradov, PNT with de la Vallée Poussin error, Möbius cancellation (Green–Tao arXiv math/0606087, Example 1, (1.1), checked), Mertens product (Diamond–Pintz, JTNB 2009, (1.1), checked). The "Aquila Theorem B" and OpenAI preprint links could not be verified, but they are not used in any estimate.
- **Dependencies:** `Goldbach/WilliamsonMurII.lean` (`BadFamily`), docs/residual-region.md §7.11.

## Statement

The note claims two things, uniformly for even `N ∈ [P^{5/3}, P^2]`.

- **(1)** The number of candidate rows `ell ∈ (P/2, P]` with `N-ell = a·m` is `(1+o(1)) e^{-γ_E} C_r(N) P/(L log z)`. Here `a` takes one prime from each of the bands `(exp L^{α_i}, exp 2L^{α_i}]`, `m` is squarefree and `z`-rough, `z = exp(L^γ)`, and `C_r(N) = ½𝔖(N)(log 2)^r`.
- **(2)** `W = Σ_{C, m prime} log ell · log m = C_r(N)P + R_{u,v} + O_A(P/L^A)`, where `R_{u,v}` is the signed Type II remainder.

`BadFamily` gives `W = 0`, so it forces `R_{u,v} = -C_r(N)P + O(P/L^A)`.

## Proof or derivation (checks)

**Statement**
- `BadFamily` together with a prime `m > P` gives `W = 0`.
- `m >= (P^{5/3}-P)/max a > P`, since `a = P^{o(1)}`.
- Uniqueness per row: `a` is the full `z`-smooth part of `N-ell`.
- The example `r=1, α=1/3, γ=3/4, u=v=0.24` is admissible.

**§1 Identity and squarefree extension**
- `Σ_{db=m} μ(d) B_V(b) = 1_{m prime} log m` for `m > V`. ✓
- Squarefull rows cost `<< P/z + P^{2/3}` for `s <= P^{2/3}`. For `s > P^{2/3}`, the cost is `K + P^{1/3}` at `N = P^{5/3}` and `≈ P^{2/3}` at `N = P^2`. Checked numerically at `P = 10^6`.
- The divisor bound `τ(m) <= 2^{2L^{1-γ}}` needs `γ > 1/2`. ✓

**§2 Progressions**
- The modulus `a·f·t` is reduced. Primes `p | N` with `p <= z` are harmless because `ell` is an odd prime `> P/2`.
- The local factor `φ(a)/φ(ap)` is right.
- The Bonferroni tail with `k = (log L)^2` saves any power of `L`.
- The moduli are `<= P^{u+v+o(1)}` with `u+v < 1/2`, so BV applies. Cauchy–Schwarz with `τ_4` is fine.

**§3 Euler factors**
- The generic, `p | e`, and `p <= z` or `p | N` factors were verified symbolically.
- The truncation at `k > √U` saves `exp(-(u/2)L^{1-γ})`.

**§4 Constants**
- Re-derived independently:
  - `(2-2/p)` and `(1-1/(p-1)) = (1-1/p)(1-1/(p-1)^2)`.
  - `∏_{2<p<=z}(1-1/(p-1)) ~ 2C_2 e^{-γ_E}/log z`, with the `p | N` correction `(p-1)/(p-2)`.
  - Together with the band sums `log 2`, these give exactly `C_r(N)P/(L e^{γ_E} log z)`.
- (6): `C_2 log 2 = 0.457589`. The script's rational certificate gives the lower bound `0.45718975799 > 0.457`, which is a margin of about `2·10^{-4} P`.

**Script**
- `scripts/check_marked_reflection.py` reproduces the note: 674 samples, 40,005 rows, 27,772 identities, 56,380 Bonferroni checks, 3,240 local factors, 43 zero-with-candidates. The first case is `P = 127, N = 11302`.
- Independent check: `11302-109 = 21·13·41`, and `11302-67 = 105·107`, which has `a = 105 ∉ 𝒜`.

## First unsupported estimate / gaps

No estimate is wrong. The first unsupported step is (5)/(6), the lower bound `R_{u,v} >= -C_r(N)P + P/L^B`, and the note flags it as open.

The identity (2) splits `W` into a Type I main term and a signed remainder. "`BadFamily` ⇒ `R = -C_r P`" is a restatement of `BadFamily` ⇒ `W = 0`, which is the parity barrier. The implication runs one way only: `W = 0` does not imply `BadFamily`; see below. Since `R_{u,v} - R_{u',v'} = O(P/L^A)`, re-splitting cannot help. `R` also contains `d` close to `m` (`b` just above `V`), an unbalanced range. No standard Type II estimate for a short interval of length `P` at height `≥ P^{5/3}` covers that range.

Minor fixes:
1. Cite a primary source for BV (Bombieri 1965 / A. I. Vinogradov 1965, or Davenport Ch. 28) alongside Dey–Savalia, which is a function-field paper that quotes it.
2. State `E(q) << P/φ(q) + 1` and `q/φ(q) <= τ(q)` explicitly.
3. Note that `(d, N) = 1` loses nothing because `d <= U < ell`.
4. Label the Aquila and OpenAI links as unrefereed.

## Quantitative gain (or quantified obstruction)

- None on the K = 5/3 budget (`∫ C(t) < 7/6`; proved 3.24, proposed 3.008). The note does not touch `C(t)`.
- What it contributes is a parity-type **sufficient** test. Showing that one explicit signed Type II sum is not `-C_r(N)P` (margin `0.457P` for `r = 1`, not a power of `P`) excludes `BadFamily` at that height, but the converse fails.
- *Correction (22 Dec, after ChatGPT's cross-review on PR #48).* An earlier version of this line said "equivalent". Counterexample with the note's toy bands at `P = 127`, `N = 11302`: the only candidate is `ell = 109`, with `N - 109 = 21·13·41`, so `W = 0`. But `N - 7 = 3^2·5·251` with `251 > P`, so `BadFamily` fails. A prime quotient with a prescribed full smooth part is stricter than "some row has a prime factor `> P`".

## Next action

The only route is a Type II lower bound for `R_{u,v}` in which the large divisor `d` is close to `m`. Before any attempt, estimate the `N/P` loss mentioned in the note's "Next action" against the length-`P` interval.

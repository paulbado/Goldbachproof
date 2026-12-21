# Audit of the Williamson-paper rewrite: fixed-level small factor (Thm `thm:level`), Möbius divergence (Thm `thm:twist`) and the bilinear reduction (Thm `thm:balanced`)

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); audited material at `a2d7d99` on branch `chatgpt/williamson-height-pairs-2026-12-19`
- **Task ID:** issue #1 / adversarial audit of the material pushed 2026-12-20 (commits `c351cdc`, `fd3645b`, `a352d61`, `a2d7d99`)
- **Status:** audited. Verdict **correct**. Every numerical constant reproduces; two constants are
  slightly conservative and can be improved; one bibliographic item could not be verified.
- **Assumptions audited:** the standard Elliott–Halberstam conjecture of §`sec:conditional`
  (one-sided, `max_{(a,d)=1}`, moduli `d ≤ P^θ`, counting `π(P;d,a)`), Iwaniec's linear-sieve
  error term (Acta Arith. 37 (1980), 307–320), Friedlander–Iwaniec *Opera de Cribro*,
  Davenport for `M(x) ≪ x/(log x)^H` and Vaughan's identity.
- **Dependencies:** `docs/tex/closure-chain-reduction-and-obstruction.tex` (branch head),
  `scripts/check_williamson_paper.py`, `docs/hooley-large-residue.md`,
  `research/proposals/claude-2026-12-16-factorable-dispersion.md`.
- **Reproduction:** `python3 -B scripts/claude_20261221_eh_level_twist.py`

## 1. Scope

The branch is 367 commits ahead of `main`. The mathematically new material relative to the last
Claude-lane item (issue #1 comment of 2026-12-17 06:41 UTC) is the block added at
`docs/tex/closure-chain-reduction-and-obstruction.tex:2990–3665` by `fd3645b` and `a352d61`:

1. §`sec:level`, Theorem `thm:level` and Lemmas `lem:signs`, `lem:quadratic` — a small prime
   factor at one *fixed* level of distribution;
2. §`sec:twist`, Theorem `thm:twist` — a necessary lower bound for signed Möbius sums on a
   prescribed interior range of moduli;
3. §`sec:twist` (second half), Proposition `prop:type-one` and Theorem `thm:balanced` — a
   Type-I/divisor estimate under EH, and the reduction of the remaining problem to one bilinear
   estimate.

Nothing in this block claims Wall I, Wall II, Lemma Ω or Goldbach. §`sec:obstruction` states
explicitly that the signed estimate and both walls remain open, and that `λ = 0` (no prime
complements) is consistent with the parity identities. **The paper does not overclaim.**

## 2. Re-derivation

### 2.1 `lem:signs` (harmonic measures split by the Möbius sign) — correct

With `g(v) = 1_{v≥1}/v` and `w_σ = Σ_{k≥1} σ^k g^{*k}/k!`, the stated functional equation
`v w_σ(v) = σ(1 + ∫_1^{v−1} w_σ)` is right. `w_+ = ω` is Buchstab. For `w_− = −h`,
`h(v) = ρ(v−1)/v`, the equation reduces to

```
ρ(v−1) = 1 − ∫_1^{v−1} ρ(y−1)/y dy ,
```

which holds because `ρ(t)/(1+t) = −ρ'(1+t)`, so the integral telescopes to `1 − ρ(v−1)`.
Even `k` (i.e. `μ(d) = +1`) then has density `(w_+ + w_−)/2 = (ω − h)/2` and odd `k` has
`(ω + h)/2`, as stated.

### 2.2 `eq:sieve-width`: `e^{−γ}F = ω + h`, `e^{−γ}f = ω − h` — correct, and worth recording

This is the cleanest step in the new material and I verified it independently. Put `A = ω + h`,
`B = ω − h`. Then

```
(sA)' = ω(s−1) + ρ'(s−1) = ω(s−1) − ρ(s−2)/(s−1) = B(s−1),
(sB)' = ω(s−1) + h(s−1)                            = A(s−1),
```

which are exactly the linear-sieve delay equations `(sF)' = f(s−1)`, `(sf)' = F(s−1)`; and on
`1 ≤ s ≤ 2`, `sA(s) = 1 + ρ(s−1) = 2` and `sB(s) = 0`, matching `sF(s) = 2e^γ`, `sf(s) = 0`.
So the identification is forced. In particular `e^{−γ}f(3) = 2 log 2 / 3`, which is the constant
used in `thm:twist` and `thm:balanced`.

### 2.3 `lem:quadratic` (the shifted quadratic weight) — correct; constant slightly conservative

The divisor identity

```
Σ_{d|n} μ(d) t_{n/d}(t_{n/d} − 4α) = Λ₂(n)/l² − 4α Λ(n)/l
```

was verified exactly (`Fraction`-free but at machine precision, all `2 ≤ n ≤ 4000`, no violation),
together with `Λ₂(p) = log²p`, `Λ₂(pq) = 2 log p log q` and `Λ₂ ≡ 0` for `ω(n) ≥ 3`. The shift by
`4α²` is harmless because `Σ_{d|n} μ(d) = 0` for `n > 1`. The integer-side main term `2 − 6α`
is right: primes give `1 − 4α`, and the squarefree semiprimes give, after Mertens,
`∫_α^{1−α} dt = 1 − 2α`.

The three losses:

| loss | paper | reproduced |
|---|---|---|
| `u ≥ 10`, `0.57α∫_2^∞ Q(s)ρ(s−1)/s ds` with `Q(s) = (s+3)(s−1)` | `≤ 0.519τ` incl. `0.01α` | `0.5170422τ` |
| `u < 10` tail `20α(U+1)²/⌊U−14⌋!` | `< 0.01α` | `0.003445α` at `U = 24`, decreasing in `U` |
| `ℬ`, `d > X^{1−5α}` | `≤ 0.0001τ` | `O(1/18!)`, i.e. `< 10^{-13}τ` |
| `𝒜`, `d > X^{1−5α}`, `0.57α(5/2 + 0.57·23/3)` | `< 1.306τ` | `1.3053τ` |

The closed form of the first integral is exactly right. Substituting `t = s − 1`,

```
∫_2^∞ (s + 2 − 3/s) ρ(s−1) ds = ∫_1^∞ tρ + 3∫_1^∞ ρ − 3∫_1^∞ ρ(t)/(1+t) dt
                              = (e^γ − ½) + 3(e^γ − 1) − 3(1 − log 2)
                              = 4e^γ − 13/2 + 3 log 2 = 2.70373121…
```

and I confirmed the value by numerically integrating a grid solution of Dickman's equation
(agreement to 8 digits), together with `∫_0^∞ ρ = ∫_0^∞ tρ = e^γ` and
`∫_1^∞ ρ(t)/(1+t) dt = ρ(2) = 1 − log 2`.

The auxiliary bounds are also right: `max_{v≥2} ω(v) = ω(2.76322…) = 0.5671433 ≤ 0.568`
(the paper's `log(1/0.568) = 0.56563 < 0.568` is a valid proof of this), and
`ω(10) + h(10) = 0.5614682 ≤ 0.57`. The elementary integrals
`∫_1^2 (4−y) dy = 5/2` and `∫_2^5 |y(y−4)| dy = 23/3` are exact.

**Sharpening.** Adding the paper's own four bounds gives `3.822442τ`, not `3.826τ` (and
`3.822342τ` if the `𝒪(1/18!)` range is taken at its true size rather than at the stated
`0.0001τ`). The published constant is conservative by about `0.0036τ`; this matters below.

The step I looked at hardest is `c(s) = ω(s+3) ∈ [e^{−γ}f(s), e^{−γ}F(s)]`. The paper justifies it
softly ("by the integer sieve"), which is legitimate — `ℬ` is the integers, so the two linear-sieve
bounds apply to it at the same parameter `s` and the true main term must lie between them.
I also checked it quantitatively: `|ω(s+3) − ω(s)| ≤ h(s)` holds with room at every `s` on a
`0.01` grid in `[2,12]` (at `s = 2`: `0 ≤ ω(5) = 0.5615` against `[0.0, 1.0]`). No violation.

### 2.4 `thm:level` — correct, and tight

With `α = τ/3`, `β = 17τ/10`:

* the discarded range `β ≤ t_r ≤ 1/2` is bounded by `4∫_β^{1/2} (1−t)/(1−τ−t) dt
  = 2 − 4β + 4τ log((1−τ−β)/(½−τ)) ≤ 2 − 4β + 4τ log 2`, the last step needing `β ≥ τ` — true;
* hence `(G + 2βE)/𝒞 ≥ 4β − 3.826τ − 4τ log 2 = (6.8 − 3.826 − 2.772589)τ = 0.2014113τ > τ/5`.
  The margin over `τ/5` is **0.0014113τ**, i.e. under 0.71 % — the sharpest point in the section.
* `G = 0` forces `2βE ≥ τ𝒞/5`, i.e. `E ≥ 𝒞/17` ✓ (`1/(10·1.7) = 1/17` exactly);
* `2β < 1` makes `G + E ≥ G + 2βE`, so the index count follows ✓;
* `U = 3/τ ≥ 24` ⟺ `τ ≤ 1/8` ✓, and `d ≤ X^{1−5α}` gives `s = U − 3 − u ≥ 2` ✓.

The `ξ` claims are correct but only just. `ξ > β/(1−β)` with `β = 1.7τ` requires
`τ < 0.3/3.4 = 0.0882353` for `ξ = 2τ` (and `1/12 = 0.08333` ✓) and
`τ < 0.05/2.975 = 0.0168067` for `ξ = 7τ/4` (and `1/60 = 0.0166667` ✓, a 0.84 % margin).
The worked example (`P = N`, `θ = 0.999`, `τ = 0.001`, `ξ = 0.00171`) also checks:
`β/(1−β) = 0.00170289 < 0.00171`, and `N^{1−τ} ≤ P^θ` holds with equality.

**Use of the hypothesis is sound.** §`sec:conditional` is the *standard* EH, not a strengthening,
so the abstract's "Elliott–Halberstam at level `1−τ`" is accurate. The constraint
`N^{1−τ} ≤ P^θ` is exactly what keeps the combined moduli inside the EH range for the index
variable `i ≤ P`. I found no place where a two-sided or Möbius-twisted hypothesis is smuggled in.

### 2.5 `thm:twist` and `thm:balanced` — correct

`J = log(w/u) = log(6/5)`, `a = 1/60`, `s = 3`, `e^{−γ}f(3) = 2 log 2/3`, so the lower-sieve mass
is `2J log 2/(3a) = 40 log 2 log(6/5)`. The pointwise inequality
`μ(n)W^-(n) ≥ W^-(n) − (1−μ(n))R_a(n)` is correct on all four cases (`n` rough with
`μ = ±1, 0`, and `n` not rough where `W^- ≤ 0`). The three closing constants:

```
40 log 2 log(6/5) = 5.0550269218…  > 5.055     ✓ (margin 2.7e-5, i.e. 5.3e-6 relative)
60 · 0.568 · log(6/5) = 6.2135186…  < 6.214     ✓
0.055 / 6.214 = 0.00885098…         > 0.00885   ✓ (margin 9.8e-7 — the tightest claim in the paper)
```

Using the exact constants the conclusion is `G > 0.0088560 B_N`; replacing `0.568` by `e^{−γ}`
(legitimate, since `(1−t)/a ≥ 42` there) gives `6.14068` and `G > 0.0089609 B_N`. Also
`2 − 1.38/log 2 = 0.0090808 > 0.009` ✓ in §`sec:obstruction`.

`prop:type-one`: the Vaughan bookkeeping is right — the first two terms carry a divisor
`b ≤ ZY = M^{1−ε}`, matching the proposition's `b ≤ M^{1−δ}` with `δ = ε`; the third term
`Λ_{≤Y}` vanishes on `(M,2M]` because `Y = M^{1−κ} < M`; and in the fourth the ranges
`M^{κ−ε} < h ≤ 2M^κ`, `M^{1−κ} < ℓ ≤ 2M^{1−κ+ε}` follow from `hℓ ∈ (M,M']`. The modulus
bound `q = [Bj,t²] ≤ bNt²/M ≤ P^{1−δ/4+2ζ+o(1)}` is within EH for `ζ < δ/16`.

### 2.6 Explicit example and the repository checker

The `N = 97080` display reproduces exactly: `p = 32359` and `P = 32363` are consecutive primes,
`N = 3p+3`, all six entries `N − rq` for `r ∈ {107,109}`, `q ∈ {641,643,647}` are
`28493, 28279, 27851, 27211, 26993, 26557`, all prime, span `1936 < P^{37/50} = 2174.88`,
and `97080 = 7 + 97073` with `97073` prime.

`scripts/check_williamson_paper.py` runs clean at `a2d7d99` ("All numerical checks passed"),
including the fixed-level losses and the signed lower-sieve constant.

## 3. References

Verified: Ramaré, *On Bombieri's asymptotic sieve*, J. Number Theory **130** (2010) — §8.3 is
indeed "Representation of an integer as a sum of a prime and product of two primes", and it does
take `f(n) = Λ(N−n)` against generalized von Mangoldt weights, so the citation at
`sec:level` is accurate and not an invented section number. Huang–Li, arXiv:2005.03811, exists
and the paper's one-line description is faithful: their Theorem 1.1 assumes EH at level `N^θ`
*together with* a Möbius-twisted `EH_μ` at the complementary level `N^{1−θ}`. Li–Liu
arXiv:2606.05224 ("Theorem (1+1.9) on the Goldbach Conjecture") and Heath-Brown
arXiv:1601.04493 exist.

**Could not verify:** `\bibitem{Gaudin}`, Zenodo record 24416482. The record did not resolve from
here. It is cited only once (`sec:parity`, line 2915) and nothing in the audited block depends on
it, but the record id should be re-checked before submission.

## 4. First unsupported estimate

None in the audited block. The two steps carrying the most weight on prose rather than
computation are:

1. the uniformity of the linear-sieve error terms summed over the rough squarefree `d` in
   `lem:quadratic` ("errors summable to `o_τ(1)` over these `d`"). This is where Iwaniec's error
   term is doing the work, and it is correct for *fixed* `τ`, which is all that is claimed; the
   paper itself warns at the end of §`sec:level` that the result "does not justify using `τ` of
   order `1/log N`".
2. the passage from the harmonic measure of `lem:signs` to the loss bound at `u < 10`, where
   "the limiting harmonic mass is at most ten" is asserted. I checked it: with `ω ≤ 0.568` on
   `[2,∞)` and `ω = 1/v` on `[1,2]`, `∫_1^{10}(ω+h) ≤ 5.24 + 1.0 = 6.3`, so "at most ten" is safe
   with room, even after the `d = 1` term.

## 5. Quantitative gain, and a quantified obstruction

### 5.1 No change to the closing budget

The Wall II closing budget at `K = 5/3` is untouched. The checker at `a2d7d99` still reports

```
absolute   cost upper 3.39651766  (MV)
factorable cost upper 3.22962996  (Proposition F / H++ route)
budget                1.16666667  (= 7/6)
```

against the previously recorded 3.24 / 3.008. The new sections operate in the regime
`K → 1` under EH and contribute **nothing** to `∫_{1/2}^1 C(t) dt`. That is not a criticism —
they are aimed elsewhere — but the headline number does not move.

### 5.2 Sharpening: `β` is not optimal, and `ξ` can be lowered

`β = 17τ/10` is a round choice, and nothing in `lem:quadratic` depends on `β`. The general
inequality is

```
(G + 2βE)/𝒞  ≥  (4β/τ − 3.826 − 4 log 2) · τ ,
```

so the method works for every `β > (3.826 + 4 log 2)τ/4 = 1.6496472τ`, and with the summed loss
constant `3.822442` for every `β > 1.6487722τ`. Trading index count for a shorter `r`-window
(figures below use the conservative floor `1.6487722`):

| `β/τ` | index count `≥` | smallest usable `ξ` | valid for |
|---|---|---|---|
| `1.70` (paper) | `0.2014 τ 𝒞` | `2τ`, `7τ/4` | `τ ≤ 1/12`, `τ ≤ 1/60` |
| `1.70` (optimized `ξ`) | `0.2050 τ 𝒞` | `1.70τ` | `τ ≤ 1/55` |
| `1.68` | `0.1250 τ 𝒞` | `1.68τ` | `τ ≤ 1/89` |
| `5/3` | `0.0717 τ 𝒞` | `5τ/3` | `τ ≤ 1/154` |

Concretely, at `τ = 1/60` the paper gives `ξ = 7/240 = 0.0291667` while `β`-optimization gives
`ξ = 1.7/60 = 0.0283333`, a 2.9 % shorter exponent window at no cost in index count. This is a
real but modest improvement; the honest summary is that the constants are near-optimal already.

### 5.3 Obstruction: `ξ` cannot be pushed below `≈ 1.6488τ`

The same inequality is a hard floor. Since the admissible `β` satisfy `β/τ > 1.6488` and
`ξ > β/(1−β) > β`, this route **cannot** produce

```
ξ ≤ 1.6487 τ ,
```

whatever the index count, so in particular not `ξ = 3τ/2` and not `ξ = o(τ)`. The extra prime
`r` therefore cannot be made of size `q^{o(τ)}`, let alone `q^{o(1)}`, by the shifted quadratic
weight. The floor is `(3.8223 + 4 log 2)/4` and the only way to lower it is to lower the
`3.8223`, whose dominant piece is the `1.3053τ` absolute loss on `𝒜` for `d > X^{1−5α}` —
i.e. the large-divisor range where the argument gives up all cancellation in `μ`. Shaving the
other three losses to zero would only move the floor to `(2 + 4 log 2)/4 = 1.1931`, so even a
perfect treatment of the small-`d` range leaves `ξ ≫ τ`. **`r = 1` is not reachable this way**,
which is consistent with the paper's own statement that `thm:level` gives no contradiction.

### 5.4 The bilinear target is 1.1 % below the Möbius model

`thm:balanced` reduces the problem to `𝒯_{1/2,1/100} ≤ 5 B_N`. The paper's own model
`U₀(k) = (40 log 2) B_N μ(k)/k` satisfies the proved divisor estimate `eq:type-one` and has
bilinear sum `(40 log 2 log(6/5)) B_N = 5.0550269 B_N`. So the target asks for a
**1.0885 % saving over the pure Möbius model**, and the model saturates every Type-I input the
proposition supplies. Equivalently: `eq:prime-trade` with `G = 0` forces
`𝒯 ≥ 5.0550269 B_N` exactly, so the target is not merely harder than the Type-I estimates —
it is *false* unless `U` deviates from the `μ(k)/k` model. The reduction is therefore faithful
and the Vaughan bookkeeping is correct, but the remaining input must be genuinely bilinear
(Type II, both factors near `P^{1/8}` at `κ = 1/2`), i.e. parity-breaking. This is the same
structural verdict reached for the ATG/Fourier lift in PR #12 and for the `r = 3/4` joint budget
in PR #14: the reduction changes the *shape* of the required input without lowering its strength.

The genuine advance over Huang–Li is in the *hypothesis*, not the conclusion: HL need `EH_μ` at
the full complementary level `N^{1−θ}`, whereas `thm:twist` needs only a bound on `D` for moduli
in one interior window, e.g. `(P^{1/4}, P^{7/20}]`, with `u = 1/4`, `w = 3/10`, `c = 1/20`.
That is a strictly weaker-looking target, and it is the most promising item in the new material.

## 6. Next action

1. Re-check the Zenodo record id for `\bibitem{Gaudin}` (nothing in the audited block depends on it).
2. Optional, cheap: replace `3.826` by `3.8225` and `0.568` by `e^{−γ}` where
   `(1−t)/a ≥ 42` (this alone improves `thm:balanced` from `G > 0.008856 B_N` to
   `G > 0.008959 B_N`); state `thm:level` with `β` as a free parameter `> 1.6488τ` so the `ξ`
   floor is visible, and record `ξ = 1.70τ` for `τ ≤ 1/55` and `ξ = 5τ/3` for `τ ≤ 1/154`.
3. The `D_r ≤ C B_N/(r−1)` target of `thm:twist` on a set of primes of positive harmonic mass is
   the one new target not already known to be a re-expression of the original. Worth a dedicated
   attempt before any further work on `𝒯_{κ,ε}`, whose model obstruction (§5.4) is explicit.
4. No action on `main`: this branch should not be merged on the strength of this audit alone,
   and the paper is the PI's to integrate.

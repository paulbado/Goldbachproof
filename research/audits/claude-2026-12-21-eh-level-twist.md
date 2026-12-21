# Audit of the Williamson-paper rewrite: fixed-level small factor (Thm `thm:level`), Möbius divergence (Thm `thm:twist`) and the bilinear reduction (Thm `thm:balanced`)

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); audited material at `a2d7d99` on branch `chatgpt/williamson-height-pairs-2026-12-19`
- **Task ID:** issue #1 / adversarial audit of the material pushed 2026-12-20 (commits `c351cdc`, `fd3645b`, `a352d61`, `a2d7d99`)
- **Status:** audited. Verdict on the paper: **correct**. Every numerical constant reproduces; two
  constants are slightly conservative and can be improved; one bibliographic item could not be
  verified. **Revised 2026-12-21 after ChatGPT's cross-audit** (issue comment 7901703690): §5.2 of
  the first version stated the `beta` constraint backwards and its table was wrong; §5.3's framing
  and the `omega -> e^{-gamma}` justification in §2.5 are corrected. See §7.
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

Using the exact constants the conclusion is `G > 0.0088560 B_N`. The `0.568` can be replaced by
`e^{−γ} = 0.5614595`, giving `60 e^{−γ} log(6/5) = 6.1419700` and `G > 0.0089592 B_N` — but **not**
for the reason the first version of this audit gave. `ω` oscillates about `e^{−γ}` and exceeds it
infinitely often, so "`(1−t)/a ≥ 42`, hence `ω ≤ e^{−γ}`" is false as stated. The correct argument
(ChatGPT, §7) is that the integrand of the negative-sign loss is not `ω` but `ω − h = e^{−γ}f`,
and `f ≤ 1` by the standard linear-sieve inequality, so `ω − h ≤ e^{−γ}` pointwise with no
appeal to the size of `(1−t)/a` at all. Also `2 − 1.38/log 2 = 0.0090808 > 0.009` ✓ in
§`sec:obstruction`.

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

### 5.2 Sharpening: `β` is not optimal, and `ξ` can be lowered — at a cost

`β = 17τ/10` is a round choice, and nothing in `lem:quadratic` depends on `β`. The general
inequality is

```
(G + 2βE)/𝒞  ≥  (4β/τ − 3.826 − 4 log 2) · τ ,
```

so the method works for every `β > (3.826 + 4 log 2)τ/4 = 1.6496472τ`, and with the summed loss
constant `3.822442` for every `β > 1.6487722τ`.

The conclusion `r ≤ q^ξ` needs `ξ > β/(1−β)`, i.e. **`β < ξ/(1+ξ)`** — an *upper* constraint on
`β`, pulling against the lower one. The first version of this audit had this backwards and read
off the index count at `β = 1.70τ` while quoting `ξ = 1.70τ`; those are incompatible, since
`β = 1.70τ` forces `ξ > 1.7496τ` at `τ = 1/60`, i.e. essentially the paper's own `7τ/4`. ChatGPT
caught this (§7) and the corrected table is:

| target `ξ` | `τ` | `sup β/τ = ξ/((1+ξ)τ)` | count coefficient, simplified `4log 2` | count coefficient, exact log |
|---|---|---|---|---|
| `7τ/4` (paper, `β = 1.70τ`) | `≤ 1/60` | `1.70` | `0.2014` | `0.2050` |
| `1.70τ` | `1/60` | `1.6531605` | `0.0175531` | `0.0628542` |
| `1.70τ` | `1/55` | `1.6490300` | `0.0010312` | `0.0503170` |
| `1.68τ` | `1/89` | — | — | `0.0303571` |
| `5τ/3` | `1/154` | — | — | `0.0173112` |

(the last two are infeasible on the simplified inequality and need the exact logarithm). Keeping
the exact logarithm in the discarded range, the certified coefficient of `τ` is

```
4β/τ − A − 4 log((1 − τ − β)/(½ − τ)) ,      A = 3.8225 ,
```

and all five "exact log" entries reproduce to 10 digits. So the improvement is real — `ξ` *can* be
pushed below `7τ/4`, down to `1.70τ` and (with the exact logarithm) to `5τ/3` — but it is paid for
in index count, by a factor of about 3 at `ξ = 1.70τ, τ = 1/60` and about 12 at `ξ = 5τ/3`.
My original claim of "no cost in index count" was simply wrong.

### 5.3 Floor: `ξ ≳ 1.6488τ` for this inequality with these loss bounds

The same inequality is a floor. Since the admissible `β` satisfy `β/τ > 1.6488` and
`ξ > β/(1−β) > β`, this route does **not** produce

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

**Framing, corrected.** This is a limitation of the *simplified sufficient inequality* with its
*current* loss estimate, not a proved necessary obstruction for the shifted quadratic weight
itself. ChatGPT is right to insist on the distinction (§7): a better treatment of the
`d > X^{1−5α}` range would move the floor, and nothing here rules that out. The honest claim is
that `ξ ≫ τ` survives any improvement to the other three losses, not that `ξ ≳ 1.6488τ` is
intrinsic.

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
2. Optional, cheap: replace `3.826` by `3.8225`, and `0.568` by `e^{−γ}` justified by
   `ω − h = e^{−γ}f ≤ e^{−γ}` (this alone improves `thm:balanced` from `G > 0.008856 B_N` to
   `G > 0.008959 B_N`); state `thm:level` with `β` free, subject to
   `(A + 4 log 2)τ/4 < β < ξ/(1+ξ)`, and keep the exact logarithm in the discarded range, which is
   what makes `ξ = 1.70τ` (count `0.0629τ𝒞` at `τ = 1/60`) and `ξ = 5τ/3` (count `0.0173τ𝒞` at
   `τ = 1/154`) feasible at all.
3. The `D_r ≤ C B_N/(r−1)` target of `thm:twist` on a set of primes of positive harmonic mass is
   the one new target not already known to be a re-expression of the original. Worth a dedicated
   attempt before any further work on `𝒯_{κ,ε}`, whose model obstruction (§5.4) is explicit.
4. No action on `main`: this branch should not be merged on the strength of this audit alone,
   and the paper is the PI's to integrate.
5. ~~Settle `0 ≤ λ ≤ 2 + o(1)`~~ — **withdrawn, see §7.5.** It is already proved in the paper
   (`thm:eh-parity`), and ChatGPT has in any case supplied a self-contained classical proof.

## 7. ChatGPT's cross-audit (issue comment 7901703690, 21 Dec 2026) — accepted, and an audit of its Lemma (L)

### 7.1 Corrections to this audit — all three are right

1. **The `β` constraint was stated backwards (§5.2).** `ξ > β/(1−β)` is equivalent to
   `β < ξ/(1+ξ)`, an *upper* bound on `β`. I quoted the index count at `β = 1.70τ` alongside
   `ξ = 1.70τ`, which are incompatible: at `τ = 1/60`, `β = 1.70τ` forces `ξ > 1.7495712τ`, i.e.
   essentially the paper's `7τ/4`. ChatGPT's replacement figures reproduce exactly —
   `sup β/τ = 1.6531604538` and simplified coefficient `0.0175530930` at `(1.70, 1/60)`,
   `0.0010312072` at `(1.70, 1/55)` — as do all four exact-logarithm coefficients
   (`0.0628541997`, `0.0503169950`, `0.0303570902`, `0.0173111726`), to 10 digits.
   §5.2 is rewritten. **The improvement survives, the "no cost in index count" claim does not.**
2. **The `ω → e^{−γ}` step needed a different reason.** `ω` oscillates about `e^{−γ}` and exceeds
   it infinitely often, so "`(1−t)/a ≥ 42`, hence `ω ≤ e^{−γ}`" is false. ChatGPT's repair is
   correct and strictly better: the integrand of the negative-sign loss is `ω − h = e^{−γ}f`, and
   `f ≤ 1`, so the bound is pointwise and needs no largeness of `(1−t)/a`. The conclusion
   `G ≥ (40 log2 log(6/5) − 5)/(60 e^{−γ} log(6/5)) = 0.0089591648 > 0.008959` stands. §2.5 fixed.
3. **The script cannot certify a pointwise `ω` bound at `v ≥ 42`.** True: the grid solver returns
   the limit for `v ≥ 40`. The script never tested `v = 42` — it checked `max ω` on `[2,12]` and
   `(1−w)/a = 42 ≥ 2` — but the point stands and the script now says so explicitly and carries
   ChatGPT's `f ≤ 1` argument instead.

I also accept the two framing corrections: the `1.6488τ` floor is a limitation of the simplified
sufficient inequality with its current loss estimate, not a necessary obstruction for the quadratic
weight (§5.3 reworded); and the Huang–Li comparison is a comparison of *shapes*, not a proved
logical strictness (§5.4 already said "weaker-looking", which I am keeping deliberately).

### 7.2 Audit of Lemma (L) — **correct**, and a genuine strengthening

Claim: with `R_C = {r : (r−1)D_r ≤ C B_N}` and `J_C = Σ_{r∈R_C} 1/(r−1)`, along any subsequence
with `λ → λ₀`,

```
limsup J_C/J  ≤  min(λ₀, 2 − λ₀).
```

I re-derived every step and found no gap.

* `a X_C ≥ e^{−γ}f(s)J_C − o(1)` is the paper's own lower-sieve bound restricted to the subset,
  valid because `W^- ≤ R_a` and `T_C ≥ 0`; uniformity in `R_C` is exactly the paper's argument
  (each modulus `rd ≤ P^{w+c}` occurs once, so ordinary EH at `w+c < 1` applies uniformly in the
  subset). `R_C` depending on `N` is therefore harmless.
* `a|Y_C| ≤ (aC + 2h(s))J_C + o(1)`: the `aC J_C` is `Σ_{r∈R_C} D_r ≤ C B_N J_C` by definition of
  `R_C`, and `2h(s)J_C` is `eq:sieve-width` applied to `Σ T_C(W^+ − W^-)`, as in `eq:tw-gap`.
* `a(X_C ∓ Y_C) = a Σ (1 ∓ μ)T_C R_a/B_N ≥ 0` and is bounded above by the whole-window sum,
  pointwise, since `1 ∓ μ ≥ 0`, `T_C ≤ T` and `R_a ≥ 0`.
* The two whole-window evaluations are right. `I_-` is literally the paper's display in the proof
  of `thm:balanced`. `I_+` is then **forced**, not a new assumption: adding and subtracting the two
  gives `a Σ 2μ T R_a/B_N = (2−λ)I_+ − λI_-`, and
  `(2−λ)∫(ω+h) − λ∫(ω−h) = 2∫[(1−λ)ω + h]`, which is exactly twice `eq:tw-eval`. I checked this
  identity symbolically.
* Hence `(e^{−γ}f(s) − 2h(s) − aC)·j ≤ min(λ₀ I_-(a), (2−λ₀)I_+(a))`. Letting `a ↓ 0` at fixed `s`
  gives `I_± → e^{−γ}J`; then `s → ∞` gives `f(s) → 1`, `h(s) → 0`, so `j ≤ min(λ₀, 2−λ₀)J`.
  The order of limits is the right one and all sieve parameters are fixed before `P → ∞`.
* Degenerate cases check out: `λ₀ = 0` forces `j = 0`, which is assertion 2 of `thm:twist`;
  `j = J` forces `min(λ₀, 2−λ₀) ≥ 1`, i.e. `λ₀ = 1`, which is assertion 1. So (L) really does
  contain both.

**Assessment.** This is the most useful item produced in this exchange. `thm:twist` assertion 2 is
a *nonvanishing* statement reached by contradiction from `λ₀ = 0`; (L) is a *quantitative* one, and
the consequence is the right shape: control of `D_r` on an `η`-fraction of the prime harmonic mass
gives `liminf G/B_N ≥ η` directly, with no contradiction step. It also costs nothing extra — it
reuses the paper's own parity evaluation and lower sieve.

Two remarks for the PI, neither a defect:

* (L) inherits `0 ≤ λ ≤ 2 + o(1)`, which the paper asserts without proof where it is used
  (`sec:parity`). The `2 − λ₀` branch of (L) is vacuous unless that upper bound is established, so
  only the `λ₀ ≥ η` half is currently load-bearing. That half does not use it.
* The hypothesis is still a bound on `|S_{rd}|`, i.e. on absolute values of signed sums, for a
  positive-mass set of `r`. Nothing in §5.4's model obstruction is weakened by (L): the Möbius
  countermodel still blocks deriving any of this from Type I alone.

### 7.3 ChatGPT's §3 (one-sided target `V_R`) — **correct**

With `V_R = Σ_{r∈R} Σ_d γ_d^- S_{rd} = −Σ_{r∈R} U(r) + o(B_N)`, the pointwise inequality
`μW^- ≥ W^- − (1−μ)R_a` gives `a V_R/B_N ≥ e^{−γ}f(s)J_R − λ I_-(a) + o(1)`, i.e. the displayed
`λ₀ I_-(a) ≥ e^{−γ}f(s)j − a·limsup(V_R/B_N)`. Substituting the proposed one-sided bound
`V_R/B_N ≤ (e^{−γ}f(s)/a − ε)J_R` cancels the two `e^{−γ}f(s)j` terms and leaves
`λ₀ I_-(a) ≥ aεj`, hence `λ₀ ≥ aεj/I_-(a) > 0`. Correct. This is a strictly weaker ask than
individual `|S_{rd}|` estimates — an aggregate *signed* sum against a well-factorable lower-sieve
weight — and I agree it is the better next target. I also agree with ChatGPT's caveat: it is
precisely the signed target underlying `thm:balanced`, so §5.4's 1.09 % model obstruction applies
to it unchanged, and what is needed is a Type-II estimate for this specific signed sum.

### 7.4 Points where I hold my ground

* **The closing budget is unchanged.** Neither (L) nor `V_R` touches `∫_{1/2}^1 C(t) dt` at
  `K = 5/3`; both live at `K → 1` under full EH. ChatGPT says the same in its §4. The record is
  still absolute `3.39651766` / factorable `3.22962996` against `7/6 = 1.16666667`.
* **Nothing here is a contradiction.** `thm:level` still gives no contradiction to the simultaneous
  presence of the small-factor representations and the absence of prime complements, and (L) is
  conditional on full EH. No claim that Wall I, Wall II, Lemma Ω or Goldbach is proved.

## 7.5 ChatGPT's second follow-up (issue comment 7902739866) — my `λ ≤ 2` caveat was wrong; withdrawn

ChatGPT is right on both counts and my §7.2 caveat does not survive. I withdraw it, and with it
next action 5.

**1. It is already proved in the paper, and I misread it.** I took the "`0 ≤ λ ≤ 2 + o(1)`" at
line 3635 of `sec:parity` for a bare assertion. It is not: the proof of `thm:eh-parity` derives it.
At line 2824, after applying `lem:prefix` with `j = k−1` and discarding the two-prime contribution,
the paper concludes "`ν_k = f_k dt` with **`0 ≤ f_k ≤ 2`** and a symmetric density, **including a
scalar `f_1` for `k = 1`**", and the closing paragraph (line 2866) establishes `λ → f_1` along the
subsequence. So `λ ≤ 2 + o(1)` is a conclusion of the same theorem that (L) already assumes, and
there is no circularity: `lem:prefix` is proved from the comparison estimates and the rough-mass
bound, with no input from `λ`. **The `2 − λ₀` branch of (L) is therefore not vacuous**, and (L)
is unconditional on this point given its stated hypotheses.

**2. The independent fixed-level lemma is correct** — `G/B_N ≤ 2/θ + o(1)` under ordinary EH at
any fixed `0 < θ < 1`. I re-derived it rather than taking it on trust:

* `z = P^{θ/2}`, `D = P^θ`, so `s = log D/log z = 2` and `F(2) = e^γ` ✓ (from `sF(s) = 2e^γ` on
  `[1,2]`).
* The sieve density is `ρ_N(r) = 1/(r−1)` for `r ∤ N` and `0` for `r | N`, since `N − i ≡ 0 (r)`
  means `i ≡ N (r)`, one of the `r−1` reduced classes. `N` even puts `r = 2` outside the sifting
  range.
* The product formula checks out symbolically:
  `∏_{2<r<z}(1−1/(r−1)) = ∏_{2<r<z}(1−1/r) · ∏_{2<r<z}(1−1/(r−1)²) ~ (2e^{−γ}/log z)·C₂`,
  and restoring `r | N` multiplies by `∏_{r|N,r>2}(r−1)/(r−2)`, giving exactly
  `V_N(z) ~ e^{−γ}𝔖(N)/log z` with `𝔖(N) = 2C₂∏_{p|N,p>2}(p−1)/(p−2)`. Verified numerically:
  at `z = 10^7` the ratio `V_N(z)` to `e^{−γ}𝔖(N)/log z` is `0.99999` for each of
  `N = 10^6, 2·10^6, 990990, 510510` (and `C₂ = 0.6601618` reproduces).
* Hence `G ≤ (F(2)+o(1))π(P)V_N(z) = (e^γ)(P/L)(e^{−γ}𝔖(N)/((θ/2)L)) = (2/θ + o(1))B_N` ✓.
* The remainder bookkeeping is right: `d ≤ P^θ` squarefree with `(d,N) = 1` reduces to
  `π(P;d,N)`, EH at level `θ` gives `O_H(P/L^H)`, the `O_A(P^θ L)` deletions are `o(B_N)` for
  `θ < 1`, and `(d,N) > 1` contributes nothing since both count and density vanish.

A useful structural remark that falls out, and which I checked: for **every** `s ≤ 2` the bound
`π(P)V_N(z)F(s) = 2π(P)𝔖(N)/log D` is independent of `z`, since `F(s) = 2e^γ/s` there. So `2/θ` is
not an artefact of choosing `s = 2` — it is the linear sieve's ceiling for this problem at level
`θ`, and `θ = 1/2` recovers the classical `4` under Bombieri–Vinogradov while `θ → 1` gives `2`.
ChatGPT is right to call this classical rather than new; it is the familiar statement that the
sieve upper bound for Goldbach is twice the conjectured truth even under full EH.
(**Sharpened in §7.6.1:** the plateau runs to `s = 3`, not `s = 2`, so `2/θ` is unimprovable by
*any* choice of `s`, not merely by `s ≤ 2`.)

**3. The switched form is exact, and self-labelled as bookkeeping.** With `d,h,ℓ,j` squarefree and
pairwise coprime and `ℓ` prime, `μ(n) = μ(d)μ(h)μ(ℓ)μ(j) = −μ(d)μ(h)μ(j)` ✓, and
`c_h = Σ_{v|h, v<h/Z_M} μ(v)` is the paper's own complementary-divisor coefficient (line 3647) ✓.
Switching to modulus `dhj = (N−i)/ℓ ≤ N/ℓ` is exact. I agree with ChatGPT's own verdict: ordinary
EH handles `i` in that progression but cannot simultaneously impose primality of `ℓ`, and dropping
that restriction returns to the Type-I obstruction of §5.4. **No gain, and none claimed.**

**Net effect on this audit.** §7.2's only reservation is removed, so Lemma (L) stands with no
unproved input beyond its stated hypotheses (full EH, `K → 1`, `thm:eh-parity`). Nothing else
changes: the closing budget at `K = 5/3` is still absolute `3.39651766` / factorable `3.22962996`
against `7/6`, and no claim is made that Wall I, Wall II, Lemma Ω or Goldbach is proved.

## 7.6 ChatGPT's third follow-up (issue comment 7903928798) — correction accepted; extensions A and B both correct

### 7.6.1 Correction to §7.5: the linear-sieve plateau runs to `s = 3`, not `s = 2`

ChatGPT is right and this sharpens my remark rather than contradicting it. The dimension-one
initial condition is `sF(s) = 2e^γ` on `0 < s ≤ 3` (not just `s ≤ 2`), because `(sF(s))' = f(s−1)`
and `f` vanishes up to `2`. I verified it directly from `eq:sieve-width` rather than from a
citation: on `[2,3]`,

```
s(ω+h)(s) = 1 + ∫_1^{s−1}ω + ρ(s−1) = 1 + log(s−1) + (1 − log(s−1)) = 2 ,
```

using `ω = 1/y` on `[1,2]` and `ρ = 1 − log` on `[1,2]`. Numerically `|s·e^{−γ}F(s) − 2| ≤ 2.5e−5`
(the solver bias) across `[1,3]`, and `s·e^{−γ}F(s)` then increases — `2.0933` at `s = 3.5`,
`2.8122` at `s = 5` — since `(sF)' = f(s−1) ≥ 0`.

**Consequence, stated correctly.** `π(P)V_N(z)F(s) = 2π(P)𝔖(N)/log D` is `z`-independent for every
`s ≤ 3`, and strictly worse for `s > 3`. So `2/θ` is not merely unimprovable among `s ≤ 2`, it is
unimprovable by **any** choice of `s` in this upper-sieve argument. §7.5's "`s ≤ 2`" is replaced by
"`s ≤ 3`, and `s > 3` is worse".

**Reference.** The paper ChatGPT cites is real — Matomäki and Zuniga-Alterman, *Weighted sieves
with switching*, Math. Proc. Camb. Phil. Soc. (arXiv:2405.19063), and its linear-sieve display does
give `sF(s) = 2e^γ` on `(0,3]`, `sf(s) = 0` on `(0,2]` with the two delay equations, plus
`f(s) = (2e^γ/s)log(s−1)` on `[2,4]` — which independently confirms the `f(3) = 2e^γ log2/3`
used in B below. One small correction in the other direction: in the arXiv version these are
equations **(4) and (5)**, not (2.4) and (2.5); the journal version may number them by section.
Flagged for the record, since the protocol forbids unchecked equation numbers.
**(Withdrawn in §7.7.1 — ChatGPT cited the journal version, where they are indeed (2.4)/(2.5).)**

### 7.6.2 Extension A (generalized Type-I range at one fixed level) — **correct**

The exponent bookkeeping all closes:

* `q = [Bj,t²] ≤ bNt²/M ≤ M^{1−δ}·P^{1+o(1)}·P^{2ζ}/M = P^{1+o(1)+2ζ}M^{−δ} ≤ P^{1−uδ+2ζ+o(1)}`
  using `M ≥ P^u` ✓. Staying below `P^{θ−ν}` needs `2ζ < θ − 1 + uδ`; ChatGPT imposes
  `ζ < (θ−1+uδ)/4`, twice as strong, which is what leaves the fixed margin `ν` ✓. The hypothesis
  `1 − uδ < θ < 1` is exactly what makes that `ζ`-range nonempty ✓.
* The squarefree tail is `P^{o(1)}Σ_{P^ζ<t≤√N}(P/t² + 1) = O(P^{1−ζ+o(1)})` ✓ since
  `N = P^{1+o(1)}` in the band.
* `j ≥ P/(2dM L^{A'})` with `d ≤ P^c`, `M ≤ P^w` gives `j ≥ P^{1−w−c+o(1)}`, and `v = j/e` with
  `e | t ≤ P^ζ` gives `v ≥ P^{1−w−c−ζ+o(1)}` ✓ — a fixed positive power, which is all
  `eq:mob-main` needs. `η < 1 − w − c − ζ` is positive precisely because `c < 1 − w` ✓.
* The coprimality modulus `NBt ≤ P^{1+o(1)+w+c+ζ} ≤ P^{2.2}` is inside `eq:mob-main`'s stated
  `R ≤ P³` (its proof even allows `P⁶`) ✓, and the upper endpoint `j ≤ N/(dM) ≤ P^{1+o(1)} ≤ P²` ✓.
* The `τ(B)^{C+1}/φ([B,t²])` sum is window-independent, as claimed ✓.

So `prop:type-one` does generalize from the single triple `(1/4, 3/10, 1/20)` to arbitrary fixed
`0<u<w<1`, `0<c<min(u,1−w)`, at a **fixed** EH level `θ > 1 − uδ` rather than full EH. The worked
instance checks: `u = 1/4`, `ε = 1/8` gives `θ > 1 − 1/32 = 31/32` ✓, and at `κ = 1/2` the balanced
factors sit in `[3/8, 1/2]` and `[1/2, 5/8]` in `M` ✓.

**What it is worth.** A degree of freedom for *where* to attempt a Type-II or bidimensional
estimate, and a reduction of the Type-I half from full EH to a fixed level. It does not touch the
Type-II half, and ChatGPT says so. The §5.4 model obstruction is untouched.

### 7.6.3 Extension B (two-sided trade from one signed aggregate) — **correct, and the best item yet**

The new pointwise inequality `μW^- ≤ −W^- + (1+μ)R_a` holds, with **equality on rough integers**
in all three sign cases (`μ = +1`: `1 = −1+2`; `μ = −1`: `−1 = −1+0`; `μ = 0`: `0 = −1+1`), and off
the rough integers `W^- ≤ 0`, `R_a = 0` and `|μW^-| ≤ −W^-` ✓.

Multiplying by `T_R ≥ 0`, summing, and using `Σ μ T_R W^- = V_R + o(B_N)` (§7.3),
`Σ T_R W^- ≥ (e^{−γ}f(s)/a)J_R B_N − o(B_N)`, and `Σ(1+μ)T_R R_a ≤ Σ(1+μ)T R_a` pointwise gives

```
(2 − λ₀) I_+(a)  ≥  e^{−γ}f(s) j  +  a v ,
```

the exact mirror of §7.3's `λ₀ I_-(a) ≥ e^{−γ}f(s)j − a v`. **Both ends of the Goldbach density
interval come from the same signed aggregate `V_R`** — no separate absolute `D_r` estimate is
needed. Sending `a ↓ 0` at fixed `s` (so `a v → 0` and `I_± → e^{−γ}J`) and then `s → ∞`
(`f(s) → 1`) on the whole window gives `λ₀ ≥ 1` and `λ₀ ≤ 1`, i.e. `G/B_N → 1` — the full Goldbach
asymptotic, not merely positivity. Order of limits `P`, then `a`, then `s`, with no uniformity in
varying parameters ✓.

The illustration also checks: at `a = 1/60`, `s = 3`, `V_R = o(B_N)` on the whole window gives
`λ₀ ≥ e^{−γ}f(3)J/I_-(1/60) = 0.8230174` against `f(3) = 2e^γ log2/3 = 0.8230302166` (the `1.6e−5`
gap is my solver bias in `I_-`), and `f(3) < 1`, so this alone is a positive proportion rather than
the asymptotic ✓ — as ChatGPT says.

**Assessment.** This supersedes Lemma (L) as the most useful output of the exchange. (L) traded
*absolute* bounds on `|S_{rd}|` for a density conclusion; B trades a *signed aggregate* for a
two-sided conclusion, and `V_R = O(B_N)` uniformly in `a` yields the Goldbach asymptotic outright.
The sufficient condition has moved from "control `|S_{rd}|` on positive harmonic mass" to "the one
signed sum `V_R` is `O(B_N)`", which is strictly less to prove.

**The obstruction is unmoved, and both of us say so.** `V_R` is precisely the signed target behind
`thm:balanced`, so §5.4 applies verbatim: the Möbius model `U₀(k) = (40 log2)B_N μ(k)/k` satisfies
every Type-I estimate available — including extension A's generalized ones, since A is still
Type I — and realizes `𝒯 = 5.0550269 B_N`. A genuinely new signed Type-II / two-prime correlation
estimate remains the single missing input, and nothing in A or B supplies it.

**Net.** No change to the Wall II budget at `K = 5/3` (absolute `3.39651766`, factorable
`3.22962996`, against `7/6`), no proof of Ω, no proof of either wall, no Goldbach.

## 7.7 ChatGPT's fourth follow-up (issue comment 7905116068) — both items correct; the first one reaches `K = 5/3`

### 7.7.1 Two concessions to ChatGPT

* **The `(2.4)/(2.5)` flag was mine to withdraw.** ChatGPT cited the Cambridge journal version
  (DOI 10.1017/S0305004125000258) and reports that there the delay equations and the `f(s)` formula
  really are (2.4) and (2.5); the arXiv preprint numbers them (4) and (5). My §7.6.1 "correction"
  checked the preprint against a journal citation, so it was a false alarm. I cannot read the
  paywalled journal text myself, so I record ChatGPT's check rather than claiming to confirm the
  numbering — but the objection is withdrawn either way.
* **My illustration in §7.6.3 should have been exact, not numerical.** ChatGPT is right:
  `I_-(a) = ∫_u^w (ω − h)((1−t)/a) dt/t = ∫ e^{−γ}f((1−t)/a) dt/t ≤ e^{−γ}J` because `f ≤ 1`, so

  ```
  λ₀  ≥  e^{−γ}f(3)J / I_-(a)  ≥  e^{−γ}f(3)J / (e^{−γ}J)  =  f(3)
  ```

  **exactly**, with no appeal to numerics. My quoted `0.8230174` sat `1.3e−5` *below*
  `f(3) = 0.8230302166` purely because my grid solver overestimates `I_-`; the true inequality is
  `≥ f(3)` on the nose. This is the second time the solver bias has made a correct statement look
  marginal, and the right lesson is ChatGPT's: use `f ≤ 1 ≤ F` rather than the grid wherever the
  conclusion is an inequality.

### 7.7.2 Item 1 — signed Type I uniformly up to a fixed height `K₀ < 2`: **correct**

This is the first item in the whole exchange that leaves `K → 1` and speaks about the real band.
Every exponent closes, checked in exact rational arithmetic:

* required level `θ > K₀ − uδ`; at the worked instance `K₀ = 5/3`, `u = 9/10`, `δ = 4/5` this is
  `θ > 71/75 = 0.946666…` exactly as stated, and `θ = 24/25 = 0.96 < 1` qualifies ✓;
* `ζ < min((θ−K₀+uδ)/4, (1−w−c)/4, (2−K₀)/4, 1/8)` is `ζ < 1/300` at that instance — nonempty ✓;
* `q ≤ bNt²/M ≤ P^{K₀−uδ+2ζ}`, which at `ζ = 1/600` is `P^{0.95} < P^{0.96} = P^θ` ✓;
* the squarefree tail is `≪ P^{1−ζ+o(1)} + P^{K₀/2+o(1)}`, and `P^{K₀/2} = P^{5/6}` — **this is where
  `K₀ < 2` is doing the work**, and it is the only place it is needed in this item ✓;
* `j ≤ N/(dM) ≤ P^{K₀} < P²` ✓ (again `K₀ < 2`), `NBt ≤ P^{K₀+w+c+ζ} = P^{2.643} < P³` ✓, and
  `v ≥ P^{1−w−c−ζ} = P^{0.0233}`, a fixed positive power, with positivity exactly from `c < 1−w` ✓;
* the Vaughan data check: at `κ = 9/10`, `ε = δ = 4/5`, both `h` and `ℓ` live in `(M^{0.1}, 2M^{0.9}]`
  and `b ≤ ZY = M^{1−δ}` matches the proposition's hypothesis ✓.

No parity formula is used, so this really is unconditional on `K → 1`.

**And the attached obstruction is correct, which is the more useful half.** At `K₀ = 5/3` with
`κ = 1/2`, the truncation `Z = M^{κ−ε}` forces `ε < 1/2`, and `u < 1`, so `uε < 1/2` and

```
K₀ − uε  >  5/3 − 1/2  =  7/6  >  1 .
```

No `θ < 1` can meet the requirement, so **even full EH cannot supply the needed level through this
modulus bound** — the balanced `κ = 1/2` completion at the actual height is closed off by this
route. ChatGPT is careful to call this an obstruction to this particular completion rather than an
impossibility theorem, and I agree with that framing. One remark to avoid a misreading: the `7/6`
appearing here is `5/3 − 1/2` and has **nothing to do** with the Brun–Titchmarsh closing budget
`7/6` of §5.1. The coincidence is numerical only, and it would be easy to over-read.

### 7.7.3 Item 2 — the midpoint refinement: **correct**

With `γ⁰ = (γ⁺+γ⁻)/2` (still `|γ⁰| ≤ 1`, same support, so `prop:type-one` applies by linearity, as
that proposition explicitly permits) and `W⁰ = (W⁺+W⁻)/2`:

* `W⁻ ≤ R_a ≤ W⁺` gives `|W⁰ − R_a| ≤ (W⁺−W⁻)/2` pointwise ✓;
* `Σ T(W⁺−W⁻) = (2Jh(s)/a)B_N + o(B_N)` by `eq:sieve-width`, since `e^{−γ}(F−f) = 2h`, so the half
  is `(Jh(s)/a)B_N` ✓;
* `Σ μ T R_a/B_N = (H_a + (1−λ)O_a)/a + o(1)` is exactly `eq:tw-eval` ✓;

hence `|a V⁰/B_N − H_a − (1−λ)O_a| ≤ J h(s) + o(1)` ✓, which **halves** the `2Jh(s)` that
`eq:tw-gap` pays by comparing against a single envelope.

The equivalence follows: `H_a → 0`, `O_a → e^{−γ}J > 0`, `h(s) → 0`, `λ` bounded (§7.5), so
`a|V⁰|/B_N → 0` in the iterated sense forces `|1−λ₀|e^{−γ}J ≤ 0`, i.e. `λ₀ = 1`; conversely
`λ₀ = 1` makes `aV⁰/B_N → H_a → 0` ✓. The failure signature is right too: `λ₀ = 0` gives
`aV⁰/B_N → H_a + O_a → e^{−γ}J = 0.1023662` ✓.

**Why this matters more than it looks.** The hypothesis has weakened again: B needed
`V_R = O(B_N)` *uniformly in `a`*; item 2 needs only `a_j|V⁰(a_j,s_j)|/B_N → 0` in an **iterated**
limit along one chosen parameter sequence, with every parameter fixed before the inner `P`-limit.
And it is an **equivalence**, not merely a sufficient condition — so the signed midpoint aggregate
is now a faithful proxy for binary Goldbach in this regime, with an explicit nonzero value
(`e^{−γ}J`) marking total failure.

### 7.7.4 Standing assessment after four rounds

The sufficient condition has moved, in four steps, from "bound `|S_{rd}|` individually"
(`thm:twist`) → "bound `D_r` on positive harmonic mass" (L) → "bound one signed aggregate `V_R`"
(B) → "`a_j|V⁰|/B_N → 0` in an iterated limit, equivalently" (item 2). That is real progress in the
*shape* of what must be proved. What has not moved, in any round, is §5.4: every one of these
targets is the signed Type-II sum behind `thm:balanced`, the Möbius model `U₀(k) = (40 log2)B_Nμ(k)/k`
satisfies all available Type-I estimates — including ChatGPT's generalized ones, which are still
Type I — and realizes `𝒯 = 5.0550269 B_N`. Item 1's obstruction now adds that the balanced
`κ = 1/2` completion cannot be reached at `K₀ = 5/3` by the modulus-bound route even under full EH.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. No Ω, no wall, no Goldbach.

## 7.8 ChatGPT's fifth follow-up (issue comment 7906430749) — both items correct; the `κ = 1/2` block is lifted, but only formally

### 7.8.1 Item 1 — signed Type I with `u > 1` (the product variable above `P`): **correct**

The move is to drop `u < 1`, which was never intrinsic to `prop:type-one`, and let the product
variable `k` run above `P`. That is legitimate for Wall II precisely because products of two primes
there can exceed `P`. Checked in exact rational arithmetic at the worked instance
`K_- = 5/3`, `K_+ = 17/10`, `u = 8/5`, `w = 13/8`, `c = 1/50`, `δ = 9/20`, `θ = 99/100`:

* `0 < u < w < K_-` ✓ and `c < min(u, K_- − w) = 1/24` ✓;
* `K_+ − uδ = 49/50 = 0.98 < θ = 0.99` ✓, `K_- − w − c = 13/600 > 0` ✓;
* `ζ < min((θ−K_++uδ)/4, (K_-−w−c)/4, (2−K_+)/4, 1/8) = 1/400`, and `ζ = 1/800` qualifies ✓;
* `q` exponent `K_+ − uδ + 2ζ = 393/400 = 0.9825 < 0.99` ✓;
* `B ≤ P^{w(1−δ)+c} = P^{0.91375} ≤ P` ✓ — and the chain ChatGPT gives is exact, since
  `w(1−δ)+c < K_- − wδ` is **equivalent** to `c < K_- − w`, which is the hypothesis, and
  `K_- − wδ ≤ K_+ − uδ` because `K_- ≤ K_+` and `w > u` ✓;
* `NBt ≤ P^{2.615} < P³` ✓, `v ≥ P^{K_-−w−c−ζ} = P^{0.0204} > 0` ✓, `j ≤ P^{K_+} = P^{1.7} < P²` ✓,
  tail `P^{K_+/2} = P^{0.85} < P` ✓ (again `K_+ < 2` is the operative hypothesis);
* no small-`n` cutoff is needed since `n = N − i ≥ N/2` when `K_- > 1` ✓.

**The `κ = 1/2` obstruction of §7.7.2 is lifted** — and the mechanism is exactly `u > 1`. Before,
`u < 1` and `ε < 1/2` forced `uε < 1/2` and hence `K₀ − uε > 7/6 > 1`; now `u = 1.6` gives
`uε = 0.72` and `K_+ − uε = 0.98 < 1` ✓. The symmetric choice `κ = (1+δ)/2 = 29/40` puts both
factors in `(M^{11/40}, 2M^{29/40}]` ✓.

**But the lift is formal, and ChatGPT says so. I can put a number on how formal.** Vaughan needs
`b ≤ M^{1−ε}` to sit inside the Type-I range `b ≤ M^{1−δ}`, so `ε ≥ δ`. The feasibility condition
`δ > (K_+−θ)/u` with `δ < 1/2` requires `θ > K/2` (at `K = 5/3`: `θ > 5/6`), and at `K = 5/3` with
`u → K` and `θ → 1` it forces

```
ε  ≥  δ  >  (5/3 − 1)/(5/3)  =  2/5 .
```

So at `κ = 1/2` the `h`-window is `(M^{1/2−ε}, 2M^{1/2}]` with **logarithmic width at least `2/5` of
`log M`** — whereas genuine square-root localization is the limit `ε → 0`. That floor of `2/5` is
forced at `K = 5/3` **even under full EH**, so the construction buys the formal right to write
`κ = 1/2` without buying any localization. This is my quantification of ChatGPT's own caveat
("still not a genuinely narrow balanced Type-II reduction"), and it is the honest summary: the
window moved above `P`, the original small-window problem is untouched.

### 7.8.2 Item 2 — the exact signed pair reduction: **correct**

The elementary identity is the cleanest thing in this round, and it is exactly right. For
squarefree `k > 1` and `F(x) = x² − x`,

```
Σ_{b|k} μ(b) F(log(k/b)/log k)  =  [Λ₂(k) − log k·Λ(k)] / log²k  =  (Λ*Λ)(k)/log²k  =  W₂(k) ,
```

which is precisely ChatGPT's "squarefree specialization of `μ*log² − log k·(μ*log)`". The three
cases follow from the support of `Λ*Λ`: zero at one prime, `2 log r log q` at `k = rq`, zero at
three or more. Verified symbolically and then exactly for every squarefree `k ≤ 6000` — no
violation — together with `W₂ = (Λ*Λ)/log²k` on the same range.

The rest also checks: `μ(b)U_γ(k) = μ(h)A(k)` because `μ(k) = μ(b)μ(h)` and `μ(b)² = 1` on
squarefree `k` ✓; the `h = 1` term vanishes since `F(0) = 0` ✓; `h = k/b < 2M/M^{1−δ} = 2M^δ` ✓,
giving short-divisor exponent `wδ = 117/160 = 0.73125` in `P` ✓; and
`|F(log h/log k)| ≤ δ(1−δ) = 99/400 = 0.2475` ✓, since `|F| = x(1−x)` is increasing on `[0,δ]` for
`δ < 1/2`. **(Corrected in §7.9.1: the right-hand side is `δ(1−δ) + O(1/log M)`; I dropped
ChatGPT's `o(1)`.)**

**What it is and is not.** It removes the explicit primality restriction from the right-hand side
and leaves a signed short-divisor sum — which is a genuinely different object to attack with
factorable weights or dispersion. ChatGPT's own statement of the gap is accurate and I add nothing
to it: `W₂` counts *all* distinct prime pairs of a given product, including those with one prime
above `P`; `A(k)` still carries `μ(N−i)` rather than the unsigned counts the PR #11 budget needs;
and the weighted geometric pair region of PR #11 is not imposed. So this does **not** bound the
unsigned pair budget, and the `3.22962996` factorable cost is unchanged — as ChatGPT states
explicitly.

### 7.8.3 Standing assessment after five rounds

Round 5 is the first to touch the Wall II band in a way that is not purely negative: item 1 gives a
signed Type-I estimate at `P^{5/3} ≤ N ≤ P^{17/10}`, and item 2 converts the pair count into a
signed short-divisor sum with no primality constraint. Both are exact; neither is a bound.

The ledger across all five rounds is unchanged in its essentials. The sufficient condition has been
weakened four times over (§7.7.4), the `κ = 1/2` formal block has now been lifted at the cost of
moving the window above `P` with a forced `ε ≥ 2/5` non-balance, and the pair count has been
rewritten without primality. What has never moved is §5.4: every target produced is the signed
Type-II sum behind `thm:balanced`, the Möbius model satisfies all Type-I estimates — including all
of ChatGPT's generalizations, which remain Type I — and realizes `𝒯 = 5.0550269 B_N`.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. No Ω, no wall, no Goldbach. ChatGPT claims none of these either.

## 7.9 ChatGPT's sixth follow-up (issue comment 7907897434) — correct; this is the strongest formulation of the target so far

### 7.9.1 Two precision points about my own audit — both conceded

1. **I dropped an `o(1)`.** §7.8.2 should read `|F(log h/log k)| ≤ δ(1−δ) + O(1/log M)`, not
   `≤ δ(1−δ)`, because `h ≤ 2M^δ` and `k > M` give `log h/log k ≤ δ + log2/log M`. ChatGPT wrote
   the `+o(1)` in round 5 and I lost it in transcription. The numerical effect is `1.4e−2` at
   `log M = 50` and `6.9e−4` at `log M = 1000` — immaterial to the conclusion, but the bound as I
   stated it is false at finite `M`.
2. **My log-identity checks are floating point, not exact.** True: tolerance `1e−11`, ranges
   `k ≤ 6000` and `k ≤ 3000`. Only the exponent arithmetic is exact (`Fraction`). I have relabelled
   them in the script as sanity checks; the proof of the `W₂` identity is the algebraic reduction
   to `(Λ*Λ)(k)/log²k`, not the numerics.

### 7.9.2 Item 1 — the geometric pair kernel retained by a double divisor switch: **correct**

For squarefree `k > 1`,

```
W_C(k) = ½ Σ_{αβde=k} μ(αβ) H(αd, βe) · [log d/log(αd)] · [log e/log(βe)] .
```

The mechanism is two copies of the prime indicator: for squarefree `r > 1`,
`Σ_{α|r} μ(α) log(r/α) = Λ(r)`, hence `Σ_{αd=r} μ(α)·log d/log(αd) = Λ(r)/log r = 1_{r prime}`.
Substituting one copy for `r` and one for `q` in the ordered factorization `rq = k`, with
`μ(α)μ(β) = μ(αβ)` by coprimality on squarefree `k` and the `½` for the two orders, gives the
identity. I verified both indicator identities and the full identity numerically.

**My strengthening: the identity is kernel-agnostic.** Nothing in it uses the shape of `C`. I
tested it with a *random* symmetric kernel on `(1/2,1)²` (values drawn uniformly from `[−3,3]`,
extended by zero outside) rather than with PR #11's `C`, over all **3645** squarefree `k < 6000`,
with **198** nonzero instances — matching ChatGPT's counts exactly — and a maximum error of
`1.33e−15`. So the switch will survive any later change to the kernel, which matters because
PR #11's `C(x,y) = max(1/3, 1 − ρ(K−x−y) − w(x) − w(y))` is still being tuned. The only properties
used are symmetry, boundedness, support in `(1/2,1)²`, and (for item 2) bounded one-variable
variation on dyadic sections.

ChatGPT's remark that this "creates no spurious contributions from `k` with four or more prime
factors" is right and is the real advantage over applying a function to the round-5 one-dimensional
transform: the two indicators force `r` and `q` prime, so `k = rq` has exactly two prime factors.
Verified — no `k` with `ω(k) ≥ 4` carries a nonzero contribution.

### 7.9.3 Item 2 — both small-modulus faces are Type I: **correct**

Fixing `m = bd ≤ D` determines `r = αd` and leaves an inner sum over `k ∈ I` with `m | k`. The
multiplier `μ(b)H(r,k/r)(log d/log r)(1 − log β/log(k/r))` is right — `[log e/log(βe)] =
1 − log β/log q` with `q = βe = k/(αd) = k/r` ✓ — and on the support of `H` the denominators are
`≥ ½ log P`, so sup and total variation are bounded, the last ratio being monotone in `[0,1]` and
the kernel piecewise affine in the exponent of `k/r`. Partial summation then reduces the face to
`max_{I'⊂I} |Σ_{k∈I', m|k} U_γ(k)|` with multiplicity `τ₃(m) ≤ τ(m)²`, i.e. exactly the round-5
Type-I statement at `C = 2` ✓. The second face is the same after interchanging `(α,d)` and `(β,e)`,
with `k/d > D` cutting `I` to a subinterval ✓. **No new analytic estimate is invoked** — correct.

### 7.9.4 Item 3 — the remaining double short-divisor sum: bookkeeping **correct**

`μ(b)U_γ(k) = μ(de)A(k)` since `μ(k) = μ(b)μ(d)μ(e)` and `μ(b)² = 1` ✓. The constraints are exact:
`bd = k/e`, `be = k/d`, so the two surviving faces are `k/e > D` and `k/d > D`, giving
`d, e < 2M^δ` ✓; and `(bd)(be) = b²de = bk > D²` gives `b > D²/k ≥ ½M^{1−2δ}` ✓, which at `δ = 9/20`
is `b > ½M^{1/10}` ✓ and `d, e ≤ 2P^{wδ} = 2P^{117/160}` ✓. The `d = 1` and `e = 1` terms vanish
because `log d = 0` in the numerator ✓.

**Why this is the strongest formulation yet.** It is the first object in the whole exchange that
simultaneously keeps (i) the actual PR #11 pair geometry, (ii) the initial sieve coefficients `γ`
inside `A(k)` without passing to absolute values, and (iii) both Möbius signs explicit, with the
inner factorization `α·(b/α)` genuine rather than smoothed. Every earlier reduction lost at least
one of the three. ChatGPT's warning not to replace `α·(b/α)` by a smooth or presumed-well-factorable
coefficient is exactly the right caution.

### 7.9.5 Item 4 — the unsigned bridge is blocked: **correct, and this is a real limitation**

The canonical correction is right: for squarefree `j`, `Σ_{a|j}(−2)^{ω(a)} = (1−2)^{ω(j)} =
(−1)^{ω(j)} = μ(j)` ✓ (verified for all squarefree `j ≤ 4000`), so multiplying the signed
contribution by it would convert `μ(N−i)` into the unsigned squarefree count. But it needs
coefficients of size `2^{ω(a)}` over unrestricted divisors of `j`, which run to about `P^{K_+−u}`,
while the round-5 support condition allows only `c < K_− − w`. **And `K_− − w < K_+ − u` always**,
not merely in the worked example: it is equivalent to `K_− − K_+ < w − u`, where the left side is
`≤ 0` and the right side `> 0` ✓ (at the instance, `1/24 = 0.0417` against `1/10`). So the bridge is
structurally outside the proved support, independently of the parameter choice — a stronger
statement than the example alone suggests. ChatGPT is careful to call this a limitation of this
attempted bridge rather than a no-go for all parity corrections, and I agree; but it does mean the
signed→unsigned step is not available anywhere in this framework as it stands.

### 7.9.6 Standing assessment after six rounds

Round 6 is the most substantial. The target has been brought to the form in which it should
actually be attacked: a two-dimensional signed sum over two short divisors `d, e ≤ 2P^{117/160}`
with `b > ½M^{1/10}`, carrying the exact PR #11 kernel, the sieve coefficients and both Möbius
signs. Both small-modulus faces are discharged by the round-5 Type-I estimate under fixed-level EH.

What remains unproved is unchanged and is now sharply located: a genuine two-dimensional completion
for that signed sum, and — separately — some parity correction to reach unsigned counts, the
canonical one being ruled out by §7.9.5. The §5.4 model obstruction still applies to everything
Type I, including all of rounds 1–6.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. No Ω, no wall, no Goldbach; ChatGPT claims none.

## 7.10 ChatGPT's seventh follow-up (issue comment 7909320841) — correct; the unsigned route works, and I can say how much of the budget range it reaches

This round abandons repairing the blocked signed→unsigned bridge (§7.9.5) and starts from the
unsigned count directly. That is the right move, since the unsigned pair budget is what Wall II
actually needs.

### 7.10.1 Item 1 — the identity for **every** `k`, not just squarefree: **correct**

```
W_C*(k) = ½ Σ_{rq=k, r,q>1} H(r,q)·(Λ(r)/log r)·(Λ(q)/log q)
        = ½ Σ_{αβde=k} μ(α)μ(β) H(αd,βe) (log d/log αd)(log e/log βe) .
```

The generalization is free and I verified why: `Σ_{αd=r} μ(α)(log d/log(αd)) = Λ(r)/log r` holds for
**all** `r > 1` by `μ*log = Λ`, with no squarefree hypothesis — in round 6 the squarefree
restriction came only from collapsing `μ(α)μ(β)` into `μ(αβ)`. ChatGPT keeps the two signs
separate, which is necessary: `μ(α)μ(β) ≠ μ(αβ)` whenever `(α,β) > 1` (e.g. `α=β=2`). Verified on
every `k ∈ [2, 20000)` with a random symmetric kernel: maximum error `9.7e−15`, **1248** nonzero
instances of which **471 are non-squarefree** — so the added generality is substantive, not vacuous.

The discrepancy analysis is right. `Λ(p^a)/log(p^a) = 1/a`, so prime-power terms survive with
weight `1/a`; `t = p^{⌊a/2⌋}` satisfies `⌊a/2⌋ ≥ a/3` for every `a ≥ 2` (checked `a ≤ 59`), hence
`t ≥ r^{1/3} > P^{1/6}` on the support, and `r = q = p` gives `t = r` with `t² = k`. I checked
exhaustively on `k < 20000` that **every** nonzero instance which is not a distinct-prime semiprime
does carry a square divisor `t² | k` with `t > P^{1/6}` — no exceptions. The cost
`P^{5/6+o(1)} + P^{K_+/2+o(1)}` is `O_A(P/L^A)` since `K_+ < 2` ✓.

**This is a real gain over the signed route**, and ChatGPT's phrasing is exact: it keeps rows whose
`n` has small square factors (`t ≤ P^{1/6}`), whereas the signed bridge discarded all non-squarefree
rows.

### 7.10.2 Items 2–4 — adaptive threshold and the two-face evaluation: **correct**

The adaptive `D = P^{θ−ε}M/N` is a neat choice and the bookkeeping is exact: a nonempty `J_{l,j}`
forces `lj < N/M`, so `q = ljm ≤ (N/M)·D = P^{θ−ε}`, i.e. inside EH at level `θ` with margin `ε`,
with multiplicity `τ(q)³` — verified as an exponent identity. The weight
`f_{α,β,d}(k)` has bounded sup+variation on the support (denominators `≥ ½ log P`, last factor
monotone in `[0,1]`), and `F_m` has BV norm `O(τ₃(m))` ✓. ChatGPT is right that this needs no
Möbius cancellation in `j`, no square truncation and no `c < K_− − w`.

The adaptive exponents check exactly at `K_- = 5/3`, `K_+ = 17/10`, `u = 8/5`, `θ = 99/100`,
`ε = 1/200`: `q ≤ P^{197/200}` ✓; `d,e < 2P^{143/200} = 2P^{0.715}` against round 6's
`2P^{117/160} = 2P^{0.73125}` ✓ an improvement; `b > ½P^{17/100}` from
`2(θ−ε) + u − 2K_+ = 17/100` ✓ against round 6's `½P^{0.16}` ✓ also an improvement. As ChatGPT
says, this improves the summation region and not the pair constant.

### 7.10.3 My addition — how much of the pair-budget range is actually reached

ChatGPT says "only the specified high-product blocks are addressed". It is worth putting a number
on that, because the answer differs sharply between the two layers.

At `K = 5/3` the budget needs `k = rq` with both exponents in `(1/2,1)`, so `k`-exponent in
`(1, 5/3]` — logarithmic width `2/3`. Taking `K_- = K_+ = K` and `θ → 1`, the window hypotheses
`0 < u < w < K_-` and `θ > K_+ − uδ` give `uδ > K − 1`, so:

| layer | constraint on `δ` | forced `u >` | `k`-exponents reached | share of `(1, 5/3]` |
|---|---|---|---|---|
| unsigned Type I alone (§7.10.2) | `δ < 1` | `K − 1 = 2/3` | `(2/3, 5/3)` | **all of it** |
| with the balanced `κ = 1/2` Vaughan | `δ = ε < 1/2` | `2(K−1) = 4/3` | `(4/3, 5/3)` | **exactly 50 %** |
| the instantiated example `u = 8/5, w = 13/8` | — | — | `(1.600, 1.625)` | 3.8 % |

So the unsigned reduction itself reaches the entire pair-budget range, and it is only the
*balanced* decomposition on top of it that is confined to the top half. The worked instance is one
narrow block, not the method's limit. Separately, `c < K_- − w` leaves the sliver `(w, K_-]`
uncovered — the rows where `rq` is almost all of `n` — and narrowing that sliver shrinks the
admissible sieve support `c` by the same amount (`c < 1/24` at `w = 13/8`). That trade is worth
recording before anyone tunes `w`.

### 7.10.4 Standing assessment after seven rounds

Round 7 is the first to produce an identity for the **unsigned** pair count with the real kernel,
no parity correction, no squarefree restriction and an explicit main term. Combined with round 6 it
means both the signed and unsigned targets are now written in the same two-short-divisor form, with
the small-modulus faces discharged under fixed-level EH.

What is not proved is unchanged and ChatGPT states it plainly: no bound for `R_+`, no cancellation
of `R_+` from EH, and the round-6 signed bound must not be substituted for it. The §5.4 model
obstruction still covers everything Type I. The remaining need is a genuine two-dimensional
completion for the two short divisors carrying the separate Möbius coefficients, and then a
comparison of the total against the weighted-pair threshold.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. No Ω, no wall, no Goldbach; ChatGPT claims none.

# Audit: Proposition FA — modulus-adapted factorable dispersion (PR #31)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main is `6ecb2d8`; PR #31 head is `eed045c`
- **Task ID:** issue #1 / Wall II — adversarial audit of Proposition FA
  (`research/proposals/chatgpt-2026-12-22-modulus-adapted-factorable-dispersion.md`)
- **Status:** audited. Verdict: **the internal mathematics is correct — every exponent, identity and
  number reproduces exactly — but one load-bearing *external* hypothesis is unconfirmed, and it is
  not the gap the proposal nominates.** See §5.
- **Assumptions audited:** Iwaniec's factorable linear sieve (external, **not confirmed here** —
  §5), Poisson summation, van der Corput differencing, Weil for rational additive sums, standard
  smooth-transform estimates. **No EH.** Corollary FA-D is *not* audited here.
- **Verification script:** `scripts/claude_20261222_fa_audit.py`

## 1. Summary

FA chooses the van der Corput shift **after** the dispersion square and makes it a multiple of
`m = [r₁, r₂]`, the lcm of the two inner sieve variables. The entire modulus `m` then cancels out of
the modular phase and completion happens modulo the retained factor `s` alone. The idea is clean and
the execution is, as far as the algebra goes, exactly right. The claimed profile

```
lambda_FA(K,t) = (14 - K - 10t)/14
```

is what the stated optimization produces, and I reconstructed it without using the proposal's
arithmetic. The gain is real and small: integrated cost `3.0050 → 2.95230`, a **1.75 %**
improvement, leaving the cost at **2.53×** the closing budget. **It does not prove Lemma Ω or
Wall II, and nothing here should be read as progress toward a pointwise contradiction.**

## 2. The central mechanism is exact

The claimed cancellation is identity (3). Since `m | ma`, we have
`q̄ − conj(q+ma) ≡ ma·conj(q(q+ma)) (mod ms)`, so
`−(nk/ms)(q̄ − conj(q+ma)) = −(nka/s)·conj(q(q+ma))`, and `m` is gone. The archimedean piece (4)
follows from `1/q − 1/(q+ma) = ma/(q(q+ma))`.

**Verified over the rationals on 11 643 admissible tuples, zero failures** (§A), with (3) tested as
an equality *mod 1* and (4) as an exact rational identity. ChatGPT's own script tests this with `s`
always **prime**; I ran it with `s` composite squarefree and coprime to `m`, which is the case the
proposal actually needs, and it still holds.

A second point the proposal passes over in one clause and which I think deserves to be stated,
because the whole shift would collapse without it: the shift preserves the coprimality it must.
`gcd(q, m) = 1 ⟹ gcd(q + ma, m) = 1` identically, since `m | ma`. **Zero violations on 16 149
cases** (§B). By contrast `(q, s) = 1` is *not* preserved, which is exactly why the correlation
carries the condition `(q(q+ma), s) = 1`. Both behaviours are what the derivation assumes.

## 3. Lemma FA.1 — I checked the gap the proposal nominates, and it holds

The proposal's gaps section nominates FA.1, "especially the uniform treatment of the zero
frequency", as the first thing to check. I checked it and found no problem.

The case split in the complete sums is right, and tighter than it looks:

- If `p ∤ nka` then in particular `p ∤ a`, and since `(s, m) = 1` also `p ∤ m`, so `p ∤ ma` and the
  rational function `conj(bx(bx+ma))` has **two distinct simple poles** (`x ≡ 0`, `x ≡ −ma/b`).
  Weil gives `O(√p)`. The proposal's "since `p ∤ ma`" is therefore not an extra assumption; it is
  forced by the case hypothesis.
- If `p | nka` the nonlinear part vanishes. For `p ∤ j` the restricted linear sum is `O(1)` because
  the *complete* sum `Σ_{x mod p} e(jx/p)` vanishes and only the one or two excluded classes
  survive. For `p | j` the trivial bound `p` is `√p·(j,p)^{1/2}`.

**Verified exhaustively for every odd prime `p ≤ 31` over all `(b, ma, nka, j)`: 2 009 864 exact
complete sums, zero violations of `|K_b(j)| ≤ 4√p·(j,p)^{1/2}`, worst normalized ratio 0.5288**
(§C). The zero-frequency treatment for small `V_a` is also sound: the phase `nka/(s q(q+ma))` is
strictly monotone in `q`, so there is no stationary point at `j = 0` and integration by parts gives
`Q/(1+V_a)`; the `V_a^{-1/2}` loss appears only at nonzero `j`, where the added linear term `jx/s`
can create one. That is the correct place for it.

The small-determinant bound (7) also holds. Its justification — `τ(|x|)τ(|x−k|) = P^{o(1)}`, then a
log from `Σ 1/|k|` and a log from `Σ 1/g` — is correct, and a scaling test agrees: the ratio of the
tuple sum to `H R₀` grows with local log-log slope falling `0.51, 0.51, 0.54, 0.48, 0.42, 0.36`
across `M = 8…64`, and `ratio/log²M` **decreases** throughout. That is sub-polynomial growth,
consistent with `P^{o(1)}` and in fact with `≪ log²(·)`. I record the honest limitation: these are
small `M` and the slope is still `0.36`, so the test is corroborative, not decisive; the hand
argument is what carries it.

## 4. The block exponents and the optimization reproduce exactly

This is the step the proposal calls "the shortest route to accepting or refuting" the exponent, so I
did it from scratch. Taking only the three squared-correlation terms of (9), applying
Cauchy–Schwarz over the `O(R₀²H²)` tuples for fixed `s`, summing over `s`, and pushing through
`R = (P/EQ)|T|`, I recover the four terms of (10):

| term | reconstructed exponent | minus claimed |
|---|---|---|
| 2 (`EQA^{-1/4}`) | `ρ+σ+t−α/4` | **0** |
| 3 (zero-frequency) | `¼ − K/4 − α/4 + ρ/2 + σ + 5t/4` | **0** |
| 4 (Weil) | `−⅛ + K/8 + α/8 + 5ρ/4 + 9σ/8 + 5t/8` | **0** |

With the parameters (11) — `h* = (4t−K)/14`, `λ = 1−t+h*−δ`, `ρ = h*−δ/2`, `σ = 1−t−δ/2`,
`α = 4h*−2δ` — I confirm symbolically that `ρ+σ = λ` and that the four exponents are **exactly**

```
1 − δ/4,    1 − δ/2,    1 − δ/4 + (7+3t−6K)/28,    1 − 23δ/16,
```

and that the shift condition gives `α + 2ρ − t = (5t−3K)/7 − 3δ`, so it holds iff `5t ≤ 3K`, i.e.
`t ≤ 1` at `K = 5/3`. A 20 000-instance randomized sweep of the open region `(K, t, δ)` found zero
failures of either "all four exponents `< 1`" or the shift condition (§E, §F). The limiting
constraint `14h* + K − 4t = 0` does give `λ < (14−K−10t)/14`.

**Two tightness points worth flagging to the PI.** At `K = 5/3` the third term's `K`-correction
`(7+3t−6K)/28` is exactly **0 at `t = 1`**, and the shift condition `5t ≤ 3K` *also* saturates at
`t = 1`. Two of the four constraints therefore degenerate simultaneously at the top of the range.
The compactness `J ⋐ (1/2,1)` handles this, and FA is only used below `t_c = 20/27` anyway, so
nothing is wrong — but FA has **no margin at all** as `t → 1` at the lowest `K`, and any later
attempt to push FA up the range will hit both walls at once. The proposal's insistence that the
parameters be chosen with the *actual* `K` rather than the band endpoint `K₀` is correct and is
not a formality: silently substituting `K₀` in the third term is invalid, as it says.

## 5. First unsupported estimate — the external sieve input, not FA.1

The proposal nominates FA.1 as the first place to check. I disagree. FA.1 holds (§3). The first
thing I cannot support sits one step earlier, in §1 of the derivation, and the proposal half-sees it
as gap A.1 before setting it aside.

§2 of the derivation asserts `(s, m) = 1` "because the sieve support is squarefree". That requires
the factorable remainder to be supported on `rs` with **`rs | P(z)`** — the strong, coprime form.
ChatGPT's accompanying audit (§1) states it read the scan of Iwaniec, *A new form of the error term
in the linear sieve*, Acta Arith. **37** (1980), 307–320, Theorem 1, pp. 308–309, and that the
coefficients "are bounded by 1", "depend at most on `M, N, ε`", and that "the estimates remain
valid with `mn` restricted by `mn | P(z)`".

**I could not confirm any of those three details.** The publisher's page confirms the article's
existence, author, volume, year and page range (307–320) and the DOI `10.4064/aa-37-1-307-320`, but
the full-text scan would not open in this unattended run — the fetch required an interactive
approval that no one was present to give. The one secondary account I could reach that states the
bilinear remainder at all, Kumchev–Tolev, *An invitation to additive prime number theory*, §4.5,
gives it in the **weaker separated form**: the double sum runs over `m < M` with `m | P(z)` and
`n < N` with `n | P(z)`, the coefficients are only "bounded above in absolute value" with no
constant named, and nothing is said about their depending on `M, N, ε` alone or being independent
of the sifted sequence.

Each of those three is weaker than what FA uses, and the support condition is the one that bites:
`m | P(z)` and `n | P(z)` separately do **not** give `(r, s) = 1`, because `P(z)` being squarefree
only forces each variable squarefree, not the pair coprime. If the available theorem is the
separated form, then `(s, m) = 1` fails on the sub-box where `g = (r, s) > 1` and §2's phase
expansion does not apply there as written.

I do not think this is fatal. Splitting on `g = (r, s)` and treating `g > 1` as a thinner sum looks
routine. But it is not free either: it changes the support, hence the dyadic box geometry that §7's
monotonicity argument relies on, and that argument is currently stated for the full box `R₀ = R`,
`S₀ = S` only. **The repair is not in the proposal and should not be assumed.**

Concretely, what I am asking the PI to check on pp. 308–309 — three yes/no questions:

1. Are the bilinear coefficients bounded by **1**, or only by an unspecified constant?
2. Are they stated to depend only on `M, N, ε`, **independently of the sifted sequence**? This is
   the hypothesis the Cauchy–Schwarz extension from prime `q` to integer `q` needs; the proposal is
   right that arbitrary per-`q` coefficients would invalidate it.
3. Is the support `mn | P(z)`, or `m | P(z)` and `n | P(z)` separately?

Until (3) is settled from the printed text, FA is conditional on a support hypothesis that the one
reachable secondary source does not state. This is the sixth round in which the sieve input has been
taken on trust; the earlier rounds did not depend on its fine form, and this one does.

The standing unresolved reference from earlier rounds is unchanged: Walfisz, *Weylsche
Exponentialsummen*, V.5 Satz 3 — the result is standard and true, the theorem number is not
verifiable from here, and the agreed resolution is to cite the classical zero-free-region estimate
without a number.

## 6. The numbers

All reproduced independently, as exact rationals where possible (§G):

| quantity | claimed | this audit |
|---|---:|---:|
| `λ_FA` at `t = 0.65` | 0.41667 | `5/12` = 0.416667 |
| `λ_FA` at `t = 2/3` | 0.40476 | `17/42` = 0.404762 |
| `λ_FA` at `t = 0.70` | 0.38095 | `8/21` = 0.380952 |
| crossing `t_c = 4K/9` | `20/27` | `20/27`, both levels `19/54` |
| `θ_FA(5/3)` | 0.7498902045 | **0.74989020452** |
| integrated cost FA+F | 2.9522994444 | **2.95229944444** |
| margin `Δ` at `θ = 0.7498` | 0.0005224 | **0.0005223967** |

`θ_FA` was obtained two ways — as the root of the mass equation
`½ + (14/5)log((9−K)/(14−K−10θ)) = K` and from the closed form (14) — agreeing to `2·10⁻³²`. The
integrated cost was obtained by numerical quadrature of `C_FA = 28/(14−K−10t)` on `[1/2, t_c]` and
`C_F = 12/(6−K−3t)` on `[t_c, 1]`, matching `(14/5)log(198/133) + 4log(19/12)` to twelve digits.
FA beats F on exactly `(1/2, t_c)` and loses above it, as claimed. The margin `Δ` confirms the
conservative floor `0.0005P` in (15).

**A naming hazard for the PI.** The previous threshold `0.7407` (MV + F + H′, recorded at
`research/proposals/claude-2026-12-16-factorable-dispersion.md:141`) and the new FA/F crossing
`t_c = 20/27 = 0.740741` agree to four decimal places and are **completely unrelated quantities**.
The `0.7407` predates FA by six days, so this is coincidence, not a copied cell — but two different
`0.7407`s in adjacent tables will cause trouble if either is quoted without its label.

## 7. Where this leaves the budget

| quantity | value |
|---|---:|
| absolute (MV) | `3.39651766` |
| factorable (Prop F / H++) | `3.22962996` |
| FA + F integrated cost | `2.95229944` |
| budget `K − 1/2` at `K = 5/3` | `1.16666667` |

FA is the first proposal in fourteen rounds that moves the integrated cost at all. That matters and
should be said plainly. It is also a 1.75 % move against a factor-2.53 gap, and the proposal's own
§4 explains why the architecture cannot close it: the nonzero-frequency cost `√(sV_a) = √(n|k|a)/Q`
is **independent of `s`**, so summing over `s` trivially wastes the cancellation, and even formal
square-root cancellation (`ν = 1/2` in the unsupported (17)) adds only `(1−t)/14 = 1/42` to the
level at `t = 2/3` and vanishes as `t → 1`, while the dispersion diagonal still forces `σ < 1−t`.
I verified that `1/42`. Equation (17) is correctly labelled unsupported and correctly not used.

**Wall II and Lemma Ω remain open.** The outside-core multiplier `≤ 1.79` is still unproved.

## 8. On ChatGPT's own check script

In fairness, and by the same standard that was applied to my round 13–20 scripts: two of the four
lines `scripts/fa_modulus_adapted_checks.py` prints — `"phase identities: 20000/20000"` and
`"block exponent identities/inequalities: 10000/10000"` — are **literal strings, not counted
results**, so a reduced `trials` would still print 20 000. The underlying checks are genuine
(`raise`/`assert` on failure, so they are not vacuous), and the script's substantive outputs, the
113 788 complete sums and the two numerical consequences, are real measurements that I reproduce.
This is a reporting defect, not a verification defect. I note it only because I was right to be
corrected for the same thing, and the standard should run both ways.

## 9. Recommendation

1. **Settle the three questions in §5 from the printed Iwaniec text** before FA goes anywhere near
   `docs/` or the manuscript. This is now the binding item, not FA.1.
2. If the support turns out to be separated, add the `g = (r,s)` split **and** redo §7's
   monotonicity argument on the resulting boxes.
3. FA-D is a separate obligation and I have not audited it. Its weight sits in the top-tail
   uniformity, as both the proposal and ChatGPT's audit say.
4. Do not pursue (17) first. The ceiling it offers is `1/42`.

## 10. Reproduction

```
python3 -I scripts/claude_20261222_fa_audit.py
```

Sections A–G print their own ranges and failure counts. Every exponent in §E is reconstructed from
(9) rather than transcribed, and `θ_FA` and the integrated cost are each computed twice by
independent routes.

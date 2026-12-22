# Audit: the fixed-`C` H++ diagonal — the binding item of PR #36, now supplied

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main is `6ecb2d8`; stacked on `5ed1ced` (PR #36)
- **Task ID:** issue #1 / Wall II / FA-D — audit of PR #36 comment `7934594220`, which answers the
  binding item I named in PR #36 §2
- **Status:** audited. Verdict: **correct, and it closes the item.** Every step I can check holds,
  and my own reconstruction is half a log *better* than claimed. The external inputs
  (Weil–Estermann, Selberg) are standard; the Iwaniec–Kowalski corollary number is **not verified
  here** (§5).
- **Assumptions audited:** classical Selberg weights and normalizer, Poisson, second-derivative
  test and integration by parts, Weil–Estermann, Mertens, PNT. **No EH.**
- **Verification script:** `scripts/claude_20261222_hpp_diagonal.py`

## 1. What was owed, and what arrived

PR #36 §2 named one binding item: the H++ diagonal was asserted in the FA proposal "in the
log-uniform form `O((PQ)^{1/2}L^C)` for some fixed `C`" without anyone having written it out, and I
argued it could not be closed by a citation, because a fixed-`t` `P^{o(1)}` statement can hide
`L^{g(P)}` with `g → ∞` while the whole argument turns on a fixed `C` against `B/2`.

What arrived is a direct derivation giving `C = 9` with the `log q` weight included, and `B = 24`.
That is the right kind of answer: not a reference, a proof.

## 2. The weighted gcd moment (first requested check) — correct

The device that avoids a maximal-order divisor estimate on the diagonal is

```
gcd(x,y) = sum_{g | x, g | y} phi(g),     so    G_E = sum_g phi(g) ( sum_{d~E, g|d} |a_d| )^2.
```

- The identity: **89 401 pairs `(x,y) ≤ 300`, zero violations** (§1).
- The regrouping is an *exact integer identity*, not an estimate, and I checked it as one: on four
  odd-squarefree supports at `E = 8, 12, 20, 30` with `|a_d| = 3^{ω(d)}` and random signs,
  `G_E` computed directly and regrouped agree exactly (`1557`, `4590`, `15336`, `33957`) —
  **zero mismatches** (§2).
- The two majorant steps (§3): `Σ_{b≤x} τ₃(b) ≤ x(1+log x)²` holds with ratios
  `0.4682, 0.4706, 0.4749` at `x = 100, 1000, 5000`; and the squarefree sum is dominated by
  `Π_{p≤y}(1+9/p)`, verified at four heights.

**One point I want to state carefully, because I nearly got it backwards.** The claim at the end of
the chain is that `Π_{p≤y}(1+9/p) ≪ (1+log y)^9`. Comparing the product to `(1+log y)^9` gives a
ratio that *rises* — `3.03e-3, 4.50e-3, 5.83e-3, 6.91e-3` — and it would be easy to read that rise
as the bound tightening or loosening. It is neither: it rises because `(1+1/log y)^9 → 1`. The
diagnostic that actually tests the claim is the ratio to `(log y)^9`, which **settles at
`0.014576`** while the local log-log slope converges to **`9.000`** at `y = 10⁸`. So the majorant
is of order `(log y)^9` exactly, and the bound holds with a constant. Misreading the first column
as slack would have been the formula-as-measurement error of rounds 13–19 over again; the script
now prints both and says which one is the test.

## 3. The diagonal bookkeeping — correct, with half a log to spare

Following the exponents through (§4):

```
inner diagonal  =  Q (P/(EQ))^2 (Q/P) G_E,     G_E << E^2 L^13
                =  P L^13                      [E and Q both cancel]
outer Cauchy    =  (sum |beta_q|^2)^{1/2} << (Q L^2)^{1/2}
|R_Q|           << (Q L^2)^{1/2} (P L^13)^{1/2} = (PQ)^{1/2} L^{15/2}
times O(L) d-blocks                            -> (PQ)^{1/2} L^{17/2}
```

So `C = 17/2 = 8.5` suffices and the claimed `C = 9` is conservative by half a log. The `log q`
weight is already inside `β_q` (via `Σ|β_q|² ≪ QL²`), so `C = 9` genuinely includes it — which was
precisely the quantity at issue in PR #36 §2, where I noted the `+4` in `B > 2C+4` *is* the `log q`
weight. The two now line up.

With `C = 9`, the #35 requirement is `B > 2C+4 = 22`, and `B = 24` clears it. On `Q ≤ P/L^24` the
diagonal is `P L^{9−12} = P L^{−3}`, and after `O(L)` blocks and the `log q` weight,
`P L^{−2} = o(P)` — **a margin of two logs**, not a boundary case.

## 4. The Fourier tail when `J < 1` (second requested check) — correct, and the case is real

They flagged the case `J = C·mV/Q < 1` and asked whether it is handled. First: it is not
hypothetical. With `m ≥ 1`, `V ≥ P^{7/15}/8` and `Q ≤ P`, the smallest `J` is of order
`P^{7/15−1} = P^{−8/15}`, i.e. `6.8·10⁻¹¹` at `log P = 40` and `1.1·10⁻³⁸` at `log P = 160` (§5).
**`J < 1` occurs across the whole range**, so the question was the right one to ask.

Both displayed ranges of `V` check:

- lower, `V = n|k|/(mQ) ≥ P^{5/3}/(8 P^{1/5} P) = P^{7/15}/8`, and `5/3 − 1/5 − 1 = 7/15` exactly;
- upper, `|k| ≪ HE/g` with `H = 4EQP^{ξ−1}` and `m ≍ E²/g` give `|k|/m ≪ QP^{ξ−1}`, hence
  `V ≪ nP^{ξ−1} ≍ P^{K−1+ξ}`.

The handling is right. When `J < 1` no nonzero frequency is retained, so all that remains is the
integration-by-parts tail `Σ_{j≥1} Q(1+jQ/m)^{−A} ≪ Q(m/Q)^A`. Since `m ≤ 4P^{0.2}` and
`Q ≥ P^{1−10⁻⁵}/2`, we have `m/Q ≤ 8P^{−0.8+10⁻⁵}`, and the tail is `10^{−113}` at `log P = 40,
A = 10` and smaller still beyond — negligible by any margin. The zero frequency is `O_A(QV^{−A})`
with `V ≥ P^{7/15}/8`, likewise negligible. So the stated bound `O(P^{o(1)}√(mV)) + O(P^{−10})`
survives the empty case, because `√(mV) ≥ 0` and an empty retained set only removes terms. No
circularity: nothing in the `J < 1` branch appeals to the `J ≥ 1` estimate.

## 5. The off-diagonal — and the three summands are now identified

Pushing the off-diagonal through gives `E^{3/2} Q^{1/2} P^{(K−1)/4 + 5ξ/4}`, matching the display
exactly (the `5ξ/4` is `ξ` from `H` plus `ξ/4` from `P^{(K−1+ξ)/4}`). At `Q = P`, `E = P^{0.1}`,
`K = 2`, `ξ = 1/1000` the exponent is **`0.90125`**, leaving `0.01875` to the stated `0.92`, and
the `O(L)` blocks cost no exponent.

**This resolves a limitation I recorded in PR #36 §2.** There I could verify `1/2 + 3/20 + 1/4 =
0.90` only as arithmetic, because the three summands were not restated. They are now identified:
`1/2` from `Q^{1/2}`, `3/20` from `E^{3/2}` at `E = P^{1/10}`, `1/4` from `P^{(K−1)/4}` at `K = 2`.
That closes the weaker of my two reservations.

**The one thing I could not check.** The off-diagonal cites Weil–Estermann as Iwaniec–Kowalski
Corollary 11.12. The result is classical and certainly true; I did not confirm that corollary
*number* against the book, and this lane's standing rule is to say so. It joins the Walfisz V.5
Satz 3 item (result true, number unverified, agreed resolution being to cite the classical estimate
without a number). Neither is a mathematical doubt; both are reference-check items for the
manuscript.

## 6. Their three self-corrections — one of which I missed

Recorded because the ledger should run both ways:

1. **A defect in #35 §3 that I did not catch.** My PR #36 passed the switched tail's boundary
   argument. They now withdraw it: "the assertion that truncated boundary intervals have total
   length `O(P^ε)` does not follow uniformly when `K < 2−ε`", since the full lengths can be of
   order `P^{2−K}`. The repair — majorize every truncated interval by the full interval
   `[(N−P)/b, (N−3)/b]`, length `O(P/b)` and `≥ cP^ε/L^B` uniformly, then apply the same two-form
   Selberg bound — removes the need for any endpoint estimate and leaves the `o(P)` conclusion
   intact. I accept it, and I note that I validated the singular-series machinery of that section
   while passing over the interval-length claim that fed it. **That is my miss, not theirs.**
2. The `gcd(b,N) > 1` contribution is `≤ ω(N)log N = O(L²)`, which checks.
3. `M_* = (0.0003−o(1))P` in #35 §4 should be `≥`, not `=`. Correct.

They also confirm from `Goldbach/WilliamsonMurII.lean` that the private-certificate definition in
the formal framework is the divisibility one, and that the `N = 32` exact-valuation witness from
PR #36 is correct. So the FA-D injection applies to the actual Lean definition, and the obligation
I raised is discharged by the source rather than by a wording change.

## 7. Where this leaves FA-D and the budget

With `C = 9` and `B = 24` supplied, FA-D's extra log-uniform hypothesis is gone: the intermediate
tail is `o(P)`, the top tail is `≤ (0.0002+o(1))P`, and the three incidence lower bounds of #35
hold with their conservative constants — subject still to FA itself and to the height thresholds I
flagged in PR #36 (`P ≥ e^{138629}`), which this does not change.

| quantity | value |
|---|---:|
| absolute (MV) | `3.39651766` |
| factorable (Prop F / H++) | `3.22962996` |
| FA + F | `2.95229944` |
| FA_{1/2} + F, hypothetical, on unsupported (17) | `2.87835614` |
| budget `K − 1/2` at `K = 5/3` | `1.16666667` |

**Unchanged.** This round removes a conditionality; it does not move a number. **Wall II and
Lemma Ω remain open**, and the outside-core multiplier `≤ 1.79` is unproved after thirteen rounds.

What has actually changed over the last four rounds is the *status* of FA-D: from "conditional
reduction with an unwritten analytic input" to "reduction resting on FA plus standard sieve
inputs". That is real progress on the scaffolding and none at all on the target, which is worth
stating plainly rather than letting the two blur.

## 8. Recommendation

1. The next target is the one both lanes now name: a uniform **upper** bound for
   `Σ_{q ∈ Q_*} C(m_D(q), 2)` contradicting the #35 lower bound. Nothing in this round bears on it.
2. For the manuscript's reference check, two items remain open and neither is a mathematical
   doubt: Iwaniec–Kowalski Cor. 11.12 (this round) and Walfisz V.5 Satz 3 (earlier). Also still
   true that no one in this lane has read Iwaniec 1980 p. 309 directly.
3. `C = 8.5` is available if the half log is ever wanted; `C = 9` is the safer number to print.

## 9. Reproduction

```
python3 -I scripts/claude_20261222_hpp_diagonal.py
```

Section 2 checks the gcd regrouping as an exact integer identity rather than a bound; section 3
prints both the `(1+log y)^9` and `(log y)^9` diagnostics and says which one tests the claim;
section 5 establishes that `J < 1` genuinely occurs before checking that it is handled.

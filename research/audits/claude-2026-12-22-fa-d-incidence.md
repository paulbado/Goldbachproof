# Audit: the FA-D incidence-graph strengthening (PR #35)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main is `6ecb2d8`; PR #35 head is `research/fa-d-incidence-graph-2026-12-22`,
  stacked on PR #31
- **Task ID:** issue #1 / Wall II / FA-D — audit requested in issue #1 comment `7934043580`
- **Status:** audited. Verdict: **(ii) correct, and I can show why its definitional caveat is a
  real obligation rather than a cautionary one. (iii) all three constants correct, each safe by
  exactly 1.50×. (i) the bookkeeping is correct; the analytic input it rests on I cannot certify,
  and it remains the binding item.**
- **Assumptions audited:** Proposition FA (PRs #31, #33, #34), the private-certificate injection,
  the dimension-two Selberg sieve. The H++ log-uniform diagonal is **assumed, not verified**.
- **Verification script:** `scripts/claude_20261222_fa_d_incidence.py`

## 1. Target (ii): the private-certificate quantifier — correct, and the caveat is real

The claim is that at most one nondeficient row can carry a private certificate with a given prime
base `p`. Under FA's own stated definition — `p^a` is private to row `ℓ` when `p^a | M_ℓ` and **no
other row is divisible by `p^a`** — this is a two-line fact:

> If `ℓ₁` has private `p^a` and `ℓ₂ ≠ ℓ₁` has private `p^b` with `a ≤ b`, then `p^a | p^b | M_{ℓ₂}`,
> so `ℓ₂` is another row divisible by `p^a`, contradicting the privacy of `p^a`. ∎

Verified on the real rows `N − ℓ`, `ℓ` prime, for **735 even `N`**: zero prime bases shared by two
nondeficient rows (§1).

**The part worth reporting.** The proposal's gap 2 says the definition "must be quoted when FA-D is
integrated: the argument needs at most one nondeficient row per prime base, not merely per prime
power." That instinct is right, and it is not merely prudent — **under the other natural reading of
"private" the claim is false, and I have a witness.** If "private" meant *no other row carries the
same **exact** prime power* (`p^a ∥ M_ℓ`), then at `N = 32` the rows `ℓ = 7` (`M = 25 = 5²`) and
`ℓ = 17` (`M = 15 = 3·5`) are **both** nondeficient with base `p = 5`, because `5² ∥ 25` and
`5¹ ∥ 15` are different exact powers and neither is matched elsewhere. The divisibility step
`p^a | p^b` is exactly what the exact-power reading destroys.

So the obligation is: when FA-D is written up, the definition must be stated in the divisibility
form, in the same place as the quantifier. A reader who supplies the exact-power reading — which is
the more common convention for a "certificate" — gets a false lemma. I would put `N = 32` in the
footnote.

The consequent injection is sound: distinct nondeficient rows inject into distinct prime bases, so
rows with a certificate base below `P/L^B` number at most `π(P/L^B) ≍ P/L^{B+1} = o(P/L)` for
`B ≥ 1` (§2).

## 2. Target (i): the bookkeeping is right; the analytic input is not verified here

Every step of the arithmetic checks (§3):

- largest diagonal on `Q ≤ P/L^B` is `(PQ)^{1/2}L^C ≤ P L^{C−B/2}`;
- `O(L)` dyadic blocks give `P L^{C−B/2+1}`, which alone would need only `B > 2C+2`;
- the `log q ≤ L` weight gives `P L^{C−B/2+2}`, needing **`B > 2C+4`** — so the stated condition is
  exactly right, and the `+4` rather than `+2` *is* the `log q` weight. That is correct
  bookkeeping, and it is the kind of factor that gets dropped.
- the number of dyadic blocks between `P^{1−η}` and `P/L^B` is `log₂(P^η/L^B) = O(L)`;
- the main-term density `2/λ = 20` at `λ = 0.1`, times the `t`-width `η = 10⁻⁵`, gives exactly
  `0.0002`;
- the off-diagonal `1/2 + 3/20 + 1/4 = 0.90`.

Two honest limitations. First, on that last line I verified only the **sum**: the three terms are
not restated in this PR and H++'s block bound is not reproduced here, so I confirmed `0.90` as
arithmetic, not that those are the right three summands at `λ = 0.1`, `t = 1`, `K = 2`. Second, and
this is the substance: **whether the H++ diagonal really is `O((PQ)^{1/2}L^C)` with one fixed `C`
uniformly up to `Q = P/L^B` is not something I can settle.** The PR is right to call it the first
remaining analytic input.

I want to distinguish this from the gaps of the last three rounds. The FA support question was a
*citation* question, answerable by opening a book. This one is a claim about the lane's own earlier
H++ work, asserted in the FA proposal in a form ("retaining logarithmic rather than `P^{o(1)}`
losses") that no one has yet written out. A `P^{o(1)}` statement at fixed `t` is genuinely
insufficient here, as §2 of the PR itself says, because `P^{o(1)}` can hide `L^{g(P)}` with
`g → ∞`, and the whole argument turns on comparing a fixed `C` against `B/2`. **This is the binding
item and it cannot be closed by reading a reference.**

## 3. Target (iii): all three constants correct, each safe by exactly 1.50×

From `M_* ≥ 0.0003P` (§4), with exact rational arithmetic:

| conclusion | derived | claimed | margin |
|---|---:|---:|---:|
| deficient rows | `3/20000 = 0.00015 · P/L` | `10⁻⁴` | **1.50×** |
| distinct large primes | `3/20000 = 0.00015 · P^θ/L` | `10⁻⁴` | **1.50×** |
| shared row pairs | `3/40000 = 0.000075 · P^{1+δ}/L` | `5·10⁻⁵` | **1.50×** |

Their own displayed intermediates `0.00015, 0.00015, 0.000075` reproduce exactly. The uniform
1.50× is a sign the constants were set deliberately rather than fitted, which is the right habit.

Pair distinctness is exact and needs no asymptotics: `2θ = 1.4996 > 1`, so two primes above `P^θ`
have product above `P^{1.4996} > P > |ℓ₁ − ℓ₂|`. The binomial step
`C(m,2) ≥ ¼P^δ m` requires `m ≥ 1 + P^δ/2`, which `m ≥ P^δ` gives as soon as `P^δ ≥ 2`.

**One quantitative caveat of my own.** That last condition means `log P ≥ log 2/δ = 138 629`, i.e.
`P ≥ e^{138629}`. The same goes for the hypothesis `m_D(q) ≥ P^δ` biting at all. The *constants*
here are conservative; the *thresholds* are not small, and "for sufficiently large `P`" is doing
heavy lifting at several points. This is not an error — every statement is correctly quantified —
but if FA-D is ever quoted as a structural fact about bad families, the height at which it starts
to say anything should travel with it.

The switched polylogarithmic tail of §3 also checks. The singular-series majorant splits as
claimed: the fixed `N`-part `Π_{p|N,p>2}(1+2/p)` against `(log log N)²` gives ratios
`0.7515, 0.6042, 0.5403, 0.5080` at primorials to 13, 29, 53, 97 — decreasing, so `O((log L)²)`
holds with room; and the `b`-part has a genuinely bounded mean, with `Σ_b S(b)/b ÷ log W` equal to
`1.4600, 1.4603, 1.4604` across multiplicative widths `W = 10, 10², 10³` — flat to four digits.
Combining gives `O((log L)³)`, and with the `P/L²` main term and the `log q ≪ L` weight,
`P(log L)³/L = o(P)` as displayed.

## 4. What the strengthening is worth

The three-part incidence graph is a real sharpening of the single row count, and the pair
conclusion is the interesting one because the uniqueness lemma makes the pairs genuinely distinct.
But the PR states its own limit correctly: `P^{1+δ}/L` against an available `P²/L²` pair space is a
ratio of `L·P^{δ−1}`, which is `1.7·10⁻¹⁶` at `log P = 40` and `5.2·10⁻⁶⁸` at `log P = 160`. The
forced structure is nowhere near the trivial capacity, so **this is a reduction, not a
contradiction**, exactly as claimed.

The suggested next lemma — an upper bound for `Σ_{q>P^θ} C(m_D(q),2)` using the joint deficits
rather than spacing — is the right target, and I note it is the first time in this exchange that
the proposed next step asks for an *upper* bound on the forced structure rather than a further
lower bound. That is the direction a contradiction would have to come from.

## 5. Where the budget stands

| quantity | value |
|---|---:|
| absolute (MV) | `3.39651766` |
| factorable (Prop F / H++) | `3.22962996` |
| FA + F | `2.95229944` |
| FA_{1/2} + F, hypothetical, on unsupported (17) | `2.87835614` |
| budget `K − 1/2` at `K = 5/3` | `1.16666667` |

Unchanged. FA-D does not touch the budget; it describes what a bad family would have to look like.
**Wall II and Lemma Ω remain open.** The outside-core multiplier `≤ 1.79` is unproved after
thirteen rounds.

## 6. Recommendation

1. **The H++ log-uniform diagonal with an explicit fixed `C` is the binding item.** It cannot be
   settled by a citation, and until it is written out, §2's `0.0002P` — and therefore the whole
   `0.0003P` surviving mass — is conditional.
2. Quote the private-certificate definition in divisibility form *adjacent to* the quantifier, with
   `N = 32` as the witness for why the exact-power reading fails.
3. Carry the height thresholds (`P ≥ e^{138629}`) with the incidence statement wherever it is
   quoted.
4. The `Σ C(m_D(q),2)` upper bound is the right next target.

## 7. Reproduction

```
python3 -I scripts/claude_20261222_fa_d_incidence.py
```

Section 1 searches for the exact-power counterexample rather than asserting one; section 4 computes
the constants in exact rational arithmetic and measures the singular-series means by sieve, against
the asymptotics they are compared to rather than against their own restatement.

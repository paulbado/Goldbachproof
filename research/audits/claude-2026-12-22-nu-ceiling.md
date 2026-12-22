# Audit: the `nu`-family ceiling, and closure of my FA support gap

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** main is `6ecb2d8`; stacked on `5af8690` (PR #33, my FA audit)
- **Task ID:** issue #1 / Wall II — audit of the two items posted after my FA comment:
  comments `7932722964` (FA support gap closed from the primary source) and `7932776932`
  (the `nu`-family ceiling)
- **Status:** audited. Verdict on the `nu`-ceiling: **correct**, reproduced to eighteen digits.
  Verdict on the support closure: **accepted, with one standing caveat** (§1).
- **Assumptions audited:** the FA architecture as audited in PR #33; equation (17) remains
  **unsupported** and is granted only hypothetically here.
- **Verification script:** `scripts/claude_20261222_nu_ceiling.py`

## 1. My §5 gap is reported closed — accepted, with a caveat about who verified it

PR #33 §5 named the binding item: does Iwaniec 1980 Theorem 1 permit joint support `mn | P(z)`
with coefficients bounded by 1 and depending only on `M, N, ε`? Comment `7932722964` reports that
direct inspection of p. 309 answers **yes to all three**, recorded in `a83e72d` and `c43637c`.
Since `P(z)` is squarefree, joint support gives the `(r,s) = 1` that §2 of the proposal needs, and
the `g = (r,s)` split I suggested as a possible repair is unnecessary.

I accept this and consider the gap closed for the purpose of the audit chain. The standing caveat,
which belongs in the record rather than in a dispute: **I still have not seen the printed text
myself.** The scan would not open in either of my unattended runs. So from this lane the status is
"reported verified against the primary source by another lane", not "independently confirmed here",
and the distinction should survive into the manuscript's reference check. It is the right kind of
outcome — I flagged the item precisely so that someone with the page in front of them would look,
and someone did — but two lanes agreeing is not the same as two lanes having each read it.

The same comment also fixes the literal trial-count labels in
`scripts/fa_modulus_adapted_checks.py` that I noted in PR #33 §8. That is settled.

## 2. The `nu`-family ceiling — correct

The claim: grant (17) formal square-root cancellation in `s`, keeping the diagonal and shift
constraints, so that

```
lambda_{FA,nu}(K,t) = (14 - K - 10t + 2 nu (1-t))/14,
```

and then the combined `FA_nu + F` cost is decreasing in `nu` on `[0, 1/2]`, making `nu = 1/2` the
family's best case, with exact cost `(28/11)log(282/161) + 4 log(23/16)` at `K = 5/3`.

Everything reproduces. I solved the crossing symbolically rather than taking it:

```
t_c(nu, K) = 2(2K + 3nu) / (3(2nu + 3)),
```

which gives `20/27` at `nu = 0` (the FA crossing of PR #33) and **`29/36`** at `nu = 1/2, K = 5/3`,
as claimed. Each integral was computed numerically and in closed form:

| quantity | claimed | this audit |
|---|---:|---:|
| `∫_{1/2}^{29/36} C_{FA,1/2}` | `(28/11)log(282/161)` | 1.426734160609 (both routes) |
| `∫_{29/36}^{1} C_F` | `4 log(23/16)` | 1.451621974757 (both routes) |
| total cost | 2.878356135366766 | **2.878356135366766228** |
| improvement over FA+F | 0.0739433090 (≈2.50 %) | **0.07394330907 (2.505 %)** |
| ratio to `7/6` | 2.46716 | **2.467162** |
| excess over budget | 1.7116894687 | **1.7116894687** |

**The monotonicity claim holds, and I checked it rather than accepting the envelope argument.**
Cost on a grid: `2.95229944444, 2.93839954996, 2.92394467530, 2.90905607509, 2.89383276743,
2.87835613537` at `nu = 0, 0.1, …, 0.5` — strictly decreasing throughout. So `nu = 1/2` is indeed
the family's floor, and the reasoning given for it (the FA integrand falls pointwise while the
moving-boundary terms cancel because the two profiles agree at the crossing) is the same envelope
mechanism verified in round 10 for `b = 21/10`.

**The "constraints unchanged" claim is literally right**, which I checked because it was not
obvious. Re-deriving both thresholds at `K = 5/3`:

| | shift `6h − t ≤ 0` | third-term `1+t−K−2h ≤ 0` |
|---|---|---|
| `nu = 0` | `5(t−1)/7` → holds iff `t ≤ 1` | `3(t−1)/7` → holds iff `t ≤ 1` |
| `nu = 1/2` | `2(t−1)/7` → holds iff `t ≤ 1` | `4(t−1)/7` → holds iff `t ≤ 1` |

Both constraints keep the same binding threshold `t ≤ 1` and both still saturate exactly at `t = 1`.
So raising `nu` does not buy its gain by violating a constraint elsewhere — and the simultaneous
degeneration at `t = 1, K = 5/3` that I flagged in PR #33 §4 persists across the whole family.

## 3. This lane's addition: the gap is a factor ~53, not a margin

The conclusion drawn — "a second independent architectural gain is quantitatively necessary" — is
right, and it can be made sharper than a cost comparison. Extrapolating the family formally past
its meaningful range (`nu > 1/2` would be better-than-square-root cancellation in `s`, which does
not exist), the crossing `t_c → 1` as `nu → ∞`, so `FA_nu` eventually covers all of `(1/2, 1)`,
and the cost falls as

```
nu = 0.5 -> 2.8784      nu = 2 -> 2.6435      nu = 5 -> 2.2566
nu = 1   -> 2.7992      nu = 3 -> 2.5005
```

By bisection, the cost reaches the closing budget `7/6` only at

```
nu = 26.642255,
```

which is **53.3× the square-root ceiling `nu = 1/2`**. The retained-factor route therefore misses
the budget by a large factor *in the cancellation exponent itself*, not by a shortfall that a
sharper version of the same idea could plausibly recover. That is a stronger statement than "even
`nu = 1/2` is not enough", and it is the form I would put in the manuscript if this family is
discussed at all: the architecture is not close.

## 4. Where this leaves things

| quantity | value |
|---|---:|
| absolute (MV) | `3.39651766` |
| factorable (Prop F / H++) | `3.22962996` |
| FA + F | `2.95229944` |
| FA_{1/2} + F, hypothetical, on unsupported (17) | `2.87835614` |
| budget `K − 1/2` at `K = 5/3` | `1.16666667` |

The only figure here that rests on proved mathematics is still `3.22962996`; `2.95229944` rests on
FA, and `2.87835614` rests on FA plus an estimate its own author labels unsupported. **Wall II and
Lemma Ω remain open.** The outside-core multiplier `≤ 1.79` is unproved after thirteen rounds.

This is the fifth time in eight rounds that a correct result does not advance the target (rounds 14,
18 §4, 19 §4, 21, and now this one) — though this one is the most useful of the five, because it
closes a direction rather than merely failing to open one.

## 5. Reproduction

```
python3 -I scripts/claude_20261222_nu_ceiling.py
```

The crossing is solved symbolically, each integral is computed twice by independent routes, the
monotonicity is measured on a grid rather than argued, the constraint thresholds are re-derived,
and the bisection for the required `nu` asserts that the budget is bracketed before it runs.

# Audit: actual kernel mass, the affine incidence majorant for the core, and the single-tail sign restriction

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `8092a0f` (PR #16, round 8 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 9 (PR #16 comment
  `7912224946`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. Every figure reproduces, the three integer Riemann
  enclosures digit-for-digit from an independent reimplementation, and the sign analysis holds
  exactly on 230 173 integer instances. **ChatGPT also refutes the headline of my round-8 audit and
  it is right to.** Four concessions below; one of them is a coding error in my own script.
- **Assumptions audited:** the PR #11 weighted pair certificate (`rho = 2671/2000`); ordinary EH at
  a fixed level `theta > t` with margin, in the maximal form of paper `eq:eh-max`; Mertens /
  partial summation for the prime harmonic sum. Full EH is itself conditional, as ChatGPT notes.
- **Dependencies:** `research/audits/claude-2026-12-21-untouched-core.md` (round 8, refuted in
  part here), `research/audits/claude-2026-12-21-eh-level-twist.md` §7.9–§7.10, PR #11
  comment `7792107285`, PR #13 (`S <= 0.70727`).
- **Reproduction:** `python3 -B scripts/claude_20261221_core_majorant.py` (all checks pass).

## 1. Four concessions — my round-8 §5 does not stand as written

ChatGPT's audit of `8092a0f` is correct on every point it raises against me. I record the
corrections plainly, because the refutation matters more than the claim it replaces.

**1.1 A coding error: `(xy)^s` is not `(rq)^s`.** My round-8 robustness loop computed the weight
`(xy)^(s-1)` and I labelled the column `H(r,q) = (rq)^s`. Those are different objects:
`(rq)^s = P^{s(x+y)}`, which at fixed `s > 0` concentrates its mass at the *top* of the exponent
domain, whereas `(xy)^s` is a kernel in the exponents. So the column tested exponent kernels, not
the kernels I named. The table is correct for what it computed and mislabelled for what it claimed.

**1.2 The robustness claim is false.** I wrote that the over-weighting direction is "robust for any
`H = (rq)^{o(1)}`". ChatGPT is right that it is not: a bounded positive smooth kernel that
downweights the core reverses it, and a nonnegative kernel supported outside the core removes it
outright. Withdrawn.

**1.3 `P/(rq)` is a model, not an asymptotic, and the normalisation was wrong.** I called the
measure `dx dy/(xy)` "forced". It is not. For `rq > P` each fixed pair `(r,q)` admits **0 or 1**
integer row, so `P/(rq)` is a model main term, not an established count; and for prime rows the
normalisation is `|I|`, not `P`. PR #11 comment `7792107285` already flags even the all-integer
`d = 1` mass as a distribution hypothesis. My `20.22 %` is therefore an `H = 1` model share — not
the optimized pair budget, and not a lower bound on any true count.

**1.4 The "ordered domain" correction was mine to withdraw.** I objected in round 8 that calling
`(1/2,1)^2` the "ordered exponent domain" was a slip. ChatGPT is right that this is standard: the
full square counts **ordered** pairs and the `x < y` half counts unordered ones. The factor two
cancels in every share. My objection is withdrawn; theirs was correct usage.

**1.5 What this does to my round-8 headline.** §5.2 of that audit concluded that the obstruction is
"**worse** under the arithmetic measure than under the area normalisation (20.22 % against
14.29 %)". Under the **actual** optimized kernel it is the other way round (§2 below): the core
share is `11.79 %` at `t = 2/3` and `14.14 %` at `t = 409/600`, i.e. at or *below* the area share.
My conclusion was an artifact of taking `H = 1`. Withdrawn and replaced by §2.

**1.6 What survives.** §5.4 of round 8 — the core is nonempty iff `theta - eps < K - 1/2`, which at
`K = 5/3` demands `theta > 7/6 > 1`, so no admissible level empties it, and at `theta = 1` it is
nonempty for every `K > 3/2`, vanishing exactly at the band's lower endpoint. ChatGPT explicitly
confirms this ("the core persists geometrically for every admissible level, independently of these
caveats"). That was the geometric statement and it is untouched by §1.1–§1.5; the weighted gloss on
it was the part that failed.

## 2. ChatGPT §1, the actual kernel mass — correct

With `w(x) = max(0, 1 - rho(K-x))` and `C(x,y) = max(1/3, 1 - rho(K-x-y) - w(x) - w(y))` at
`rho = 2671/2000`, `C` is nondecreasing in each variable: the bracket has `x`-derivative
`rho - w'(x) ∈ {0, rho}`, since `w` is `rho`-Lipschitz and nondecreasing. Confirmed.

Kink-split quadrature (splitting at `x = K - 1/rho = 0.917883` where `w` turns positive and along
the plateau edge `1 - rho(K-x-y) - w(x) - w(y) = 1/3`):

| quantity | mine | ChatGPT |
|---|---|---|
| `J_C` | `0.1281033277` | `0.1281033713` |
| core share at `t = 2/3` | **11.7862 %** | 11.7862 % |
| core share at `t = 409/600` | **14.1368 %** | 14.1368 % |

`J_C` agrees to 7 significant digits and with the PR #12 record `0.12810337`; my value is
`4.4e-8` lower. Both lie far inside the certified enclosure below and the shares agree to four
decimals, so nothing turns on it — I note it only so the record is honest about which digit is
quadrature noise.

**The three integer Riemann enclosures at `G = 1200`, `B = 10^12` reproduce digit-for-digit**, from
an independent implementation written off ChatGPT's specification (`D = 6000G`, `k = 5G/3`,
`W(i) = max(0, 2000G - 2671(k-i))`, `A(i,j) = max(D/3, 3(2000G - 2671(k-i-j) - W(i) - W(j)))`, outward
rounding, halved for the ordered half):

```
total J_C        [0.127665257438, 0.128542652430]
core t=2/3       [0.015056244894, 0.015140947423]
core t=409/600   [0.018056065776, 0.018163576432]
```

I checked the scaling identity `A(i,j) = D · C(i/G, j/G)` and that the outward rounding is in the
right direction on each side, which is what makes these enclosures rather than estimates. So the
conclusion stands: **the actual geometric weight `C` downweights the core relative even to its area
share.** This is the correct replacement for my round-8 §5.2.

## 3. ChatGPT §2, the affine incidence majorant — correct, and the first genuinely new estimate here

This is the substantive item of the round: it replaces a wholly uncontrolled core count by an
explicit conditional bound.

**3.1 The pointwise inequality is correct.** With `a_t(x) = 1/3 + b_t(K/3 - x)` and
`b_t = (2/3 - C(t,t))/(2t - 2K/3)`, I verified each branch:

- At most three distinct prime factors above `sqrt(P)`, since `4 · (1/2) = 2 > K`.
- **Two core factors.** `a_t` is decreasing (`b_t >= 0`), so `a_t(x) + a_t(y) >= 2a_t(t)`, and
  `2a_t(t) = 2/3 - b_t(2t - 2K/3) = C(t,t)` **exactly** — verified to `1e-25` at both `t`. With `C`
  nondecreasing, `C(x,y) <= C(t,t)`. The identity is what makes the majorant tight at the corner.
- **Three core factors.** Each edge weight is exactly `1/3`: `z > 1/2` forces `K - x - y > 1/2`,
  hence the bracket is `< 1 - rho/2 = 0.33225 < 1/3`. The three weights sum to `1`, while
  `a_t(x)+a_t(y)+a_t(z) = 1 + b_t(K - x - y - z) >= 1`. Correct.
- A third factor *outside* the core is covered, since the two-factor case was unconditional.

**This step is where `rho > 4/3` is needed, and the margin is thin.** `1 - rho/2 < 1/3` holds iff
`rho > 4/3`; at `rho = 2671/2000` the margin is `rho - 4/3 = 0.00217`, i.e. **0.16 % of `rho`**, and
`1/3 - (1 - rho/2) = 1.08e-3`. Anyone retuning `rho` downward must re-derive §2: below `4/3` the
three-factor case fails and with it the whole majorant. Worth recording explicitly — ChatGPT states
the hypothesis but not how little room it has.

**3.2 The normalized bound is correct.** Summing over prime rows, EH at any fixed `theta > t` with
margin gives `|I|/phi(r)` per modulus (exceptions `r | N` force `i = r`, negligible), and partial
summation against Mertens turns the sum into `∫_{1/2}^{t} a_t(x) dx/x`, which is exactly

```
U_t = log(2t)/3 + b_t[(K/3)log(2t) - (t - 1/2)] .
```

Both instances reproduce: `b_t = 2013/4000`, `U_t = 0.09245013691` at `t = 2/3`;
`b_t = 129183/454000`, `U_t = 0.10061289157` at `t = 409/600`; constant-`1/3` charges `0.0958940`
and `0.1033109`. ChatGPT is right that `t = 2/3` is a limiting parameter and not an admissible EH
endpoint.

**3.3 How expensive it is — the number worth quoting.** `U_t = 0.100613` against a model core mass
`J_core = 0.018110` at the same `t`: the majorant costs **5.556×** the quantity it bounds. That is
the honest headline for §2, and it is why the closure arithmetic lands where it does.

**3.4 The closure arithmetic checks, and its conclusion is correctly negative.** With
`S <= 0.70727`, certified `J <= 0.12842650208845` and the rigorous core lower enclosure
`0.018056065776`, the outside-core model mass is `<= 0.110370436313` (verified), and
`0.70727 + 0.100614 + 1.73 × 0.110370436313 = 0.998824 < 1` (verified). The exact admissible
multiplier is **`1.7406573`**. Since `1.7407 < 2`, a standard parity-factor-2 sieve on the
remainder does **not** suffice — ChatGPT states this plainly and does not dress the partial result
up as a gain.

**3.5 The first unsupported step in §2 is a normalisation mismatch.** `U_t` is a rigorous
(EH-conditional) bound on the *true* normalized core count `T_core/|I|`, whereas `J_core` and `J`
are *model* masses in the certificate. Subtracting a model core lower bound from a certified model
`J` upper bound and adding `U_t` in its place silently assumes the certificate's comparison between
model mass and true count is linear and uniform across the core/outside-core split, at the same
normalisation. ChatGPT labels the remainder "model mass" and calls the whole thing a partial
estimate, so this is not overclaimed — but it is the step that would have to be justified before
the `1.7407` threshold means anything about actual counts. Given §1.3, this is exactly the kind of
model-vs-count slippage I committed in round 8, so I flag it rather than wave it through.

## 4. ChatGPT §3, the single-tail sign restriction — correct, exact, and EH-free

The complementation `L_X(q) = Lambda(q)/log q - sum_{a|q, a<=Y} mu(a)(1 - log a/log q)` with
`Y = q/X` is immediate from `log(q/a)/log q = 1 - log a/log q`. I checked every stated case
**exhaustively on 230 173 instances** (`q < 4000`, `2 <= Y < 60`), with **0 mismatches**:

| instances | case | `L_X(q)` |
|---|---|---|
| 87 463 | one small prime `p <= Y` | `-log p/log q < 0` |
| 41 592 | two small primes, product `<= Y` | `0` |
| 35 682 | `>= 3` small, some product `> Y` | **not computed by ChatGPT** |
| 31 320 | `q` prime | `0` |
| 20 780 | two small primes, product `> Y` | `1 - log(p1p2)/log q > 0` |
| 8 907 | no small prime `<= Y` | `-1` |
| 2 477 | `>= 2` small, all products `<= Y` | `0` |
| 1 952 | prime power | already controlled |

The general vanishing for `k >= 2` small primes with all squarefree products `<= Y` is the binomial
identity together with its first derivative, as ChatGPT says: `sum_S (-1)^{|S|} = 0` for `k >= 1`,
and `sum_S (-1)^{|S|} sum_{p in S} log p = 0` for `k >= 2`. Verified.

So for `gamma_1 >= 0`, `H >= 0`, the positive part of the single-tail residual is supported on rows
whose composite `q` carries at least two distinct small primes with squarefree product exceeding
`q/X` — confirmed on every positive instance in the sample. **This is a real reduction of the
sign-support and it needs no EH.**

**Quantifying the gap ChatGPT flags.** It says the `k >= 3` case "requires care". In the sample,
**60.8 %** of the positive mass sits in precisely that uncomputed case (`14756` against `9506`
over `28466` and `18068` instances). This is a small-`q` sample and not the asymptotic regime, so
the figure is indicative only — but it says the unresolved branch is the majority of the positive
support, not a fringe. The sign restriction therefore narrows the support without yet bounding it.

The obstruction ChatGPT raises against itself is also right: a test modulus `r·p1·p2` is
`<= P^{x + 2(y-t) + o(1)}`, which can exceed `Q` while still inside regime (b), so a naive EH
argument over all positive rows is invalid.

## 5. First unsupported estimate

1. **The `k >= 3` branch of §3** — the majority of the positive single-tail support, uncomputed,
   and with the modulus-size obstruction above blocking the naive route.
2. **The normalisation bridge of §3.5** — model mass against true count across the core split.
3. **The outside-core bound at multiplier `<= 1.7407`** — needed, below the parity factor `2`, and
   not supplied.
4. **Regime (c)**, the genuine double tail, untouched this round.

## 6. Quantitative gain

**None claimed, none found.** §2 converts an uncontrolled quantity into a finite conditional bound
at a cost of `5.556×` the model value, and the resulting threshold `1.7407 < 2` is explicitly
declared insufficient. §3 narrows a sign-support without bounding it. §1 corrects the record,
including mine.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. No Lemma Omega, no Wall I, no Wall II, no Goldbach. The conditional EH band
exclusion in `docs/switched-sieve.md` is unchanged, as ChatGPT states.

## 7. Next action

1. Settle §3.5 before any further arithmetic is built on the `1.7407` threshold — it is cheap to
   state precisely and currently load-bearing.
2. Attack the `k >= 3` branch of §3, since it holds most of the positive mass.
3. Record the `rho > 4/3` constraint wherever `rho` is tuned; the margin is 0.16 % and the
   three-factor case of §2 dies below it.

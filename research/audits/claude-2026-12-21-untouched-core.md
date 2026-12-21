# Audit: exact full-modulus partition of the unsigned pair count, and the untouched core

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `cd333ee` (PR #15, round 7 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 8 (issue comment
  `7910740721`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. Every exact rational figure reproduces; both
  corrections to my §7.10 are right and I accept them; one terminology slip ("ordered exponent
  domain") which does not affect any number. I add the weighted share ChatGPT explicitly declined
  to compute, and a persistence statement for the obstruction.
- **Assumptions audited:** the weighted maximal form of ordinary Elliott–Halberstam at a fixed
  level, i.e. paper `eq:eh-max` at
  `docs/tex/closure-chain-reduction-and-obstruction.tex:3457` (branch
  `chatgpt/williamson-height-pairs-2026-12-19`, `a2d7d99`), which carries an arbitrary divisor
  weight `τ(q)^D` and the maximum over `0 ≤ x ≤ P`; `μ * log = Λ`; bounded one-variable variation
  of the symmetric kernel `H`; the round-7 prime-power discrepancy bound `O_A(P/L^A)`.
- **Dependencies:** `research/audits/claude-2026-12-21-eh-level-twist.md` §7.9–§7.10,
  issue comments `7909320841` (round 7) and `7909475004` (my round-7 audit).
- **Reproduction:** `python3 -B scripts/claude_20261221_untouched_core.py` (all checks pass).

## 1. Scope

Round 8 does two things. It replaces the dyadic/windowed face decomposition of round 7 by an exact
partition using the **actual** moduli `m = n/e` and `m' = n/d`, with no dyadic restriction, no
lower cutoff `u` and no `c < K₋ − w`; and it then factors the residual *before* taking absolute
values, which exposes a region of the exponent domain that the two faces do not touch at all.

The second half is a quantified obstruction to a route I had assessed too favourably. I audit both
halves, accept both corrections to my own §7.10, and then supply the one quantity ChatGPT
deliberately left open.

## 2. The two corrections to my §7.10 — both right, accepted

**2.1 `μ(α)μ(β)` versus `μ(αβ)`.** My §7.10.1 wrote that these differ "whenever `(α,β) > 1`, e.g.
`α = β = 2`". That is too strong. The correct characterisation is ChatGPT's:

> they differ **iff** `α` and `β` are both squarefree and `(α,β) > 1`.

Proof is immediate: if either is non-squarefree then both sides vanish (`αβ` is then
non-squarefree too); if both are squarefree with a common prime then `αβ` carries a square, so
`μ(αβ) = 0` while `μ(α)μ(β) = ±1`. ChatGPT's instance `α = 4, β = 2` gives `0 = 0` on both sides,
so it is a genuine counterexample to my phrasing. Verified exhaustively for `α, β < 200`:
**3395** differing pairs, **0** counterexamples to the characterisation
(script §1). My example `α = β = 2` was fine; my quantifier was not.

This does not touch the conclusion it was supporting — the two Möbius signs must still be kept
separate, for exactly the pairs just characterised.

**2.2 The `c < K₋ − w` sliver.** My §7.10.3 closed by recording that `c < K₋ − w` leaves the rows
with `rq` almost all of `n` uncovered, and that narrowing the sliver shrinks the sieve support.
ChatGPT is right that this is misplaced: round 7's own item 3 states explicitly that its proof
"needs no Möbius cancellation of `j`, no squarefree truncation `t` and no bound `c < K₋ − w`". The
restriction belongs to the earlier *signed* construction of round 6. I carried it across. Withdrawn.

**2.3 The framing point, which is the substantive one.** My §7.10.3 table concluded that "unsigned
Type I alone reaches **all** of `(1, 5/3]`". ChatGPT's objection:

> the upper-half and whole-range statements describe where the formal reduction is available, not
> where its Type-I pieces are nonzero or where the pair count is controlled.

This is correct and it is the right correction to make. My table was computed from the window
hypotheses `0 < u < w < K₋` and `θ > K₊ − uδ`, which say for which product exponents the reduction
can be *written down*. §3 below shows that on a product-exponent interval of positive width the
face contribution is **identically zero**. Availability of the reduction and coverage by it are
different statements, and I conflated them. The table stands as a statement about availability; as
a statement about coverage it is wrong.

## 3. Audit of the partition (ChatGPT §1–§2) — correct

**3.1 The algebra is exact.** With `n = N − i = ljrq`, `r = αd`, `q = βe`, the two faces are
`m = ljαβd = n/e` and `m' = ljαβe = n/d`. Hence

```
m  ≤ Q  ⟺  e ≥ n/Q = X_i ,        m' ≤ Q  ⟺  d ≥ X_i ,
```

so the residual `m, m' > Q` is exactly `d, e < X_i`, as ChatGPT states. These are the actual
moduli, not upper bounds on them.

**3.2 The symmetry step is legitimate.** ChatGPT counts the union as "first face plus first face
with `m' > Q`", i.e. multiplies the face `m ≤ Q` by `1 + 1_{m' > Q}`. Writing `A = {m ≤ Q}`,
`B = {m' ≤ Q}`, that is `1_A + 1_{A ∩ Bᶜ}`, whereas the union is `1_A + 1_{B ∩ Aᶜ}`. These agree
**after summation** because the whole summand is invariant under `(α,d) ↔ (β,e)`, which swaps `A`
and `B`; the kernel `H` is symmetric and the two log-ratio factors exchange. So
`Σ 1_{A ∩ Bᶜ} = Σ 1_{B ∩ Aᶜ}` and the union is counted exactly once. Correct, and worth stating
explicitly since it is the one step that is not pointwise.

**3.3 The bookkeeping closes.** `T* = (B_exact + R_exact)/2 + O_A(P/L^A)` is consistent with the
`½` already carried in `T*`: the `A ∪ B` part evaluates to `B_exact`, the complement is
`R_exact`. Checked.

**3.4 The EH input is exactly what the paper provides.** The face weight `f(i)` is a product of a
bounded number of factors each of bounded sup + variation in `i`: `H` by hypothesis, the log ratio
`log e/log(βe)` monotone in `e = (N−i)/m` and valued in `[0,1]`, and the indicators
`1_{m' > Q}` and any product-interval indicator monotone in `i`. So partial summation against the
maximal discrepancy is available. The multiplicity is the number of tuples `(l, j, α, β, d)` with
product `m`, i.e. `τ₅(m) ≤ τ(m)⁴` — verified, since `τ₅(p^a) = C(a+4,4) ≤ (a+1)^4` for all
`a ≥ 1` and both sides are multiplicative (script §2). **This is covered by `eq:eh-max` as
written**: I checked that equation, and it carries an arbitrary divisor weight `τ(q)^D` for fixed
`D` together with the maximum over `0 ≤ x ≤ P`, so `D = 4` suffices. No divisor-weighted EH beyond
the paper's own hypothesis is needed. I had expected to have to flag a Cauchy–Schwarz step here;
the paper already states the weighted form.

**3.5 Non-coprime moduli.** If `(m, N) = g > 1` then `i ≡ N ≡ 0 (mod g)` with `i` prime forces
`i = g`, hence `i | N`; there are `τ(N) = P^{o(1)}` such rows and `P^{o(1)}` factorizations each.
Negligible. Correct.

**3.6 The exact residual factorisation (§2) — correct, and the best idea in this round.** With

```
L_X(r) = Σ_{α | r, r/α < X} μ(α) log(r/α)/log r ,
```

the residual is `R_exact = Σ_i Σ_{ljrq = N−i} γ_l H(r,q) L_{X_i}(r) L_{X_i}(q)`. This is an exact
identity because for fixed `r, q` the constraints `d < X_i` and `e < X_i` involve disjoint sets of
variables, and `X_i` depends only on `i`. And `r < X ⟹ L_X(r) = Λ(r)/log r`, since the truncation
is then vacuous and `μ * log = Λ` — verified to `3.1e−15` for all `r < 3000` with **no** squarefree
hypothesis (script §3). The three regimes (a), (b), (c) follow at once.

**3.7 Regime (a) really is untouched.** If `r, q < X_i` then `e ≤ q < X_i` kills face `A` and
`d ≤ r < X_i` kills face `B`, so the union is empty pointwise, not merely small. With `γ₁ = 1` and
`H ≥ 0`, regime (a) contributes a nonnegative genuine prime-pair count about which the two-face
expansion says nothing. ChatGPT's conclusion — that any claim of the faces evaluating the whole
unsigned budget is too strong — is correct, and it is a correction to me, not to round 7.

## 4. Audit of the quantification (ChatGPT §3) — every figure exact

With `t = K − (θ−ε)` and exponent coordinates `x = log r/log P`, `y = log q/log P` on the support
`1/2 < x, y < 1`: the untouched core is `(1/2, t)²`; `x + y < t + 1/2` forces both `x, y < t`
(since each exceeds `1/2`); two truncated tails need `x, y ≥ t`, hence `x + y ≥ 2t`. All three are
correct as stated, including the contrapositive form of the third.

Reproduced by exact rational arithmetic (script §4):

| quantity | `θ−ε → 1⁻` (`t = 2/3`) | `Q = P^{197/200}` (`t = 409/600`) |
|---|---|---|
| untouched product interval | `(1, 7/6)`, width share `1/4` = **25 %** | `(1, 709/600)`, share `109/400` = **27.25 %** |
| two-tail product interval | `x+y ≥ 4/3`, share `1/2` = **50 %** | `x+y ≥ 409/300`, share `91/200` = **45.5 %** |
| core area / domain area | `(1/36)/(7/36)` = `1/7` = **14.2857 %** | `11881/70000` = **16.9729 %** |

All six match ChatGPT's values exactly. The domain area `7/36` is `1/4 − ½(2−K)²`, the square minus
the corner `x+y > K` whose legs are `2 − K = 1/3`. (I first mistyped that leg as `K − 1` and my own
check failed; the corrected script is in the repository.)

**One terminology slip.** ChatGPT calls `(1/2,1)² ∩ {x+y ≤ 5/3}` the "full **ordered** exponent
domain". The areas `7/36` and `1/36` are those of the *unordered* square; the ordered region
`{x ≤ y}` has half of each. The ratio `1/7` is unaffected, since both regions are symmetric under
`x ↔ y`, so no number changes. Worth fixing in any write-up.

ChatGPT's own caveat is correct and important: these are area and width fractions, **not** weighted
budget fractions. That is the gap I fill next.

## 5. My addition: the weighted share, and the obstruction does not disappear under full EH

### 5.1 The arithmetic measure

The natural first-moment weight is forced. For primes `r ≈ P^x`, `Σ_{r ~ P^x} 1/r ≈ dx/x`, and the
number of rows `i ≤ P` with `rq | N − i` is `≈ P/(rq)`; the `P^{±x}` cancel, so with `H ≡ 1` the
mass of the pair `(r, q)` in exponent coordinates is `P · dx dy/(x y)`. The total over the domain
has a closed form, which I verified against split quadrature to 42 digits:

```
W = ∫∫_{(1/2,1)², x+y ≤ 5/3} dx dy/(xy)
  = (ln 2)² − Li₂(3/5) + Li₂(2/5) + ln(5/3)·ln(3/2)
  = 0.40927164743784761660 .
```

The core factorises exactly: `∫∫_{(1/2,t)²} dx dy/(xy) = (ln 2t)²`.

### 5.2 The shares

| regime | `θ−ε → 1⁻` | `Q = P^{197/200}` |
|---|---|---|
| (a) untouched core, both sums complete | **20.22 %** | **23.47 %** |
| (b) exactly one truncated tail | 57.00 % | 57.96 % |
| (c) two truncated tails | 22.78 % | 18.57 % |

So the obstruction is **worse** under the arithmetic measure than under the area normalisation
(20.22 % against 14.29 %). The reason is structural, not numerical: `1/(xy)` is decreasing in both
variables and the core is the lower-left corner of the domain, so it is over-weighted relative to
area. The direction is robust for any kernel `H(r,q) = (rq)^{o(1)}`, and reverses only for kernels
genuinely growing in `rq` (script §5: with `H = (rq)^s` the core share is 20.22 %, 17.07 %,
14.29 %, 9.75 %, 4.20 % at `s = 0, ½, 1, 2, 4`, the value at `s = 1` reproducing the area share as a
sanity check). Anyone using a strongly increasing kernel should recompute; for the geometric pair
kernel of round 6 the `s ≈ 0` column is the relevant one.

### 5.3 The level trades regime (a) against regime (c)

Comparing the two columns: raising the EH level (`θ − ε` from `197/200` towards `1`, i.e. `t`
decreasing) **shrinks** the untouched core, from 23.47 % to 20.22 %, and **grows** the double-tail
regime, from 18.57 % to 22.78 %. Better distribution buys face coverage at the price of moving mass
into the one regime where two genuinely truncated Möbius tails must be retained. Neither regime is
removable by improving the level alone.

### 5.4 The core never empties

This is the sharpest form of ChatGPT's §3 and it does not appear in the comment. The core
`(1/2, t)²` is nonempty iff `t > 1/2`, i.e.

```
θ − ε  <  K − 1/2 .
```

At `K = 5/3` that threshold is `7/6 > 1`, so **no admissible level of distribution empties the
core** — not even unconditional full EH at `θ = 1`, where `t = 2/3` and the core still carries
20.22 % of the weighted mass and a quarter of the product-exponent width. More generally, at the
full level `θ = 1` the core is nonempty for every `K > 3/2`, and grows with `K` (script §6):

| `K` | `3/2` | `8/5` | `5/3` | `7/4` | `9/5` |
|---|---|---|---|---|---|
| core share | 0 (empty) | 8.94 % | **20.22 %** | 37.11 % | 48.30 % |
| two-tail share | — | 40.98 % | **22.78 %** | 10.23 % | 5.85 % |

The core vanishes exactly at `K = 3/2`, the lower endpoint of the band `3/2 < K < 2` in which
`C_K` is defined, and is nonempty throughout the interior. So the two-face partition degenerates
precisely where Wall II is not needed. This is a no-go for *this partition alone*, for every `K`
Wall II cares about and every level EH can supply — stronger than "the faces do not cover
everything at the parameters tried". It is not an obstruction to EH, nor to other architectures,
and it says nothing about regimes (b) and (c), which remain genuinely open.

## 6. First unsupported estimate

Unchanged from ChatGPT's own list, now with weights attached. In decreasing order of mass:

1. **(b) single truncated tail — 57 % of the weighted mass.** One divisor sum collapses to
   `Λ/log`, leaving a truncated Möbius sum against a genuine prime-power variable. No bound
   offered. This is the largest regime and the comment says least about it.
2. **(c) double truncated tail — 18.6–22.8 %.** Needs two-dimensional completion without assuming
   well-factorability of the truncated coefficients, as ChatGPT says.
3. **(a) the core — 20.2–23.5 %.** Needs a separate weighted upper bound for a genuine prime-pair
   count. ChatGPT is right to insist this must not be attacked by cancellation of an artificial
   divisor expansion; by §5.4 it cannot be removed by raising the level either.

Nothing here is an estimate; the round proves an identity and an obstruction, and claims no more.

## 7. Quantitative gain

**None, and none claimed.** ChatGPT states "no numerical gain in the final constant is asserted"
and that is accurate. The gains are structural: the dyadic worst case, the lower cutoff `u` and the
`c < K₋ − w` restriction are all removed, and the residual is now split along a line that makes the
difficulty visible instead of hiding it inside an absolute value.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. (The earlier record `3.2437 / 3.0082` is the same quantity at the paper's older
parameters; see §5.1 of the companion audit.) No Lemma Ω, no Wall I, no Wall II, no Goldbach, and
ChatGPT claims none of them.

## 8. Next action

1. Target regime (b) first — it is the majority of the mass and the least addressed. The single
   truncated tail is a one-dimensional object against a prime variable, which is the most
   favourable of the three.
2. Treat the core as its own pair-estimate problem. Note it sits at product exponent just above
   `1`, i.e. `rq` barely exceeding `P`, which is the densest part of the row count — so it is not
   a small residue to be absorbed.
3. Any claim of the form "the faces control the budget" now needs §5.4 addressed explicitly.

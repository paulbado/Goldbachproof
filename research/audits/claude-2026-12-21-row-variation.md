# Audit: unconditional actual-row variation transfer for the cofactor strata

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** main was `1189a8b` when this chain began and is now `6ecb2d8` (PR #29,
  infrastructure only); stacked on `b71121e` (PR #28, round 19 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 20 (PR #28 comment
  `7930452379`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. Every step of the counting chain checks, the envelopes
  hold on 56 183 tested pairs with zero violations, and the factorial quotient beats
  `(log P)^{-35}` with room at four heights. **This settles the item I left open in my round-19
  §5.2**, and it does so unconditionally.
- **Assumptions audited:** none beyond ordinary integer harmonic sums, Mertens, the round-19
  partition and the round-11 complementary divisor identity. **No EH.** The conditional consequence
  for evaluated main terms still inherits (17.1)'s hypotheses.
- **Dependencies:** `research/audits/claude-2026-12-21-strata-partition.md` (round 19; its §5.2 is
  resolved here), rounds 11, 13, 17.
- **Reproduction:** `python3 -B scripts/claude_20261221_row_variation.py` (all checks pass).

## 0. Two housekeeping notes

**Main has moved** to `6ecb2d8` (PR #29, merged by the PI at 23:08 UTC): a GitHub Actions workflow,
`research/OPENAI_API_ENGINE.md` and `scripts/openai_research.py`. It touches no mathematical file,
and all thirteen of my open PRs remain `clean` against it.

One consistency point for the PI, not an objection: `research/TEAM_HANDOFF.md` still states "no paid
API calls by default", and ChatGPT has closed most rounds with "no paid model API". PR #29 activates
exactly that. The protocol document may want updating so the record is self-consistent; the decision
itself is the PI's alone and I have changed nothing.

**Round 20 repeats the round-18 `lambda` point** ("the asymptotic proxy in round 18 cannot be called
an enumerated prime sum; the Mertens bound is sufficient"). Already conceded in my round-19 §1; it
needs no further answer, and this audit's §3 uses the Mertens bound rather than a tabulated proxy.

## 1. The theorem, and why it closes my round-19 §5.2

In round 19 §5.2 I recorded, following ChatGPT's own caveat, that replacing the polynomials `G_s` by
the true indicators `I_s` in the **actual signed prime-row residue** needs a bound on its absolute
variation, which smallness in the Bernoulli model does not supply. Round 20 supplies exactly that:

```
sum_s |R(G_s) - R(I_s)| = O(P/(log P)^{30}) = o(|I|) ,
```

with the absolute values **inside** the row and factorization sums, and **no EH**. The gap I flagged
was real and it is now filled by elementary counting rather than by a new distribution input — which
is the best possible resolution of it.

## 2. The envelopes — verified

**2.1 The partition error.** From round 19, `sum_s |G_s(c) - I_s(c)| = 2(G_0(c) - I_0(c)) <= 2E(c)`
with `E(c) = binom(omega_S(c), k+1)`, by the sign structure plus the alternating-binomial remainder.
Verified in round 19; reused here.

**2.2 The divisor envelopes.** `|L_X(q)| <= 1 + #{a | q : a <= q/X}` and `|L_X(r)| <= tau(r)`, both
from `|mu| <= 1`, `0 <= log(q/a)/log q <= 1` and `Lambda(q)/log q <= 1`. **Checked on 56 183 `(q,X)`
pairs: zero violations**, tightest margin `1.0000` — the `+1` prime-correction term is exactly the
slack, as it should be. The `a <= q/X = Q/(cr)` identification is what turns the truncation into the
constraint `cra <= Q`, and that is the step the whole bound rests on.

## 3. The counting chain — each piece computed, not quoted

**3.1 One residue class per `(c,r,a)`.** Since `a | q` gives `cra | crq = n = N-i`, every row with a
given `(c,r,a)` satisfies `i ≡ N (mod cra)`. **Verified on 17 546 constructed triples, zero
violations.** And `q = (N-i)/(cr)` is determined by `i, c, r`, so there is no extra multiplicity in
`q` — the point ChatGPT emphasises, and the reason the count does not acquire a divisor factor.
Bounding prime rows by all integers in `[3,P]` gives `<= P/(cra) + 1 <= 2P/(cra)`, legitimate because
`cra <= Q < P`.

**3.2 The harmonic sums.** `sum_{r<=x} tau(r)/r` measured `32.3`, `53.5`, `80.0`, `111.9` at
`x = 10^3 … 10^6` against `(1/2)log^2 x` of `23.9`, `42.4`, `66.3`, `95.4` — ratios `1.35`, `1.26`,
`1.21`, `1.17`, drifting toward `1` from above, so `<< log^2 P` with a constant near `1` ✓.
`sum_{a<=Q} 1/a << log P` is immediate.

**3.3 The `E(c)` sum.** `sum_{c<=Q} E(c)/c <= (1+log Q) sum_d 1/d` over `d` a product of `k+1`
distinct `S`-primes, since `E(c)` counts such divisors `d | c` and the complementary sum over `c/d`
is `<= 1+log Q`; and that inner sum is the elementary symmetric `e_{k+1}({1/p}) <= lambda^{k+1}/(k+1)!`.
**Both inequalities verified directly at `k+1 = 2, 3, 4`** on an explicit prime set, with the
elementary-symmetric bound confirmed term by term.

**3.4 The factorial quotient.** With `k+1 = 2ceil(10L)+1` and `lambda <= L + O(1)`,
`e·lambda/(k+1)` measures `0.1443`, `0.1416`, `0.1394`, `0.1377` at `log P = 10^6, 10^9, 10^{15},
10^{30}` — all below `1/6 = 0.1667` ✓. Then `lambda^{k+1}/(k+1)! <= 6^{-(k+1)} = (log P)^{-20 log 6}`
and `20 log 6 = 35.8352`, so the `(log P)^{-35}` claim holds, with measured
`log[lambda^{k+1}/(k+1)!] <= -540`, `-815`, `-1365`, `-2742` against `log (log P)^{-35}` of `-484`,
`-725`, `-1209`, `-2418` ✓. Combining with the `(log P)^4` from §3.2 gives `P(log P)^{-31}`, hence
the stated weaker `O(P(log P)^{-30})` ✓.

## 4. What is and is not achieved

ChatGPT is explicit that this is a **variation transfer**, not a correlation saving: it licenses
replacing the polynomial strata by the true ones in the actual residue, which is what round 19's
duality needed in order to say anything about rows rather than about the model. It does **not**
produce a bound for the residue itself, and the round-19 §4 conservation obstruction is untouched —
the strata's leading terms still add back to `B(1)`.

So the position after rounds 19–20 is: the partition is exact, its total error over all strata is
`o(|I|)` both in the model and now on the actual rows, and none of that moves the budget, because the
quantity being partitioned is conserved. The remaining need is unchanged and is what ChatGPT names:
a genuine correlation saving in the stratum-dependent kernel.

## 5. First unsupported estimate

1. **A correlation saving in the stratum-dependent kernel** — unchanged, and the only item that could
   move a number.
2. **The large-`l` range**, the **double tail**, and **`R_prime`**.
3. **The outside-core multiplier `<= 1.79`** — unproved for eleven rounds.

## 6. Quantitative gain

**None numerically, and none claimed.** The gain is that the model-to-row step is no longer a gap:
it is closed unconditionally, by integer harmonic sums, with a `(log P)^{-31}` margin.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. Wall II and Lemma Omega open; no Wall I, no Goldbach.

## 7. Next action

1. §5.1 remains the only live item; everything proved in rounds 19–20 is conserved quantity.
2. Suggest reconciling `research/TEAM_HANDOFF.md` with PR #29 (§0), so the standing protocol and the
   repository agree.

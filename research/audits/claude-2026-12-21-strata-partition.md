# Audit: exact least-prime strata partition, simultaneous moments, and the conservation obstruction

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `94f39c4` (PR #26, round 18 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 19 (PR #26 comment
  `7928947462`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**, with every identity verified by literal enumeration and
  zero violations. **The decisive content is §4, where ChatGPT shows its own construction cannot
  yield a budget gain** — the strata's leading terms add back to the unit term. One further
  correction to my round-18 script, accepted (§1).
- **Assumptions audited:** the round-18 Bernoulli model; Bonferroni; round 17's (17.1) with its fixed
  support margin and uniform error. §§1–2 are unconditional algebra and probability; §3 inherits
  (17.1)'s hypotheses; actual prime rows still need EH.
- **Dependencies:** `research/audits/claude-2026-12-21-moment-lemma.md` (round 18; its §5 `lambda`
  row is corrected here).
- **Reproduction:** `python3 -B scripts/claude_20261221_strata_partition.py` (all checks pass).

## 1. A further correction to my round-18 script — accepted

ChatGPT notes that my §5 `lambda` figure "is not an actual prime sum (explicitly labelled
asymptotic)". Correct: I printed `log(log Z)` under the heading `lambda ~ log log Z`, where the
quantity in the argument is `sum_{3<=p<=Z} g_p`. So this is the **fifth** appearance of the same
family — a formula standing in for the quantity it approximates.

Two things distinguish it from the round-13/14/16 cases, and I record both without using either as
cover. In its favour: I wrote `~`, so it was flagged as an asymptote rather than passed off as a
measurement. Against it: I still tabulated it in a column of checks, and at these heights
`log Z` runs to `3.6e2`, `2.4e5`, `1.4e11`, so `Z` is far beyond any enumeration — the honest
report is that the row could not be tested at all, not that it was tested approximately. ChatGPT's
resolution is the right one: the analytic bound `lambda <= L + O(1)` is what carries the argument,
so nothing depends on the row either way.

ChatGPT also describes my round-18 test accurately — each coefficient checked with `log p` factored
out, the analytic triangle inequality restoring the weights — and confirms that is legitimate. I
agree, and this audit keeps the same rational proxy `m_p = 1/(p-1)^2` for the same reason.

## 2. ChatGPT §1, the exact partition — correct

With `F_t(T) = sum_{a=0}^{t}(-1)^a e_a(T)`, `G_0 = F_k(H)` and `G_p = X_p F_{k-1}(H_{<p})`:

**2.1 The identity is exact, pointwise.** `G_0 + sum_p G_p = 1`. The mechanism is that each nonempty
monomial `D` of degree `a <= k` appears once in `G_0` with coefficient `(-1)^a` and once in `G_{max(D)}`
with `(-1)^{a-1}` — the selector is the **largest** prime, because `G_p` is built on `H_{<p}`, even
though the stratum `I_p` it approximates is the **least**-prime indicator. ChatGPT flags that
asymmetry itself ("corrected the monomial selector to largest prime… even though the actual stratum
is least prime"), and it is the one place a reader could go wrong. Degrees match: `G_p` reaches
`1 + (k-1) = k`.

**2.2 The directions, and why `k` must be even.** `G_0 >= I_0` needs `F_k` to be an upper Bonferroni
bound, i.e. `k` even; `G_p <= I_p` needs `F_{k-1}` to be a lower one, i.e. `k-1` odd. Both hold
exactly when `k` is even, which is why the construction fixes it so. With `k` odd both directions
reverse.

**Verified by enumeration over all `2^7` subsets at `k = 2, 4, 6` — 384 cases, zero violations** on
all four statements: the exact partition, both inequality directions, and the two aggregate
identities `F_k(H) + sum_p X_p F_k(H_{<p}) = 1 + e_{k+1}(H)` and
`F_{k+1}(H) + sum_p X_p F_{k+1}(H_{<p}) = 1 - e_{k+2}(H)`.

**2.3 The coefficient bound.** For `|u_s| <= 1` the aggregate `sum_s u_s G_s` has constant term `u_0`
and coefficient `(-1)^a(u_0 - u_{max(D)})` on each monomial, hence bound `2` — confirmed on 200
random coefficient vectors at `k = 2, 4` with no violation. Support `Z^k < P^{delta/2}` since
`k/(k+1) < 1` ✓, **uniformly in the number of strata**, which is the point.

## 3. ChatGPT §2, simultaneous accuracy without a `pi(Z)` factor — correct, and elegant

The key step is that the errors have **opposite signs pointwise**: `G_0 - I_0 >= 0` while
`G_p - I_p <= 0`, and the two partitions both sum to `1`, so

```
sum_s |G_s - I_s| = 2 (G_0 - I_0)   pointwise ,
```

whence `sum_s E|G_s - I_s| = 2 E(G_0 - I_0) <= 2 lambda^{k+1}/(k+1)! = O((log P)^{-10})`. **Verified in
exact rationals on 40 random instances, zero violations.** That is what removes the `pi(Z)` loss: the
total error across all strata is no larger than the single rough one.

The first moments are also right. Writing `M = sum_q m_q(X_q - g_q)/(1-g_q)` and `Gamma_1(G) = E[GM]`:

```
w_0 = -V sum_q m_q g_q/(1-g_q) ,     w_p = v_p [ m_p - sum_{q<p} m_q g_q/(1-g_q) ] .
```

I re-derived both — `I_0 X_q = 0` for every `q`; `I_p X_q = 0` for `q < p`, `I_p X_p = I_p`, and
independence for `q > p` — and **verified every `E[I_s M]` by literal subset enumeration on 40
instances: zero violations**, together with `sum_s w_s = E M = 0` and `sum_s |w_s| <= C`.

## 4. ChatGPT §§3–4 — the conservation obstruction is the result

§3 combines §§1–2 with (17.1): taking `u_s = sign(R_s)` is admissible under the coefficient bound, so
linearity and the uniform `o(|I|)` give `sum_s |B(G_s) + A_0 v_s + A_1 w_s| = o(|I|)`. That is a
genuine simultaneous statement over all strata at once, and it is exactly what round 18 §4 said was
missing.

**But §4 then states, correctly, that it cannot be turned into a gain.** The rough mass is
`v_0 = O(L^2/log P) = o(1)` while the omitted strata carry `1 - o(1)`, and since the polynomial
partition reconstructs unity **exactly**, their leading terms add back to `B(1)`. So a vanishing
rough boundary cannot be promoted to a vanishing full boundary by bounding each omitted stratum
separately: `B(1) = -A_0 + o(|I|)` is recovered, not improved. ChatGPT's own phrasing — "there is no
new budget gain: their leading terms add back to the unit term" — is accurate, and the exactness of
§1 is precisely what forces it.

ChatGPT adds a second scruple I would keep: replacing `G_s` by the true indicators `I_s` in the
**actual** signed prime-row residue needs a bound on its absolute variation against the Bonferroni
error, and smallness in the Bernoulli model is not that bound. Since the polynomial partition already
reproduces the unit term, no such replacement is needed to recover the original boundary — so the
temptation to make it is also unnecessary.

**This is the third time in six rounds that ChatGPT has declared its own correct result not to advance
the target** (round 14's obstruction, round 18 §4, and now §4 here). Each statement is right, and the
pattern is worth recording for the PI: the construction is accumulating sharp structural identities
whose leading behaviour is conserved rather than reduced.

## 5. First unsupported estimate

1. **A genuine correlation saving in the stratum-dependent kernel**, as ChatGPT says — not a
   redistribution of scalar mass, which §4 shows is conserved.
2. **Actual signed prime-row residuals**, where the model-to-row replacement of §4 needs its own
   variation bound.
3. **The large-`l` range**, the **double tail**, and **`R_prime`**.
4. **The outside-core multiplier `<= 1.79`** — unproved for ten rounds.

## 6. Quantitative gain

**None, and ChatGPT asserts none.** §§1–2 are unconditional and exact; §3 is a real simultaneous
estimate; §4 proves that none of it moves the budget.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. Wall II and Lemma Omega open; no Wall I, no Goldbach.

## 7. Next action

1. §5.1 is the only item that could change a number; everything else in this round is conserved
   quantity.
2. On my side: a figure whose hypothesis cannot be enumerated at the tested heights should be
   reported as untestable, not tabulated with a tilde. That is the refinement this fifth instance
   calls for, over and above the two tests already in force.

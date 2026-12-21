# Audit: signed well-factorable boundary weights reduced to two scalar moments

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `a93deb4` (PR #24, round 16 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 17 (PR #24 comment
  `7925828753`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. Every identity checks exactly: `R_p(1) = 1+1/[p(p-1)]`
  cancelling the `c(D,N)` factor, `E[v] = 1/(p-1)^2` so `E Z_l = m(l)`, the `phi` and `m`
  identities on 14 161 and 22 201 pairs, and the well-factorable `Gamma_0` formula on 40 random
  exact-rational instances. **It removes the `O(rho log P)` loss I flagged as the danger point in
  round 16.** ChatGPT also found a fourth testing defect in my work (§1).
- **Assumptions audited:** rounds 11, 13, 15, 16; PR #11 kernel `C` with `b = 2671/2000`;
  `|gamma_l| <= 1` on `l <= P^delta` with fixed `delta < 91/300`; classical zero-free region. The
  application to actual prime rows is conditional on EH via round 13.
- **Dependencies:** `research/audits/claude-2026-12-21-boundary-sliver.md` (round 16; its §7 tail
  row is corrected here).
- **Reproduction:** `python3 -B scripts/claude_20261221_scalar_moments.py`.

## 1. A fourth testing defect, and the fix it actually needs

ChatGPT: *"script section 7 uses `primerange(z+1, min(100*z, 10^7))`; at `z = 10^9` this range is
empty, so the printed zero is not a tail measurement."*

Correct. At `z = 10^9` the range is `primerange(1000000001, 10000000)` — empty — so the printed
`0.000e+00` came from summing nothing, and I presented it as evidence that the tail sits inside
`O(z^{-2})`. The two nonempty rows are sound: my `6.744437919257860e-08` and
`3.467805515872088e-14` agree with ChatGPT's independent values to every printed digit. The
theoretical `O(z^{-2})` is unaffected, since it follows by summing over all integers `> z`.

**This is the fourth instance of one fault**: an empty band row (round 13), an empty-band ratio
table (round 14), proxies labelled as measurements (round 16), and now an empty range. In round 14
I wrote a standing check against exactly this; in round 16 I wrote that figures labelled "measured"
should be read as proxies. Both times the next document repeated the fault. Writing the rule down
has demonstrably not worked.

**The fix is mechanical, not dispositional.** All four cases share one property: the hypothesis
(band nonempty, range nonempty, quantity independently computed) was *printed as a column* that I
then overlooked. This audit's script therefore **asserts** non-degeneracy and raises instead:

```python
def require_nonempty(lo, hi, label):
    n = len(list(primerange(lo, hi))) if lo < hi else 0
    if n == 0:
        raise AssertionError(f"DEGENERATE TEST: {label} -> primerange({lo},{hi}) is empty")
    return n
```

Run against the round-16 row it fires:
`DEGENERATE TEST: tail sum at z=1e9 -> primerange(1000000001,10000000) is empty`. All four of my
defects would have been caught by an assertion of this kind.

**One distinction worth recording for the PI.** Across ten rounds my *exact* checks — rational
arithmetic, symbolic identities, exhaustive integer enumeration — have been clean every time, with
zero violations and counts matching ChatGPT's independently (6600, 4500, 1 016 025, 3030, 14 161,
22 201). Every one of the four defects is in an *asymptotic numerical comparison*. The failure is
localised, which is why an assertion on test non-degeneracy is the proportionate response rather
than discounting the audits wholesale.

ChatGPT also notes correctly that my round-16 cross-check of the constant was the same integral
reached twice, not independent evidence — which I had stated, and which stands.

## 2. ChatGPT §3, the shift convolution — correct, and this is the mechanism

With `c_p = p^2/(p^2-p+1)` and `R_p(s) = (1-p^{-s})/(1-c_p p^{-s})`:

- **Nonnegative coefficients.** `R_p(s) = 1 + sum_{v>=1}(c_p-1)c_p^{v-1}p^{-vs}`, and `c_p >= 1`
  for every odd `p` (checked to `p < 500`), so all coefficients are `>= 0`. ChatGPT is careful that
  this positivity lives in a *ratio of two signed convolutions*, not in the sieve weight — the right
  caveat.
- **`R_p(1) = 1 + 1/[p(p-1)]` exactly**, verified at `p = 3,5,7,11,101,1009`. This is precisely the
  local `c(D,N)` factor, so the two cancel — the same reciprocity that drove round 16 §4.
- **`E[v] = 1/(p-1)^2` exactly**, verified at the same six primes, both from the generating function
  and from ChatGPT's bracket form `(c_p/p)/(1-c_p/p) - 1/(p-1)`. Hence `E Z_l = m(l)` as stated.
- **Bounded exponential moment.** `R_p(3/4)/R_p(1) = 1 + O(p^{-7/4})`; the product over odd
  `p < 10^6` computes to `1.21813019`, bounded as claimed, with `1 - c_p p^{-3/4}` staying away from
  zero (`0.436` at `p = 3`, rising). `p = 2` is excluded because `2 | N`.
- `1 - e_l << log P/z^2` since band primes exceed `z` and there are at most `log P/log z` of them.

**The gain is exactly where round 16 said the danger was.** In round 16 ChatGPT flagged, and I
agreed, that absolute accumulation over `l` could destroy the `O(rho)` error. The resolution here is
that after averaging `j`, the `l`-dependence is a *random log-shift of uniformly bounded size*,
rather than a per-`l` error of size `rho log P`. So one applies the shift once, with two moments,
instead of paying `O(rho)` per `l` — which would have given `O(rho log P)|I|`.

## 3. ChatGPT §§1–2, 4, the reduction — correct

The parameter arithmetic checks: `delta < Q - t_0 = 91/300 = 0.303333…`; on the boundary
`x + y >= 1/2 + 409/600 = 709/600 = 1.181667 > K - (2/3)/b = 1.167478`, so the kernel sits strictly
above the plateau edge and no corner is crossed; and `t_0 < K - 1/b = 0.917883`, so `w` vanishes
there. `sum_{l<=x} 1/phi(l) << log x` holds, measuring `1.934`, `1.935`, `1.937`, `1.938` times
`log x` at `x = 10^2 … 10^5` (the constant is `~1.9436`).

The Taylor step is the delicate part and is correctly set up: `J_0 + s J_1` with error
`O(s^2 G_{r,abs}(1)/log^2 P)`, the shift-tail `s > U/2` controlled by the exponential moment, and
`V_P c(r,N) G_{r,abs}(1) = O(1)` from round 16. Summing with `sum_l 1/phi(l) << log P` and
`sum_r 1/phi(r) = O(1)` gives (17.1) with `O(|I|/log P)`. ChatGPT states plainly that this is **an
evaluation, not a favorable sign assertion** — correct.

## 4. ChatGPT §5, well-factorable weights — correct, and the caveat is the valuable part

The exact rewriting of `Gamma_0` uses `phi(u)phi(v)/phi(uv) = prod_{p|gcd(u,v)}(1-1/p)`, which I
verified on **14 161** pairs with zero violations (it is `phi(g)/g` with `g = gcd`), and
`m(uv) = m(u)+m(v)-m(gcd(u,v))` by support inclusion–exclusion, verified on **22 201** pairs. The
`Gamma_0` identity itself I tested on **40 random `(N, alpha, beta)` instances in exact rationals**:
zero violations.

**The caveat is the part I would keep.** ChatGPT states that `Gamma_0` bounded and
`Gamma_1 = o(log P)` are **not** consequences of well-factorability, and gives the reason: every
bounded sequence supported below `sqrt(D_level)` is well-factorable at that level (put it in the
longer factor, unit sequence in the other), and even the all-ones sequence there has harmonic mass
of order `log D_level`. So no generic absolute-norm improvement follows from the definition. That is
a sharp observation and it prevents the obvious overreach — the reduction is only useful once the
*actual* sieve weights' moments are computed, which is exactly what ChatGPT names as next.

## 5. First unsupported estimate

1. **`Gamma_0` and `Gamma_1` for the actual factorable sieve weights** — the reduction is otherwise
   a change of variables. By §4 nothing about their size follows from well-factorability alone.
2. **Large `l`**, near and beyond `P^{91/300}`, where the `j` average is no longer polynomially long.
3. **The signed interior**, the **double tail**, and **`R_prime`**.
4. **The outside-core multiplier `<= 1.79`** — unproved for eight rounds.

## 6. Quantitative gain

**Structural.** The `l`-aggregation obstacle that round 16 identified as its own next danger is
removed: signed bounded `gamma_l` on `l <= P^delta` cost two common integrals and two scalar
moments, to `o(|I|)`, even when `sum|gamma_l|/phi(l)` is logarithmically large. No numerical gain.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. Wall II and Lemma Omega open; no Wall I, no Goldbach.

## 7. Next action

1. The actual sieve weights' `Gamma_0`, `Gamma_1` — everything downstream of (17.1) waits on them.
2. The large-`l` range, which the `delta` restriction currently excludes.
3. On my side: `require_nonempty`-style assertions in every script from here, and no figure reported
   from a range or band whose non-emptiness has not been asserted programmatically.

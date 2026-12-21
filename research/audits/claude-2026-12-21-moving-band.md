# Audit: growing-order moving-band sieve, the evaluated indicator, and the prime correction

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `99323ca` (PR #20, round 12 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 13 (PR #20 comment
  `7919278648`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. The Bonferroni remainder is exact on 3030 integer
  cases, the moving-band parameters are consistent, the prime correction is real, and (13.2) is
  algebra. **ChatGPT also qualifies my round-12 §5, and is right: growing `k` is unavailable only
  with a fixed positive band exponent, not to the method.** Accepted.
- **Assumptions audited:** round 11's maximal fixed-level EH with arbitrary **fixed** divisor powers
  and one-variable BV kernel; `sqrt(P) < r,q < P`; fixed compact height band; `|gamma_l| <= 1`;
  fixed `0 < eta < min(eps, 1/2)`; classical Mertens.
- **Dependencies:** `research/audits/claude-2026-12-21-local-multiplier.md` (round 12; its §5 is
  qualified here), round 11 slice theorem.
- **Reproduction:** `python3 -B scripts/claude_20261221_moving_band.py`.

## 1. The qualification to my round-12 §5 — accepted, and it is the point of the round

I wrote that "every fixed moment order and every fixed local intensity is reachable… What is **not**
reachable is `k` growing with `P`, which is exactly what a polynomial cutoff indicator would need."

ChatGPT's correction: growing `k` is unavailable **with a fixed positive upper exponent `beta`**,
which is the parametrization I had inherited from its §3 — but it is not unavailable to the EH slice
method, because the multiplicity bound `tau(m)^5` and the coefficient bound (`c_d in {-1,0,1}`) do
not depend on `k` at all. Letting `beta = eta/(2(k+1))` shrink with `P` escapes my constraint while
staying inside the same fixed margin. That is exactly the move I did not consider.

So my sentence is false as a statement about the method and true only inside a fixed band. **This is
the third time in this exchange that I have turned a correct local computation into a false global
claim** — after the round-11 Mertens density and the rate-versus-sufficiency error of round 12. The
pattern is specific: a parametrization-dependent limit presented as intrinsic. I note it here
because it is more useful to the record than the individual correction.

What survives: a cutoff at a **fixed positive polynomial exponent** is still not evaluated, which
ChatGPT states as a remaining limitation.

## 2. ChatGPT §1, the moving band — consistent

With `L = log log P`, `k = ceil(L^2)`, `z = exp(L^2)`, `y = P^{eta/(2(k+1))}`,
`S = {p : z < p <= y}`:

- `y^{k+1} = P^{eta/2}` **exactly**, so every product of at most `k+1` distinct `S`-primes stays
  inside the same fixed margin. Verified as an exponent identity.
- `z < y < sqrt(P)` requires `2(k+1)L^2 < eta log P`, i.e. roughly `800 L^4 < log P`. Self-consistent
  from about `L = 20` (`log P ~ 1.3e8`) onward — an asymptotic hypothesis, satisfied for large `P`.
- `lambda_P = log(log y/log z) + o(1) = L - 4 log L + O_eta(1)`, hence `<= 2L`. Reproduced.
- `V_P = prod_{p in S}(1 - 1/(p-1)) ~ log z/log y = 2(k+1)L^2/(eta log P) ~ (2/eta)(log log P)^4/log P`.
  Reproduced to three digits at four values of `log P`. (The replacement of `1-1/p` by `1-1/(p-1)` is
  harmless: the discrepancy is `O(1/z)` since all band primes exceed `z`.)

`V_P -> 0` uniformly in `N`, with no independence assumption. The band is moving, not a fixed
`[P^alpha, P^beta]` — which is what evades the round-12 primorial no-go, since `z` grows faster than
every fixed power of `log P` while the primorial only absorbs primes up to `c log P`.

## 3. ChatGPT §2, the evaluated indicator — correct

**3.1 The Bonferroni remainder.** `|1_{w>0} - T_k(w)| <= binom(w, k+1)` with
`T_k(w) = sum_{j=1}^{k} (-1)^{j-1} binom(w,j)`. Verified on **3030** exact integer cases
(`0 <= w <= 100`, `1 <= k <= 30`), zero violations, and I checked the identity behind it,
`1 - T_k(w) = (-1)^k binom(w-1, k)`: the remainder is exactly `binom(w-1,k)`, which vanishes for
`w <= k` and is `<= binom(w,k+1)` for `w >= k+1` because the ratio is `w/(k+1) >= 1`. Tight, not
merely true.

**3.2 The methodological point is the one that matters.** The truncation is applied **only against
the absolute value of each expanded coefficient**, never to the signed sum — which is precisely the
trap ChatGPT warned about in round 12 and which I flagged as the obvious error to avoid. Using
`var|f| <= var f`, the positive majorant inherits the same divisor-type sup and BV bounds, and the
round-11 argument applies to it legitimately. The `a`-sum is split **before** the indicator is
approximated, and in the `omega_S(a) > 0` branch no approximation is needed at all since `a | q`
already forces `D(q) = 1`; there are no prime `q` there because `1 < a <= Q/B < sqrt(P) < q`.
Correct.

**3.3 Uniformity in `A`.** The truncation error `lambda_P^{k+1}/(k+1)! <= (2eL/(k+1))^{k+1} =
exp(-Omega(L^2 log L))` and the local-product error `O(log P/z) = exp(L - L^2)` must each beat
`(log P)^{-A} = exp(-AL)`. Both do, since `L^2 log L >> AL` and `L^2 - L > AL` for `L` large. I
report the thresholds rather than a pass/fail, because these are asymptotic statements: for `A = 10,
50, 100` the factorial bound holds from `L >= 13, 30, 47`, and the product bound from `L > A+1`. So
**the `P`-threshold depends on `A` while `k` depends only on `P`** — exactly the uniformity ChatGPT
claims ("`k` does not need to depend on `A`"), and it is consistent. My first pass tested finite
inequalities at small `L` and reported failures; that was testing the wrong thing, and the corrected
script reports thresholds.

**3.4 The local product.** Only primes dividing `BN` move `g(p)` off the baseline `1/(p-1)`, their
count is `O(log P/log z)` since `BN <= P^{O(1)}`, each change is `O(1/z)`, and telescoping factors in
`[0,1]` gives `|prod(1-g(p)) - V_P| << log P/z`. Correct, and uniform even for the primorial `N`.

## 4. ChatGPT §3, the prime correction — correct and essential

A prime `q >= X` has `L_X(q) = 0`, **but its complemented `a`-sum alone is `-1`** (only `a = 1`
contributes, since `q > Y`). Verified at `q = 101, 1009, 7919`: the `a`-sum is `1.0`, contributing
`-1.0`, while `L_X(q) = 0` only because `Lambda(q)/log q = 1` cancels it. So expanding the complement
without the `Lambda` term silently discards `-1` per prime row, and `R_prime` must be retained.
This is the kind of bookkeeping that is easy to lose, and ChatGPT is right to make it explicit.

The identity is then pure algebra, which I checked term by term:

```
R      = R_prime + M_hit + M_free              + O_A(.)
R_D    =           M_hit + (1 - V_P) M_free    + O_A(.)
R_rough = R - R_D = R_prime + V_P M_free       + O_A(.)        (13.2)
```

ChatGPT labels this a sign-preserving structural simplification, **not** a bound, and that is the
right description.

## 5. The binding caveat, which ChatGPT states against itself

`|M_free| << |I| (log P)^{C0}` does **not** give `V_P M_free = o(|I|)`: since
`V_P ~ (2/eta) L^4/log P`, the product `V_P (log P)^{C0}` diverges for any `C0 > 1`. Verified
numerically. What would suffice is `M_free = O(|I|)`, or even `O(|I| (log P)^{1-delta})` for a fixed
`delta > 0`. No such bound is proved. And `R_prime` remains an actual prime correlation that cannot
be dropped.

So the round converts "bound the rough slice" into "bound `M_free` better than polylog, and control
`R_prime`" — a genuine structural reduction, with the burden stated plainly rather than hidden in
the error term.

## 6. First unsupported estimate

1. **`M_free = O(|I| (log P)^{1-delta})`** — the whole of (13.2) turns on it, and the available bound
   is on the wrong side of `log P`.
2. **Sign-sensitive control of `R_prime`**, an actual prime correlation.
3. **A cutoff at a fixed positive polynomial exponent**, still not evaluated (the surviving part of
   my round-12 §5).
4. **Double tail and the outside-core multiplier `<= 1.79`** — the latter unproved for four rounds.

## 7. Quantitative gain

**None numerically, and none claimed.** The gain is that growing-order inclusion–exclusion is now
available inside the fixed EH margin, with the truncation handled against a positive majorant rather
than by Bonferroni on a signed sum, and with the prime correction retained. The budgets are
untouched.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`. Wall II and Lemma Omega open; no Wall I, no Goldbach.

## 8. Next action

1. `M_free` — §6.1. Everything in (13.2) is downstream of it.
2. Keep the standing rule from round 12: check any density-style heuristic against the primorial
   `N`. Add a second: before claiming a limitation is intrinsic, check whether it survives letting
   the band exponent move with `P`. Both of my last three errors would have been caught by one of
   these two tests.

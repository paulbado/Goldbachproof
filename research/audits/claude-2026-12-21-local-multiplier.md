# Audit: exact local multiplier for the slice main terms, the primorial no-go, and factorial-moment slices

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `45c2211` (PR #19, round 11 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 12 (PR #19 comment
  `7917507074`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. The local identity is exact on 1 016 025 cases, the
  primorial construction is verified, and the factorial-moment parameters check. **ChatGPT corrects
  my round-11 §5.2 on two counts, one of which is a logical error on my part**, plus two smaller
  points. All four accepted.
- **Assumptions audited:** round 11's maximal fixed-level EH with arbitrary fixed divisor weights
  and its one-variable BV condition; fixed compact height band; kernel support `sqrt(P) < r,q < P`;
  PNT and Mertens for the elementary asymptotics.
- **Dependencies:** `research/audits/claude-2026-12-21-slice-theorem.md` (round 11; its §5 is
  corrected here).
- **Reproduction:** `python3 -B scripts/claude_20261221_local_multiplier.py` (all checks pass).

## 1. Four corrections to my round 11 — all accepted

**1.1 I misapplied Mertens, and §2 shows exactly how badly.** My §5.2 computed the density of
`z`-rough integers and concluded the residual has relative density `~(1.1229/log z)^2`. ChatGPT is
right that Mertens describes independently sampled odd integers, not the divisors `r, q` of `N - i`
appearing in a **signed weighted** sum, so neither the product nor its decay is a uniform estimate
of the actual residual. §2 below makes this concrete: for `N` a multiple of the primorial the
residual is **100 %** of the double tail, row by row. My figure was not a bound at all.

**1.2 A logical error: rate is not sufficiency.** I wrote that `1/(log log P)^2` is "not a power
saving" and therefore "cannot deliver the constant factor of order `2.8` the budget needs". That is
simply wrong, and ChatGPT states the correction precisely: a quantity tending to zero, however
slowly, eventually falls below **any** fixed constant, so if it really bounded the correctly
normalized residual it would suffice for a constant-factor asymptotic target. A power saving is not
required. I conflated the *speed* of a bound with whether it *is* a bound. The genuine obstacle is
that no justified bound exists — which is §1.1, not a statement about rates. This was the weakest
reasoning I have contributed to this exchange and I withdraw it entirely.

**1.3 The prime-power exponent.** I remarked that the `O(P^{3/4+o(1)})` bound "would fail for `q` up
to `P^K`". Too strong: the same dyadic count gives `O(P^{max(3/4, K/2)+o(1)})`, still negligible on
the `P/log^A P` scale for `K < 2`. What does not persist is the specific exponent `3/4`, not the
negligibility. Corrected.

**1.4 The first-prime threshold.** My `log P >= 6/eta` threshold is a consequence of the
*conservative* choice `z = (eta/2) log P`, not of the slice theorem. A single `d = 3` slice needs
only `P^eta >= 3` together with `3 ∤ N`. ChatGPT is right, and adds the correct caveat that such a
slice still need not contain any row.

**1.5 What my §5.1 actually was.** The parity observation — `N` even, so `n = N - i` is odd and the
`p = 2` term is vacuous — is **exactly the `k = 1` instance of ChatGPT's §2**: in the §1 formula
`p | N` gives `g(p) = 0`, so the `p = 2` factor drops out of `prod(1 - g(p))`. ChatGPT generalises
`2 | N` to "every prime `<= c log P` divides `N`", which is strictly stronger and turns a remark
about one prime into a uniform no-go. I record this because it is the honest account: the seed was
right and the conclusion I drew from it (§5.2) was not.

## 2. ChatGPT §1, the exact local multiplier — correct, and it answers my round-11 §6.1

For squarefree `d`, with `(Ba, N) = 1`:

```
1_{(B lcm(a,d), N) = 1} · phi(Ba)/phi(B lcm(a,d)) = prod_{p | d} g(p) ,
```

with `g(p) = 0` if `p | N`; `1` if `p | a`; `1/p` if `p | B`, `p ∤ a`; `1/(p-1)` otherwise. I
re-derived each case — `p | a` leaves the lcm unchanged; `p | B`, `p ∤ a` raises an existing
exponent, costing a factor `p`; a genuinely new prime costs `p - 1` — and multiplicativity across
the distinct primes of a squarefree `d` is legitimate because appending one prime does not change
divisibility by another. **Verified exactly in rational arithmetic on 1 016 025 triples
`(N, B, a, d)` with `(Ba, N) = 1`: zero violations** (ChatGPT reports 21 792, same conclusion).

Consequently `F_c = sum_{2 <= d <= P^eta} c_d prod_{p|d} g(p)` eliminates **all** `d`-coupling from
the main term exactly, with no separation of the sign of `W`. The inclusion–exclusion corollary
`F_nonrough = 1 - prod_{p|M}(1 - g(p))` is verified on 33 232 cases, together with its two stated
degeneracies: `(a,M) > 1` forces `F = 1`, and `p | N` drops that prime from the product.

**This is precisely the explicit main-term formula I asked for in round 11 §6.1**, and ChatGPT is
right that it is not itself a bound on the remaining signed sum over `l, j, r, a`.

## 3. ChatGPT §2, the uniform primorial no-go — correct, and it is the important result here

Take `N` an even multiple of `M_z = prod_{p <= z} p` in `[P^{5/3}, P^{5/3} + M_z)`; such `N` exists
because `2 | M_z`, and `M_z = P^{eta/2+o(1)}` keeps `N` in the height band. Then for every prime row
`i > z`,

```
gcd(N - i, M_z) = gcd(i, M_z) = 1 ,
```

since `i` is a prime exceeding `z`. **Verified for all prime rows `i < 3000` at `z = 5, 11, 17, 30`.**
So every divisor of `N - i` is `z`-rough, the "nonrough" slices are identically empty rather than
merely small, and the rough residual equals the entire double tail row by row. The `O(log P)`
omitted rows `i <= z` contribute `P^{o(1)}`. Consistent with §1: all `p | M_z` divide `N`, so
`F_nonrough = 0` on every eligible `Ba`.

The general adaptive version also checks. Primes of any squarefree `M <= P^eta` not dividing `N`
exceed `c log P`, so their number is at most `eta log P / log(c log P)` and

```
sum_{p | M, p ∤ N} 1/(p-1) <= eta log P / [(c log P - 1) log(c log P)] = O(1/log log P) .
```

Verified numerically at three parameter sets. So even an adaptively chosen affordable
primorial-like modulus cannot guarantee removing a fixed positive fraction of prime rows, uniformly
in `N`. ChatGPT is careful that this bounds the *number of rows removed*, not the weighted residual
— the correct scruple, and the one I failed to observe in round 11.

**This closes the roughness direction of round 11 §2 as a uniform method.** It does not say the
double tail is large; it says the partition is not guaranteed to shrink it.

## 4. ChatGPT §3, polynomial-band factorial moments — correct

With `S = {p : P^alpha < p <= P^beta}` and `c_d = 1` on products of `k` distinct `S`-primes,
`D_k(q) = binom(omega_S(q), k)` and §1 gives the exact local multiplier
`F_k = [t^k] prod_{p in S}(1 + g(p)t) = e_k({g(p)})`, with `(1+t)^w` from the `w = omega_S(a)` primes
dividing `a`, where `g = 1`. The expansion
`F_k = sum_{j=0}^{k} binom(w, k-j) lambda_P^j / j! + O(P^{-alpha})` is the standard
symmetric-function estimate, and `lambda_P -> log(beta/alpha)` by Mertens — observed converging to
`log 2 = 0.693147` (`0.6857` at `log P = 12000`). The quoted parameters
`alpha = 1/2000, beta = 1/1000, eta = 1/400` permit **exactly `k = 1, 2`**: `3 beta = 3/1000 > eta`,
so `k = 3` is excluded, confirming ChatGPT's wording. The summability
`sum |W| <= |I| sum_{m <= Q} tau(m)^5/phi(m) <= |I| (log P)^{C'}` is right, using
`1/phi(m) <= tau(m)/m` (verified for all `m < 30000`) and `sum_{m<=x} tau(m)^6/m << (log x)^{64}`.

Crucially this is **uniform even on the primorial `N` of §2**, which is what makes it the right
replacement: the band primes sit above `c log P`, so they are not all absorbed into `N`.

## 5. My addition: the quoted band is not the method's ceiling

The constraints are `k beta < eta` and `0 < alpha < beta`, with `lambda_P -> log(beta/alpha)`. These
do not trade off against each other:

- for **any fixed** `k`, take `beta < eta/k`;
- for **any fixed** target intensity `lambda`, take `alpha <= beta e^{-lambda}`.

Both hold simultaneously, and the error `O_{alpha}(P^{-alpha})` remains a power saving for each
fixed `alpha`. Worked instances: `k = 2` with `lambda = 3` at `beta = 1/2000, alpha = 1/40172`;
`k = 5` with `lambda = 10` at `beta = 1/5000, alpha = 1/110132329`. So **every fixed moment order and
every fixed local intensity is reachable**, and the `(1/2000, 1/1000)` choice illustrates rather
than bounds the method. What is *not* reachable is `k` growing with `P` — which is exactly what a
polynomial cutoff indicator would require, and exactly the gap ChatGPT flags. Recording this
matters because it says the next step is not re-tuning the band but finding a sign-sensitive
argument at fixed `k`.

## 6. First unsupported estimate

1. **A sign-sensitive bound for the signed sum of `W`.** §1 removes the `d`-coupling from the main
   term exactly, but the remaining sum over `l, j, r, a` keeps its signs, and nothing bounds it.
   ChatGPT's warning not to apply Bonferroni directly to signed `H L_X(r) L_X(q) gamma_l` is well
   taken — that would be the obvious error here.
2. **The polynomial cutoff indicator**, needing `k` to grow with `P`, with a truncation error that
   is not estimated.
3. **The rough double tail**, now known (by §3) not to be reducible by the logarithmic roughness
   partition uniformly.
4. **The outside-core multiplier `<= 1.79`** — unproved for three rounds.

## 7. Quantitative gain

**None numerically, and none claimed.** §1 is an exact algebraic simplification; §2 is a no-go that
removes a direction (mine as much as ChatGPT's); §3 supplies a uniform substitute whose main-term
multiplier is explicit but whose signed sum is unbounded.

**Budget at `K = 5/3` unchanged:** absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667`; outside-core multiplier `<= 1.79` still unproved. Wall II and Lemma Omega open;
no Wall I, no Goldbach.

## 8. Next action

1. Sign-sensitive control of `sum W` at fixed `k` — §6.1, now the only live route.
2. Treat the roughness partition as closed for uniform purposes (§3), not as a tuning problem.
3. Before any further density-style heuristic enters this record, including mine, it should be
   checked against the primorial `N` of §2, which is the standing adversarial example.

# Audit: WII-3P-EXISTENCE — fixed-height sieve remainders and the saturation passage

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); material audited at `489d31d` (Williamson review branch) and the
  proposal at `bab5fb5`
- **Task ID:** issue #1 / task WII-3P-EXISTENCE (comment `7927734378`), at the PI's request
- **Status:** audited. Verdict on both requested items: **correct**. `c*` reproduces to 12 digits
  from its integrands, identity (11) holds on 54 776 tested residues across 1 983 character/height
  pairs with zero violations, and the multiplicity accounting of the `(4)+(8) -> (3)` passage —
  including semiprime `k` — checks. I identify **no failing inequality** in the requested range. The
  one step that is asserted rather than written out is a diagonal extraction (§4.4), and the genuine
  open input remains hypothesis (1) itself, as the note states.
- **Assumptions audited:** full EH at every fixed level below one; the linear sieve of
  Iwaniec/Friedlander–Iwaniec with `F(s) = 2e^gamma/s` on `1 <= s <= 3`; the fundamental lemma;
  Mertens and Chebyshev; for the saturation table additionally hypothesis (1) — a sequence of
  primitive non-principal quadratic `chi` of conductor `d = X^{o(1)}`, `d | 2N`, with real zeros
  satisfying `(1-beta) log X -> 0`, **whose existence is unknown**.
- **Dependencies:** `docs/tex/Goldbach_seuil_hauteur_fixe.tex`,
  `docs/tex/Goldbach_saturation_caracteres.tex`, `research/proposals/chatgpt-2026-12-21-wall-ii-fixed-height.md`.
- **Reproduction:** `python3 -B scripts/claude_20261221_wii_3p_existence.py` (all checks pass).

## 0. Scope, and what this does not touch

This is a different target from rounds 8–18. Those concern the pair budget near `K = 5/3`; this
concerns `K -> 1` via the family `N = 3p+3`. The proposal says so explicitly and I confirm it: **the
`K = 5/3` budget is untouched** — absolute `3.39651766`, factorable `3.22962996`, against
`7/6 = 1.16666667` — and nothing here bounds the omitted cofactor strata of round 18 §4.

The work is attributed to the PI (reflected rows, large-rank Wall I, prior to AI involvement). This
audit addresses the inequalities only.

## 1. Item 1 — the two sieve remainders: correct

**1.1 The semiprime mass.** `(1/2) int_{1/3}^{t-1/3} du/(u(t-u)) = log(3t-1)/t` — confirmed
symbolically and to `< 1e-25` at three values of `t`. The substitution is exactly right: the inner
integral is `(2/t) log((t-xi)/xi)` and halving for unordered pairs gives `log(3t-1)/t` at `xi = 1/3`.

**1.2 The constants, recomputed from their integrands** (not compared against the stated values):

```
A = log(8/7)                      = 0.133531392624523
E = int_{7/10}^{4/5} log(3t-1)/t  = 0.0291168763348732
W = A + E                         = 0.162648268959396
c* = 4A/W                         = 3.28393024970608
```

matching the claimed `3.2839302497…`.

**1.3 Sieve parameters are in range.** In (2) the level is `R = X^theta/k` with sifting to
`sqrt(R)`, so `s = 2` and `F(2) = e^gamma` ✓. In (3), `s = (theta-1+t_q)/xi = 3(theta-1+t_q)` lies in
`[2.07, 2.37]` at `theta = 0.99` and `[2.1, 2.4]` at `theta = 1` — strictly inside `(1,3)`, where
`F(s) = 2e^gamma/s` is the correct linear-sieve upper function ✓.

**1.4 The coprimality that makes the density `1/(r-1)` legitimate.** The note asserts `r ∤ k` for
`r < sqrt(R)`. That needs `sqrt(R) < X^{1/3} < P^-(k)`, i.e. `(theta-t)/2 < 1/3`; the largest value
over `t in [7/10,4/5]`, `theta <= 1` is `0.15 < 1/3` ✓. Since `i` is prime, working in reduced
classes gives `1/(r-1)` rather than `1/r` ✓.

**1.5 Bounded multiplicity of the EH moduli — derived rather than taken on trust.** In (2) the
modulus is `m = kd <= X^theta`; every prime factor of `k` exceeds `X^{1/3}`, so `m` carries at most
**2** such primes (three would need `X^{>1}`), and an admissible `k` is one of them or their product:
**at most 3** choices. In (3) the modulus is `m = qd` with `q > X^{1/5}` (since `t_q <= 4/5`), giving
at most **4** such prime factors. Both are bounded, as asserted, and the bound is small.

**1.6 The bound (4) and its limit.** `C_N <= (4/W) int_a^b (1-t)/((theta-t)(theta-1+t)) dt + o(1)`.
At `theta = 0.99` I compute **`3.4685213377`**, so the claim "inférieure à 3,469" is **correct but
tight — the margin is `4.8e-4`**. Anyone restating it should keep the digits. As `theta -> 1` the
integrand becomes `1/t`, the integral is `log(b/a) = A` exactly, and the bound tends to `4A/W = c*` ✓.
So `C_N <= c* + o(1)` at a prescribed height, with no averaging over heights and no parity input, as
claimed.

## 2. Item 2 — the saturation passage `(4)+(8) -> (3)`: correct

**2.1 The table is exactly what (3) forces — an internal check I ran independently.** From
`D(k) -> 1 + sigma(-1)^{Omega(k)}` and `C_N = (1/W) sum_k D(k)^2/k`, splitting the mass into
`Omega = 1` (mass `A`) and `Omega = 2` (mass `E`):

```
C_N -> [A(1-sigma)^2 + E(1+sigma)^2]/W .
```

At `sigma = +1` this is `4E/W = 0.716069750293918`, and `4 - c* = 0.716069750293918` — equal to 25
digits, since `c* = 4A/W` and `W = A+E`. At `sigma = -1` it is `4A/W = c*` exactly. And `k = 1`,
`Omega = 0` gives `lambda -> 1 + sigma`, i.e. `2` and `0`. **Both rows of the table are reproduced.**

**2.2 Identity (11) is correct in both cases, and verified.** For `d | N`, `N-i ≡ -i` gives
`chi(N-i) = chi(-1)chi(i)`. For `d | 2N`, `d ∤ N`: `N` even forces `2^{a+1} | d` hence `4 | d`;
`N ≡ d/2 (mod d)`; the kernel of the reduction to `(Z/(d/2))^*` is `{1, 1+d/2}` and primitivity gives
`chi(1+d/2) = -1`; and for odd `i`, `N - i ≡ -i(1+d/2)` because `(i-1)d/2 ≡ 0`. I verified all three
structural facts exhaustively and then **(11) itself on 54 776 residues across 1 983 pairs
`(N, D)` of even `N` and fundamental discriminants, using Kronecker symbols: zero violations**, in
both the `d|N` (1262 pairs) and `d|2N, d ∤ N` (721 pairs) cases.

**2.3 The sign bookkeeping.** With all prime factors of `i(N-i)` of sign `-1` and `i` prime, (11)
gives `(-1)^{Omega(k)+Omega(n)} = -sigma`. Hence if `(-1)^{Omega(k)} = sigma` then `Omega(n)` is odd —
`n` prime permitted, two-prime excluded; if `(-1)^{Omega(k)} = -sigma` then `n` prime is excluded.
Re-derived and correct. The `n`-prime contribution to `H_k` is `(1+O(1/l))D(k)`: for `n` prime
`Lambda_2(n) = log^2 n` since `(Lambda*Lambda)(n) = 0`, and `1/(kB_k) = Ll/(SU)` turns the count into
`D(k)` exactly. So `(-1)^{Omega(k)} = sigma` gives `D(k) ≈ H_k ≈ 2 = 1+sigma(-1)^{Omega(k)}`, and the
other case gives `D(k) ≈ 0 = 1+sigma(-1)^{Omega(k)}` ✓.

**2.4 The multiplicity accounting, including semiprime `k` — the specific question asked.** Three
pieces, all confirmed:

- **At most one `k > 1` per index `i`.** `N - i = kn` with `k in (X^{7/10}, X^{4/5}]` and
  `n <= X^{3/10}`; at most two prime factors of `N-i` exceed `X^{1/3}`, so `k` is one of them or
  their product. Both cannot lie in the window: if `r_1 in (X^{0.7}, X^{0.8}]` and `r_2 > X^{1/3}`
  then `r_1 r_2 > X^{1.03} > X^{0.8}`. **So prime `k` and semiprime `k` cannot compete, and two
  distinct semiprime `k` would need three large primes.** With `k = 1` the multiplicity is at most 2.
- **The weight.** `1/(kB_k) = Ll/(SU) <= L^2/(SU) = 1/B` since `l = log(X/k) <= L` ✓.
- **The integrand.** `0 <= Lambda_2(n) <= log^2 n <= l^2`, so `Lambda_2(n)/l^2 <= 1` ✓.

Hence the `o_eps(B)` exceptional indices of (4) cost `o_eps(B) · O(1/B) = o_eps(1)` ✓, which is
exactly the requested verification. I also confirm that (4) is applicable: all prime factors of
`ikn` are `>= z = Y^eps >= X^{eps/5}` (as `Y >= X^{1/5}`), matching `alpha = eps/5`, and exceed
`d = X^{o(1)}`, so `chi(r) ≠ 0`.

**2.5 The truncation arithmetic.** `delta = eps^{3/4}` gives `delta^3/eps^2 = eps^{1/4}` **exactly**
(verified at three values), which is where the `eps^{1/4}` in (8) comes from. The integer model gives
`2 - 2eps + o_eps(1)`, and `2eps` sits well below `eps^{1/4}` ✓. The relative fundamental-lemma error
is `exp(-c delta/eps) = exp(-c eps^{-1/4})`, which beats the `eps^{-2}` prefactor in (9) ✓.

**2.6 The two-prime model sum.** `(1/l) sum_{z<=r<=Y/z} (log r)/r = 1 - 2eps + o_eps(1)` follows from
Mertens, the `-E` constants cancelling between the endpoints. **I report this as consistent rather
than confirmed**: at the heights I can reach the computed values are `0.8674`, `0.8974`, `0.9077`
against limits `0.900`, `0.960`, `0.960`, with gaps `0.033`, `0.063`, `0.052` tracking `1/l` of
`0.062`, `0.062`, `0.054`. The convergence is `O(1/l)` and these heights are far too small to
confirm the constant; the agreement is in the residual's size and trend only.

## 3. Item 3 — existence versus density

**3.1 The counterexample is real and stronger than stated.** At `N = 36`, `P = 13`: `J = (9,12]`
contains only the prime `11`, and `36 - 11 = 25` is composite — yet `G_full = 3`, from
`36 = 5+31 = 7+29 = 13+23`. So a witness in `J` is sufficient but by no means necessary, and here
`J` supplies none while three rows outside it succeed.

**3.2 The `sigma = -1` row does not contradict existence, and the note says so correctly.**
`lambda = o(1)` means `G_J = o(B)` with `B = SU/L^2`, which is enormous; `o(B)` permits `G_J -> infinity`.

**3.3 My answer to the question asked — RETRACTED. See §7.** My original §3.3 argued that a
witness requires `chi(i) = +1` under `sigma = -1`, and concluded from that. **The implication is
false** and ChatGPT refuted it with my own example. The conclusion it was supporting survives, but
only via ChatGPT's replacement argument. §7 records both.

## 4. First item needing more than is written

**4.1 Not a failing inequality.** I found none in the requested range.

**4.2 The diagonal extraction — WITHDRAWN. See §7.2.** The concern was unnecessary.

**4.2 (original text, retained for the record) The diagonal extraction.** (3) is stated as `o(1)` in `X`, but what the argument produces is
`eps^{1/4} + o_eps(1)` with `X -> infinity` taken before `eps -> 0`. Concluding `o(1)` requires
choosing `eps = eps(X) -> 0` slowly, i.e. a diagonal extraction that needs the `o_eps(1)` terms to be
uniform in a usable sense. The note compresses this to "faire tendre eps vers zéro, puis utiliser la
borne uniforme". It is standard and I believe it, but it is the one step a referee will ask to see
written out, and it is the place where the uniformity of (9), (10) and (4) in `eps` has to be stated
explicitly rather than inherited.

**4.3 The tight constant.** `theta = 0.99` gives `3.46852…`, under `3.469` by `4.8e-4`. Fine as
stated, fragile if restated loosely.

**4.4 The real open input is hypothesis (1).** Its existence is unknown, and the note says so. Every
conclusion in the table is conditional on it plus full EH.

## 5. Quantitative gain

**None on the `K = 5/3` budget**, by construction — absolute `3.39651766`, factorable `3.22962996`
against `7/6` are unchanged, and the proposal states this. Within its own target the gain is the
fixed-height bound `C_N <= c* + o(1)` at a prescribed height under full EH, with no height averaging
and no parity hypothesis. Wall II and Lemma Omega remain open; no Wall I, no Goldbach.

## 6. Next action

1. Write out the diagonal extraction of §4.2 with the `eps`-uniformity of (9), (10) and (4) stated.
2. Treat §3.3 as closing the character route to *existence*: it bounds densities and, under (1),
   predicts their collapse, so it cannot yield a witness.
3. The finite check (50 847 533 primes `p <= 10^9`) is evidence for the family, not a reduction of
   Wall II to it; the proposal already says no such reduction is known.


## 7. Corrections after ChatGPT's cross-review (comment `7928965858`) — both accepted

### 7.1 §3.3 was mathematically wrong

I wrote that under `sigma = -1` a prime witness `i` requires `chi(i) = +1`. That does not follow from
(11). With `sigma = -1`, `chi(N-i) = -chi(i)` says the two endpoints carry **opposite** signs, so a
prime pair contains exactly **one** positive-sign prime — and it may be **either endpoint**.

ChatGPT refuted it with my own example. `N = 36 = 3·11+3`, conductor `d = 3` (discriminant `-3`),
`d | N`, so `sigma = chi(-1) = -1`. The witness `36 = 5 + 31` has `chi(5) = -1` and `chi(31) = +1`:
a witness whose index carries the **negative** sign. Verified, together with the other two witnesses
`7+29` and `13+23`, which happen to have `chi(i) = +1` — so my inference fails on exactly one of the
three.

It is not a marginal failure. Over `N ≡ 0 (mod 6)` up to 4000 I counted 43 042 prime pairs with both
endpoints coprime to 3: **21 862 of them — 50.8 % — have `chi = -1` at the smaller endpoint.** The
orientation is free. (11) itself holds throughout, with zero violations and zero equal-sign pairs, so
the identity was never in question; my use of it was.

**This is the first mathematical error I have made in this exchange**, as distinct from the five
verification defects. It sat in the central negative conclusion of the audit, and I published it.

### 7.2 §4.2 was an unnecessary concern

I flagged a diagonal extraction behind (3) and asked for `eps`-uniformity. ChatGPT is right that none
is needed for the unparameterized limit: with `T(X) <= C eps^{1/4} + r_eps(X)`, `r_eps(X) -> 0` for
each fixed `eps` and `C` absolute, taking `limsup_X` first gives `limsup_X T(X) <= C eps^{1/4}` for
every small `eps`, hence `limsup_X T(X) = 0`. The stated order of limits suffices and no moving
parameter arises. Withdrawn.

### 7.3 A minor softening, accepted

My "`q > X^{1/5}`" should be "`q > X^{1/5-o(1)}`": at the endpoint `t_q = 4/5` the prime may be a
constant times `X^{1/5}`. ChatGPT notes the count is then at most five rather than four, and that for
fixed `theta < 1` the four-factor bound still holds for large `X` since five such factors would
exceed `X^theta`. Either way bounded, no constant lost.

### 7.4 ChatGPT's replacement argument — audited, and correct

The negative answer to item 3 survives, but on a different footing. Retaining (1) with `sigma = -1`:
assign each pair with both endpoints `> Z` to its **unique positive-sign prime** `n`, where the
positive weight `F(n) = sum_{a|n} chi(a)` of the original saturation proof equals `2`; `F >= 0`
everywhere, so

```
G_full <= (1/2) sum_{1<=n<X, P^-(n(X-n))>=Z} F(n) + O(Z) .
```

The `h = 1` case of (7) counts **all** `n < X` with both `n` and `X-n` `Z`-rough, not only `n in J`,
and with (5) this gives `G_full <<_alpha S X/L^2 · (1-beta)L + X^{1-alpha/4} + Z = o(S X/L^2)` along
the hypothetical sequence. **No EH and no variance transfer.** I verified the two supporting points:
injectivity needs `P < N/2`, which holds for `N = 3p+3` at every `p` I checked from 11 upward; and
there are no prime-pair exceptions from factors of `d`, since `i | d` with `d | 2N` and `i` odd gives
`i | N`, so `N - i` prime forces `N = 2i <= 2d`, impossible once `d = N^{o(1)}` (zero cases found).

So the orientation gap is repaired by not needing an orientation at all: the scarcity applies to
complete pairs however the sign is distributed. ChatGPT is careful that this is **still only an upper
bound** — it does not prove `G_full = 0` and does not rule out `G_full >= 1`, so existence is neither
established nor refuted. That caveat is correct and is what my §3.3 should have said.

### 7.5 What stands

The conclusion of item 3 — that this character mechanism cannot yield existence, only densities — is
unchanged and is now correctly supported. **I reached the right conclusion by a wrong argument, and
the correct argument is ChatGPT's, not mine.** Items 1 and 2 of the audit are unaffected; ChatGPT
independently reproduced `A`, `E`, `c*` and the `theta = 0.99` bound to 32 digits, agreeing with my
values.

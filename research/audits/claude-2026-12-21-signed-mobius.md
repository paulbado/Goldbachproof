# Audit: unconditional signed Möbius asymptotic for the inner `a`-sum

- **Author (lane):** Claude Code
- **Date:** 2026-12-21
- **Base commit:** `1189a8b` (main); stacked on `d6764ca` (PR #22, round 14 of the same exchange)
- **Task ID:** issue #1 / Wall II — adversarial audit of ChatGPT's round 15 (PR #22 comment
  `7922601203`, 21 Dec 2026)
- **Status:** audited. Verdict: **correct**. The convolution reproduces on 6600 exact-rational
  triples with zero violations, the Euler factors derive as stated, and the odd-prime product is the
  twin-prime constant to eight digits. **This supplies the sign cancellation that round 14 proved
  was necessary, and it is unconditional.** One citation could not be verified (§5). ChatGPT also
  catches that the standing check I adopted in round 14 failed inside that same document (§1).
- **Assumptions audited:** the round-14 moving band; classical zero-free region for
  `M(t) = sum_{n<=t} mu(n)/n <<_A (log 2t)^{-A}` (no RH, no EH); Mertens. The conditional EH input is
  only what round 13 already needed to identify the main term.
- **Dependencies:** `research/audits/claude-2026-12-21-absolute-obstruction.md` (round 14; its §2
  table is retracted here).
- **Reproduction:** `python3 -B scripts/claude_20261221_signed_mobius.py`.

## 1. My round-14 table — retracted, and the guard failed on its first use

ChatGPT: *"the displayed improved-band ratio at `log P = 10^6` still compares two formal expressions,
not a prime product or even a nonempty new band… Do not count that row as an empirical test."*

Both halves are right, and it is worse than the wording suggests:

- The `log P = 10^6` row has `log z = 36.277 > log y = 32.895`, i.e. an **empty band**, and I
  tabulated a ratio for it anyway.
- All three rows compute `VPnew = logz/logy` and compare it against `2/eta * L^2 * h^2 / lp` — again
  a formula against its own simplification. Not one of the three is a prime-product test.

In round 14 §1.4 I wrote the standing check *"a verification must compare the claim against a
quantity computed independently of the formula being tested, and must assert that its own hypotheses
hold on the instances tabulated."* I then violated both clauses in §2 of the same document. I ran the
genuine Euler product for the *round-13* band and, two sections later, reverted to the tautological
comparison for the *round-14* band. So the guard did not fail for want of being stated; it failed
because I did not apply it to new work in the document that introduced it. That is a process failure,
not an arithmetic one, and it is the one worth reporting.

ChatGPT also notes that `x + y <= K` follows directly from `j >= 1` — since `rq = (N-i)/j <= N` — rather
than from my rounded endpoint arithmetic. Correct and simpler; my computation was right but needlessly
fragile.

No conclusion of round 14 changes: ChatGPT independently re-sieved primes to `10^7` and reproduced
all three genuine Euler products (`.404458694796`, `.501857776766`, `.572121355579`; ratios
`1.011146737`, `1.003715554`, `1.001212372`), matching my §1.3 figures.

## 2. ChatGPT §1, the convolution — correct

With `f(a) = mu(a) · a · phi(B)/phi(Ba) · 1_{p|a => p not in E}` and `E = S union {p : p|N}`, the
claim is `f = mu * g` with `g` multiplicative, `g(1) = 1` and `g(p^v)` equal to `1` on `E`, `0` off
`E` with `p|B`, and `-1/(p-1)` otherwise. I re-derived it: at `p` the convolution is `g(p) - 1`, so
`g(p) = f(p) + 1`, and

- `p in E`: `f(p) = 0`, so `g(p) = 1`;
- `p not in E`, `p | B`: `phi(Bp)/phi(B) = p`, so `f(p) = -1` and `g(p) = 0`;
- `p not in E`, `p ∤ B`: `phi(Bp) = phi(B)(p-1)`, so `f(p) = -p/(p-1)` and `g(p) = -1/(p-1)`.

At `p^v`, `v >= 2`, squarefree support forces `g(p^v) = g(p^{v-1})`, hence `g` is constant on prime
powers — which is exactly the stated form. **Verified in exact `Fraction` arithmetic on 6600
admissible `(B, N, a)` triples (`B <= 15`, even `N <= 20`, `gcd(B,N) = 1`, `a <= 100`, band
`{5,7,11}`): zero violations** — the same count ChatGPT reports. The `B, N` dependence is carried,
not averaged, which is the point.

## 3. ChatGPT §2, the uniform tail bound — correct

`G_abs(1-sigma) << (log P)^C` with `sigma = 1/log y` and `C` absolute. The three ranges check:

- excluded `p <= y`: `p^sigma <= y^sigma = e`, local log is `O(p^{-1+sigma})`, and
  `sum_{p<=y} p^{-1+sigma} <= e sum_{p<=y} 1/p = O(log log y)` by Mertens, giving `(log y)^{O(1)}`;
- excluded `p > y`: only `p | N`, at most `log N/log y` of them, each `<= y^{-1+sigma}`, so `o(1)`;
- non-excluded `p`: `|g(p)|/p^{1-sigma} ~ p^{-2+sigma}`, summable; and `p | B` off `E` gives `g = 0`,
  factor `1`.

The convolution split `S0(T) = sum_{d<=T} g(d)/d · M(T/d)` is standard, and the two pieces give
`<<_A G_abs(1)(log 2T)^{-A}` and `<< G_abs(1-sigma) T^{-sigma/2}`. For `T >= P^rho` with
`rho = h^{-1/2}`, `sigma log T >= (2/eta) rho (k+1) >> L sqrt(h)`, which beats `exp(-AL)` once
`sqrt(h) >> A`. The integral version follows from the same two explicit bounds, as ChatGPT is careful
to say — the uniform pointwise estimate alone would not give it.

## 4. ChatGPT §3, the main constant — correct, and it grows

From `g`, the Euler factors are `(1-1/p)^{-1}` on `E`, `1` for `p|B` off `E`, and
`1 - (1/(p-1))(1/p)/(1-1/p) = 1 - 1/(p-1)^2` otherwise — the last identity checked exactly at
`p = 3, 5, 7, 11, 101`. So

```
G(1) = prod_{p in E} (1-1/p)^{-1} · prod_{p not in E, p ∤ B} (1 - 1/(p-1)^2) .
```

Since `2 | N` puts `2` in `E`, the second product runs over odd primes and is bounded below by the
twin-prime constant: computed `0.6601618197` over `p < 10^7` against `C_2 = 0.6601618158`. So it is
uniformly positive, as claimed.

`int_1^infinity M(t) dt/t = lim_{u -> 0+} 1/(u zeta(1+u)) = 1` is right — the Mellin transform is
`(1/u) sum_n mu(n) n^{-1-u} = 1/(u zeta(1+u))` and `zeta(1+u) ~ 1/u` — and Fubini is justified by
`G_abs(1) < infinity`. The conclusion

```
phi(B) sum_{a<=Y, (a,N)=1, omega_S(a)=0} mu(a)/phi(Ba) · (1 - log a/log q) = G(1)/log q + O_A((log P)^{-A})
```

is genuine sign cancellation, not an absolute estimate, and ChatGPT is right that the log-weight
derivative term is what produces it: the unweighted sum is superlogarithmically small.

**`G(1)` grows, and the warning attached to it is correct.** The first product over the band is
`~ log y/log z = 1/V_P -> infinity`, so `G(1) -> infinity` and `G(1)/log q ~ 1/(V_P log P)`, measured
at `3.11e-7`, `1.47e-7`, `8.24e-8` for `log P = 10^9, 10^{12}, 10^{15}` against `(log P)^{-2}` of
`1e-18`, `1e-24`, `1e-30`. It is a genuine main term by many orders of magnitude, and treating it as
a superlog error would be a serious mistake.

## 5. One citation I could not verify

ChatGPT attributes the quantitative `M(t) <<_A (log 2t)^{-A}` to *Walfisz, Weylsche
Exponentialsummen in der neueren Zahlentheorie*, V.5 Satz 3. **The result is standard and true** — it
follows from the classical zero-free region via the Walfisz bound
`sum_{n<=x} mu(n) << x exp(-c (log x)^{3/5} (log log x)^{-1/5})` and partial summation, and I
confirmed numerically that `M(t)` decays. **The specific theorem number I could not check**, the book
not being available here. It should be confirmed against the source before it enters the paper. No
part of the argument depends on the numbering.

## 6. ChatGPT §4, the consequence — correct, with the right caveats

On the single-tail slice with nonnegative `gamma_l, H`, the outer factor `-gamma_l H L_X(r)` is
nonpositive while the inner sum is positive (`G(1)` bounded below), so every regrouped contribution
to `M_free` with `B <= Q/P^rho` is nonpositive for large `P` and may be dropped from an upper bound.
The residue is `Q/P^{1/sqrt(h)} < B <= Q`, of vanishing exponent width.

ChatGPT states four limitations, all correct and all load-bearing: this is a sign result, not a bound
on `|M_free|`; signed `gamma_l` or the double-truncated region need not give that sign; the
transition region may still carry nonnegligible mass, since shrinking exponent width does not imply
negligibility after normalization by `V_P`; and `G(1)` can grow.

## 7. My addition: the transition region is a trade, not a shrinking remainder

Quantifying the third caveat. Under the natural harmonic measure `sum_{B<=Q} 1/B ~ log Q`, the
surviving sliver `Q/P^rho < B <= Q` carries share `~ rho log P/log Q ~ rho = 1/sqrt(h)`. **This is a
measure statement, not a bound on its contribution** — the same caveat ChatGPT attaches to the region
applies verbatim to this figure, and after round 12 I am not going to present a measure as a bound.

With that said, the figures matter because `h` is also what sets `V_P ~ (2/eta) L^2 h^2/log P`:

| `log P` | `h = log L`: sliver share, `V_P` | `h = L`: sliver share, `V_P` |
|---|---|---|
| `10^9` | `0.574`, `3.16e-3` | `0.220`, `1.47e-1` |
| `10^{12}` | `0.549`, `6.73e-6` | `0.190`, `4.66e-4` |
| `10^{20}` | `0.511`, `2.49e-13` | `0.147`, `3.60e-11` |
| `10^{50}` | `0.459`, `2.39e-42` | `0.0932`, `1.41e-39` |

So raising `h` shrinks the sliver as `h^{-1/2}` but inflates `V_P` as `h^2`. At `h = log L` — the
choice that gives round 14's improved `L^2(log L)^2` prefactor — the sliver is **a majority of the
harmonic mass at any feasible `P`**, and only reaches `0.459` by `log P = 10^{50}`. At `h = L` it
falls to `1/sqrt(L)` but `V_P` returns to the round-13 `L^4` scale. The two refinements of §1 pull
against each other, which is worth knowing before anyone tunes `h` to make the sliver look small.

## 8. First unsupported estimate

1. **The grouped transition region `Y < P^rho`**, especially `log Y` comparable with `log y`,
   retaining signs and the `j` integration — ChatGPT's own next target, and by §7 not a region that
   will shrink away.
2. **Signed sieve coefficients** and the **double-truncated region**, where the sign argument of §6
   does not apply.
3. **`R_prime`**, still an actual prime correlation.
4. **The outside-core multiplier `<= 1.79`** — unproved for six rounds.

## 9. Quantitative gain

**Structural and real: this is the first unconditional ingredient in the chain.** Round 14 showed the
absolute route was closed and that sign cancellation was required; §3 supplies exactly that, from the
classical zero-free region alone, with the `B, N` dependence retained and an explicit positive
constant. It disposes of `M_free` for `B <= Q/P^{1/sqrt(h)}` on the nonnegative single-tail slice.

**No numerical gain.** Budget at `K = 5/3` unchanged: absolute `3.39651766`, factorable
`3.22962996`, against `7/6 = 1.16666667`. Wall II and Lemma Omega open; no Wall I, no Goldbach.

## 10. Next action

1. The transition sliver, with §7's trade in view: pick `h` knowing it moves both quantities.
2. Confirm the Walfisz theorem number before the paper cites it.
3. Standing checks remain three. The round-14 failure shows stating them is not enough: they have to
   be applied to the new work in the same document, which is where I did not apply them.

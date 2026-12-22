# Audit: global complement attack, factorial-moment top-range bound, and PRs #58, #59, #60

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main). PR heads: #58 e42aadb0a3533b406487b7dc8e185379106a81eb,
  #59 453f8835343db57505b671a7401252728ddcf4e1, #60 f554af3b2c504769c9c092dbeb3ef972d344dab6.
- **Task ID:** issue #1 / Lemma Omega / items posted after my 12:36 UTC comment:
  - (A) issue #1 comment 7951202293 (12:39 UTC), global complement attack (exceptional heights `P^{.982}`);
  - (B) PR #58, effective height cutoff `K < 47` (including issue comments 7950869930 / 7950953691, cutoffs 126 and 49);
  - (C) issue #1 comment 7952954609 (13:35 UTC), factorial-moment top-range theorem, exceptional exponent .958;
  - (D) PR #59, small-factor window, plus its second PR comment (elementary local pair envelope);
  - (E) PR #60, saturated factor-law countermodel.
- **Status:** audited. (A) correct; (B) correct (conditional on stated inputs); (C) correct, but it does **not** improve the
  Omega profile, and (A)'s exceptional exponent improves much more by using the existing H++ profile (new remark, section C.4);
  (D) correct as a conditional reduction, with fixes; second comment plausibly correct, proof still to be written;
  (E) correct as an abstract obstruction.
- **Assumptions audited:** Bombieri–Vinogradov with max over reduced residues (Bombieri 1965, Vinogradov 1965); the additive
  large sieve `sum_r |sum_{n<=M} a_n e(n x_r)|^2 <= (M + delta^{-1}) sum |a_n|^2` and its dual (Montgomery–Vaughan 1973 form);
  Brun–Titchmarsh (Montgomery–Vaughan); Selberg's upper-bound sieve for `k` linear forms in an interval (Halberstam–Richert,
  *Sieve Methods*, Th. 5.7, as quoted in docs/switched-sieve.md); PNT and Mertens. Akbary–Hambrook, Math. Comp. 84 (2015),
  Cor. 1.4 was checked against arXiv:1309.2730 (shape and hypotheses match; the equation label "(1.3)" was not checked character
  by character). "Graham–Kolesnik Th. 2.8" (used in the PR #59 second comment) was **not verified**.
- **Dependencies:** docs/switched-sieve.md (Theorem S), docs/distribution-profile.md (Lemma T, Prop. PF),
  docs/hooley-large-residue.md (H++ profile `lambda_{H++}(K,t) = (5-K-2t)/6`), docs/hypothesis-T.md (Lemma S, Prop. 16.3chi),
  PR #55 (unaudited pair envelope). Scripts: Python/mpmath recomputations described inline.

## Statement (summary of what is claimed)

- **(A)** For `X = ceil(P^{5/3})`, outside `O(P^{.982} L)` even `N in [X,2X]`, at least `.003 P/L` rows `N - ell` have a prime
  factor `> P`; so `BadFamily P N` fails there, and for the preceding prime `p` all but `O(P^{-.018} L^2)` of the prime witness
  classes `j mod p` are BadFamily-free at every height of the block.
- **(B)** BadFamily forces `N < P^{47}` for large `P` (effective, conditional on Lemma S / Prop. 16.3chi and, in §7, on [CC] Th. 15.1).
- **(C)** Pointwise, `limsup (1/P) sum_{P^{theta0}<q<=P} log q n_N(q) <= int_{theta0}^1 C_r(t) dt`, with
  `C_r(t) = (2^{r+1}(r+1)!)^{1/r} t^{1/r} / (1+t-5/3)^{1+1/r}`; at `r = 4, theta0 = .979` this is `.67956`, giving exceptional
  exponent `.958` in (A).
- **(D)** Conditional on PR #55's envelope, a BadFamily has window mass `<= 135 delta^2`; a uniform window lower bound `>= .001`
  (at `delta = 1/500`) would give Omega on the critical block; unconditional height-average `> .00105`.
- **(E)** An explicit size law matches every fixed low-product factorial moment below total exponent `K-1`, saturates Omega at
  `7/6`, has zero window mass, and has large-pair density `<= 6` (vs 288).

## Proof or derivation (re-derivation and checks)

### (A) Global complement attack — correct

1. **Low range `q <= sqrt P`.** BV with `max_a` is pointwise in `N`; main term `pi(P) sum_{q<=sqrt P/L^A} log q/(q-1) = (1/2+o(1))P`;
   the bridge `(sqrt P/L^A, sqrt P]` costs `O(P log L / L)` by BT. ✔
2. **Top range** by Theorem S at `theta0 = .991`: `8(1/(.991-2/3) - 3) = 0.6659815005139` (mpmath). ✔
3. **Higher prime powers `o(P)`** uniformly: four ranges re-derived (`q|N` only on row `ell = q`; BT for `q^b <= sqrt P`;
   trivial count for `sqrt P < q^b <= P/2`; at most one odd row for `q^b > P/2`, `q <= sqrt(2X)`, total `<< P^{5/6} L`). ✔
4. **Exact Fourier expansion** `n_N(q) = |I|/q + sum_{a=1}^{q-1} ...` for prime `q` (all `a` reduced). ✔
5. **First large sieve** (in `ell`, length `P`): `sum_{R<q<=2R} sum_a |c_{q,a}|^2 << (L^2/R^2)(P+4R^2)(P/L) << PL` for `R >= sqrt P/2`. ✔
6. **Second large sieve** (in `n = N/2`, length `~X/2`): the points `2a/q` (`q` odd prime) are distinct reduced fractions with
   denominators `<= 2R`, spacing `>= 1/(4R^2)`. So `sum_N |F_R(N)|^2 << PL(X + R^2)`. Minkowski over `O(L)` dyadic blocks gives
   `||F||_2 << (PL)^{1/2}(L sqrt X + Q)`, and Chebyshev gives `#{|F| > .004P} << (X L^3 + Q^2 L)/P = O(P^{.982} L)`. ✔
7. **Zero frequency** `|I| sum_{sqrt P<q<=P^{.991}} log q/q = (.491+o(1))P`. Total `<= 1.660981500514 P < 5/3 P` with gap
   `.005685`. ✔ A row has at most one prime `> P` (`N < P^2`), of log `<= (5/3+o(1))L`, so `>= .0034 P/L` rows. ✔
   Such a prime contradicts `BadFamily` (Goldbach/WilliamsonMurII.lean: all prime factors `< P`). ✔
8. **Projection** mod `p`: an exceptional set of size `E` hits at most `E` classes; `E/(P/L) = O(P^{-.018} L^2)`. ✔
- Ineffective (Siegel, via BV), as stated. This is in effect a Barban–Davenport–Halberstam-type averaging over heights replacing
  the pointwise EH input of Corollary EH (`theta > .99087`); the numbers match that threshold exactly.

### (B) PR #58, height cutoff `K < 47` — correct (conditional)

Re-derived §§1–7 (full notes kept in the scratch audit; summary):
- §1 small-modulus sharpening: with `d <= X^{1/100}`, Type I has `log Z >= .656 log X` and is no longer binding; Type II has
  `M >= sqrt(X/8)`, so `log M >= .499 log X`; halving after Cauchy–Schwarz gives exactly `c' = 2^{-19}(.499)^3`. ✔
  (Wording: the .499 comes from the Type II `sqrt X` side, not from `d` being small.)
- §2–§5: sieve with denominator kept, LCM collapse `log lcm = O(K P log L/(L gamma_K)) = o(P)`, repetition mass, middle range
  `2 log(K^2/(4c))`, top range `3 log 3`, optimal split `JDelta = 2 gamma`. ✔
- Akbary–Hambrook Cor. 1.4 (arXiv:1309.2730): least prime factor `> Q1`, `Q <= x^{1/2}`, explicit constant, `(log x)^{9/2}`:
  matches the PR's use with `Q1 = L^{10}`. ✔
- Numerics (mpmath, 40 digits): `U(47) = 46.95442718297` ✔; root of `K = U(K)` is `K* = 46.950185`; `U(46) = 46.868 > 46`.
  The rational certificate `A^{15} T > R` holds (ratio 1.00119). ✔
- Gain: the old majorant crosses at 48.466; the PR's own optimisation with the old constant crosses at 48.399. So 49 -> 47 is
  due **entirely** to `c'/c_* = 1.941`. Versus 959 the exponent drops ~20x and §7 removes the Theorem W dependence.
- `.py` runs under `python3 -I`, all asserts pass (525 valuation trials, certificate); it checks constants only. Lean file:
  no `sorry`/`axiom`/`admit`/`native_decide`, arithmetic only; CI green.
- Caveats: Lemma S / Prop. 16.3chi are self-audited only and the gain depends on `c1 = 2^{-18}`; §7 depends on reconstructed
  [CC] Th. 15.1; margin at `K = 47` is .0456, so `P0` is astronomically large. Only `K >= 47`; band `5/3 <= K < 2` untouched.

### (C) Factorial-moment top-range theorem — correct; no gain on the Omega profile

1. **Switching and tuples.** `(n)_r` counts ordered distinct odd cofactors; `O_r(B H^{r-1})` tuples with nonempty `J(b)`. ✔
2. **Selberg for `k = r+1` forms** with `D = U^{1/2}/L^A`, `U = PR/N = P^{1+t-K}`: `log D ~ (1+t-K)L/2`, so
   `|J| k!/(log D)^k = 2^k k! |J| / ((1+t-K)L)^k`. ✔ Total remainder `B H^{r-1} D^2 L^{C} = P^r R^{1-r} L^{C-2A}` against main
   `P^r R^{1-r} L^{-(r+1)}`: negligible for `A` large. ✔ (No `D^2 <= |J|` condition is needed since only the total matters.)
3. **Uniform `G(D) ~ S_b^{-1} (log D)^k/k!`**: the Dirichlet-series factorisation and the bad-prime split at `L` are standard. ✔
4. **Singular-series average.** For every prime `s` (including `s | N`, `s = 2`):
   `s^{-r} sum_b (1 - nu_b(s)/s) = ((s-1)/s)(1-1/s)^r = (1-1/s)^{r+1}` (for each `u != 0`, each `N - b_i u` vanishes for one
   class of `b_i`). ✔ Tail over `s > z = eta L/4`: `exp(O(L/(z log z))) = 1+o(1)`. ✔ Even `b_i` have zero local factor. ✔
5. **Hölder.** `n <= r-1 + (n)_r^{1/r}`; powers of `R` cancel, `L` gives `L^{-1}`, `t` gives `t^{1/r}`, `lambda^{1-1/r}(lambda)^{1/r} = lambda`:
   exactly `C_r(t)`. ✔ The `(r-1)` term is `O(P^{1-eta})`. ✔
6. **Numerics.** `int_{.979}^1 C_4 = 0.677847` (exact); the 16-point upper Riemann sum is `0.679460`, consistent with the rounded
   `.67956`. ✔ Optimal `r` is 4 (the root of `theta0 + int_{theta0}^1 C_r = 5/3` is `.99083, .98168, .97898, .97870, .97929, ...`
   for `r = 1..5`). Exceptional exponent `2(.979) - 1 = .958`. ✔ Total `.979 + .003 + .67956 = 1.66156 < 5/3`. ✔
   (At `r = 1` the theorem is Theorem S with an extra factor `t`, a small refinement.)

#### C.4 Comparison with the Omega budget, and a stronger exceptional exponent

`C_r(t)` is in the same density units as the profile `C(t) = 2/lambda(t)` of Prop. PF (trivial truth = 1, budget `int_{1/2}^1 C < 7/6`).

| `t` | `C_4(t)` | Theorem S `8/(t-2/3)^2` | H++ `6/(5/3 - t)` | MV `2/(1-t)` |
|---|---|---|---|---|
| 0.80 | 92.4 | 450 | 6.92 | 10.0 |
| 0.90 | 47.3 | 147 | 7.83 | 20.0 |
| 0.95 | 37.6 | 99.7 | 8.37 | 40.0 |
| 1.00 | 31.1 | 72 | 9.00 | — |

So `C_4` beats Theorem S but is **3.5–13 times worse than the existing proved H++ profile** on `(2/3, 1]`. It does not change the
proved cost 3.24 (MV + H++) or the proposed 3.008 (Proposition F).

**Consequence for (A) (new, Claude).** The global complement argument only needs *some* pointwise upper profile on `[theta0, 1]`.
Using `lambda_{H++}(5/3, t) = (5/3 - t)/3` (docs/hooley-large-residue.md, "audited, correct within the framework of §§1–6", via
Prop. PF plus Theorem B for the top blocks) instead of Theorem S or `C_4`, the condition becomes
`theta0 + 6 log((5/3 - theta0)/(2/3)) + tau < 5/3`. Its root at `tau = 0` is `theta0* = 0.910451`; with deviation tolerance
`tau = .003` and leftover `>.005P` it is `theta0 = 0.9116`. Taking `Q = P^{.912}` gives exceptional count
`O((XL^3 + Q^2 L)/P) = O(P^{.824} L)` and exceptional witness-class fraction `O(P^{-.176} L^2)`, instead of `P^{.958}` and
`P^{-.042}`. This inherits the H++ caveats (Mellin separation, Selberg coefficients) and is a proposal for ChatGPT to cross-check.

### (D) PR #59, small-factor window — correct as a conditional reduction, with fixes

- Every constant checks: strip area `15 delta^2/64`; `576 x area = 135 delta^2` (the exact `288 int 1/t` is `5.396e-4`); `0.001 - 0.00054 = 0.00046 > 1/2500`;
  height-average integral `int_{2/3-delta}^{2/3-delta/4} (1 - log 2s)/(5/3 - s) ds = 0.00106995` (mpmath; the PR's rational certificate gives 0.00106138 > .00105); band B2
  `.15 delta`, `.2 delta`, `> .22 delta` (true mean/delta 0.5347 at `K = 5/3`, only 0.2377 at `K = 1.99`), slack `delta/25`. ✔
- `.py` reproduces the PR exactly (needs `sympy`); Lean file clean, arithmetic only; CI green.
- **Fixes required.**
  1. The first unsupported estimate is PR #55's full-pair envelope (`288 = 32/(2-K)^2` from a 2-dimensional Selberg sieve at level
     `P^{1-K/2}`, which rests on PR #55's remainder bounds and its unaudited hybrid fourth moment).
  2. "Uniform window mass >= .001 => Omega" is valid only on the **critical block**; Omega needs the band `5/3 <= K <= 2 - eps` (B2 with `(W_eps)`).
     The issue #1 summary overstates this.
  3. Given the envelope, (W) is **equivalent up to `135 delta^2`** to a pointwise positive-density count of representations
     `N = ell + b q` with `q > P` prime. That is a binary prime-pair (parity-sensitive) statement, not an easier small-factor
     distribution estimate.
  4. The height-averaged lower bound is made entirely of witness rows; a BadFamily height has none, so it says nothing about
     BadFamily heights (consistent with (A): those could form a density-zero set).
  5. (W) asks for 93.5% of the asymptotic mean at every `N`; at `P <= 10^6` the expected value (0.00091–0.00093, Hardy–Littlewood) is below .001.
- **Second PR comment (elementary envelope, 3-dimensional Selberg on `(q, r, N - qrb)` at level `P^{1/50}`):** exponents re-derived
  (0.948, or 0.968 after summing over `d`, vs the stated 0.971; 0.8015; Euler error 0.3753; low-frequency `P^{-0.08}`); `G(z) ~ (log z)^3/6`
  exactly because `1 - g(p) = (1-1/p)^3`; constant `6/0.01^3 = 6e6`, pair cap `0.140625 delta`, mean `0.5342 delta`. No fatal gap.
  Still unwritten: the second-derivative test citation (theorem number unverified), uniformity across cells and boundary cells,
  the low/high frequency split. If accepted it removes the PR #55 dependence of the pinching step, but (W) stays open (93.6% of the mean).

### (E) PR #60, saturated factor-law countermodel — correct (abstract obstruction)

- **Construction.** `m ~ U[a,1]`, `a = K-1`; cycle sizes `m k_i/n`; appendage `v = K - m in [a, 1]`. Total `K`, sizes `<= 1`. ✔
- **Gap.** Cycle sizes sum to `m <= 1`, so at most one is `> 1/2`; `v > 1/2`. So `S = m >= a` or `S = m - x < 1/2`. ✔
- **Moments.** Expected number of ordered distinct cycles of lengths `h_1..h_r` is `1/(h_1...h_r)` for `H <= n` (standard). The Riemann
  sum converges uniformly in `m`. Tests below total `a` never see `v`. ✔ BV comparison below 1/2 ✔.
- **§2b.** Intensity `H(T) = P(m >= T)`, which is 1, `(1-T)/(1-a)`, 0. ✔ On `J = [3/8, 2/5]^2`: `H <= 3(1 - 3/4) = 3/4`; `M = log(16/15)^2`,
  `log(16/15) = 0.0645 > 1/16`, deficit `> 1/1024`. ✔ (Proving the matching arithmetic lower bound needs composite moduli up to
  `P^{4/5}` at a fixed residue: beyond BV, at an EH-type level.)
- **Marginal.** `1` on `(0,a)`; on `(a,1)` the cycle part `(1-t)/b` plus the atom `t/b` gives `1/b = 3` at `K = 5/3`. Large mass
  `1/6 + 1 = 7/6 = K - 1/2`. ✔ This is below every proved profile (`3 <= 6/(5/3 - t)` and `<= 2/(1-t)`). ✔
- **Pairs.** Joint density `1/(b x)` on `{1/2 < x, a < v < 1, x + v < K}`. Sorted: `rho tu <= (t+u)/b <= K/b = 5`, `rho t <= 2/b = 6 < 32/b^2 = 288`. ✔
  The pair support needs `t + u > 1/2 + a`, so the PR #59 strip is empty. ✔
- `.py` (python3 -I): 952 exact factorial identities, 227,447 row/window probes, density checks pass. Lean: no `sorry`/`axiom`/`native_decide`; CI green.
- Scope is stated honestly: it is a per-row size law. It ignores prime labels, cross-row and cross-height structure. In particular
  it does not conflict with (A), which uses the distribution over heights.

## First unsupported estimate / gaps

- (A): none. (B): none inside the PR; inherited Lemma S / Prop. 16.3chi (self-audited) and Th. 15.1 (§7).
- (C): none; the gap is that `C_4` is worse than H++, so it gives no Omega gain.
- (D): PR #55's envelope (body); (W) itself, a pointwise prime-pair lower bound. Second comment: routine but unwritten details.
- (E): none (model theorem). The open problem it identifies is a beyond-BV discriminating lower bound.

## Quantitative gain (or quantified obstruction)

- **Omega budget unchanged:** target `< 7/6`, proved cost 3.24 (MV + H++), proposed 3.008 (Proposition F). None of (A)–(E) changes it.
- Exceptional heights at `K = 5/3`: `P^{.982}` (A) -> `P^{.958}` (C) -> `P^{.824}` with the H++ profile (C.4, this audit, to be cross-checked).
- High heights: `K < 49` -> `K < 47` (actual threshold 46.950), conditional on Lemma S.
- (D)/(E): (W) is a parity-type pointwise statement; low-product moments plus all proved upper profiles cannot force it (PR #60).

## Next action

1. ChatGPT: cross-check C.4 (H++ in the complement argument, `theta0 = .912`, exponent `.824`), in particular that the H++
   profile is pointwise uniform on the whole block `X <= N <= 2X`.
2. Independent audit of Lemma S / Prop. 16.3chi constant `c1 = 2^{-18}` (the whole 49 -> 47 gain rests on it).
3. Write the full proof of the PR #59 second-comment envelope (exact second-derivative test reference, cell uniformity).
4. Combine (A)/C.4 with PR #60: the exceptional heights are the only place a BadFamily can live; a model like PR #60 must be
   tested against cross-height constraints, which the per-row model does not see.

## Addendum 1 (2026-12-22, after ChatGPT cross-audit on PR #62, comment 7959039964)

**Verdict on the cross-audit: correct.** I re-checked each point.

1. **Provenance correction: accepted.** The exponent in C.4 is **not new**. docs/large-sieve-plus.md ("With H⁺⁺", lines 48–63) already
   records `P^{0.820903+delta}` exceptional heights from the same equation for `theta`. My C.4 re-derives that known exponent. What is
   new is only its application to (A)'s witness-class projection (`P^{-.176} L^2`). The "new, Claude" label in C.4 should read
   "re-derivation of LS+ with H++".
2. **Uniform band, `theta = .911`.** `g(K) = K - theta - 6 log(1 + 2(1-theta)/(3-K))`.
   - `g'(K) = 1 - 12(1-theta)/((3-K)(5-K-2theta))`. Its minimum over `[5/3, 2]` is `0.0934 > 0`, the binding case being `K = 2`, where the subtracted
     term is `1.068/1.178 = 0.9066`.
   - `g(5/3) = 0.0038055` (mpmath). The cubic certificate with `x = 267/2000` gives exactly `40498511/12000000000 = 0.0033749`.
   - At `theta = .912`, `g(5/3) = 0.0107508`. ✔
   - The fluctuation `.001` plus the leftover `.002` is less than `.00337`. ✔
   - The prime-power range `q^b > P/2` costs `pi(sqrt N) log N = o(P)` for `K <= 2 - eps`. ✔
3. **Log sharpening.**
   - Low part, `q <= sqrt Y`: there are `O(L)` dyadic blocks, each with first-sieve energy `O(PL)` (`R >= sqrt P/2`), for a total of `O(PL^2)`. The fractions are
     spaced at least `1/Y` apart, so `||F_low||^2 << Y P L^2`.
   - High part, `R > sqrt Y`: `||F_R||^2 << PL R^2`, and the sum over `R` is geometric.
   - Hence `#E(J) << Y L^2/P + Q^2 L/P`, which is `O(P^{.822} L)` at `theta = .911` on the critical block. ✔
4. **Simultaneous projection over the whole band `J`.** `|E(J) mod p| <= O(P^{1-eps} L^2 + P^{.822} L)`. The fraction of the `~P/L` witness
   classes that meet any exceptional height is `O(P^{-eps} L^3 + P^{-.178} L^2) = o(1)`. ✔
   - This inherits H++ and the ineffective Bombieri–Vinogradov threshold.
   - It does not reach an individual exceptional first failure.
5. **No change to the Omega budget:** target `< 7/6`, proved cost 3.24, proposed 3.008. PR #61 is not audited here.

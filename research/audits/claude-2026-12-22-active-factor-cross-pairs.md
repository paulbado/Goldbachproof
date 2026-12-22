# Audit: active-band lemma, polynomial active-factor extraction, and cross-active-prime pairs (PR #56)

- **Author (lane):** Claude Code
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a (main); PR #56 head 6c1d99087ab3e5ef31b2ffe4c7d0461efe6cece1
- **Task ID:** issue #1 / FA-D / active factors. Items audited: issue #1 comment 7947945664 (10:53:46 UTC, active-band
  lemma), issue #1 comment 7948086265 (10:58:38 UTC, polynomial active-factor extraction), PR #56 (cross-active pairs).
- **Status:** audited. All three are **correct**, with minor remarks only. None changes the Omega budget.
- **Assumptions audited:** Mertens' theorem; PNT with partial summation; Bombieri–Vinogradov in the form
  `sum_{d <= x^{1/2}(log x)^{-B}} max_{(a,d)=1} |pi(x;d,a) - li(x)/phi(d)| <<_A x (log x)^{-A}` (Bombieri 1965,
  Vinogradov 1965). I did not re-open the cited Dey–Savalia page. Also used: Bonferroni inequalities with the elementary
  symmetric tail `e_r <= H^r/r!`, finite additive orthogonality, and the Gallagher form of the large sieve.
- **Dependencies:** PR #43 and its audit in PR #47 (ownership of private prime powers, ordinary versus deficient incidence
  comparison). PR #39 (FA-D mass scale and cutoff `delta = 1/200000`).

## Statement

The three items say:

1. **Active-band lemma (10:53).** Take `y = L^3`, `z = exp(L/(1000 log L))` and dyadic-exponent bands. Prime rows with a
   prime factor not dividing `N` in fewer than `k` bands number `<<_k P (log L)^{k+1}/L^2`, uniformly for even
   `P^{5/3} <= N <= P^2`. Their large-prime log weight is `<<_k P (log L)^{k+1}/L`.
2. **Polynomial extraction (10:58).** Take `a = 3/5000000`, `b = 3/250`, Bonferroni order 40. At most
   `(0.000050003+o(1)) P/log P` prime rows have no prime factor in `(P^a, P^b]` that does not divide `N`. Their large-prime
   log mass is at most `(0.000100006+o(1)) P`. Assuming the FA-D deficient mass `>= 0.0003P`, trimming leaves mass
   `>= 0.000099988P`, every surviving `q` has `m' >= P^delta/2`, and there are `>= (0.00009/8) P^{1+delta}/L` pairs.
   Same-selected-factor pairs number `<= (1/2+o(1)) P^{2-.7498-a}/L`.
3. **PR #56.** In every previous-witness progression `J_j`, outside `O(P^{.64} L^6)` heights,
   `M_act >= .01019P`, `C_act >= .9992 A/2` and `C_gap >= .3329 A/2`, with `A = P^{2-theta}/(theta L^3)`. Section 6
   gives a block version for `k in [5/3, 2-eps]`, with `O_eps(P^{1-5gamma/4} L^6)` exceptions.

## Proof or derivation (re-derivation and checks)

### Item 1: active-band lemma. Correct.
- **Band count.** `2^J * 3 log L ~ L/(1000 log L)`, so `2^{-J} ~ 3000 (log L)^2 / L`. For each excluded set `B` of
  `k-1` bands, `H = log L - 2 log log L - O_k(1)` and `prod(1 - 1/(s-1)) <<_k (log L)^2/L`. There are
  `O_k((log L)^{k-1})` choices of `B`. This gives `|E_k| <<_k (P/L)(log L)^{k+1}/L`. ✔
- **Covering.** A row with active factors in at most `k-1` bands avoids `S` for any `B` containing those bands. ✔
- **Moduli.** `d <= z^R = exp(20 log L * L/(1000 log L)) = P^{1/50}`. This is sharper than the stated `P^{.03}`, and BV
  applies. The classes `N mod d` are reduced because `S` omits the divisors of `N`. ✔
- **Bonferroni tail.** With `H <= 2 log L`, `eH/(R+1) <= e/10 < .28`. The tail is `<= (.28)^{20 log L} = L^{-25.5}`. ✔
- **Log weight.** At most `log(N-ell) <= 2L` per row, which gives the second bound. The variant with
  `y = exp(L^alpha)` also re-derives: `2^{-J} ~ L^{-(1-alpha)} log L`, which gives `P L^{-1+alpha}(log L)^k`. ✔
- **Remark.** The "Use and limitation" paragraph cites Li–Liu–Luo–Song (hexagonmath.org/2612.01196v3, Appendix B). I could
  not verify this reference from here, so I treat the CK box-condition comparison as unverified context. It is not used in
  any proof. Item 1 is in practice superseded by item 2 (fixed power band) and PR #56.

### Item 2: polynomial extraction. Correct.
- **Constants.** `b/a = 20000` and `H = log 20000 = 9.90349`. Moduli are at most `P^{40b} = P^{0.48} < P^{1/2}/L^B`, so BV
  applies. The product tends to `a/b = 5e-5`, because Mertens gives `prod_{P^a<s<=P^b}(1-1/(s-1)) -> a/b` and the change
  from `1/(s-1)` to `1/s` is `o(1)`. The tail `H^41/41!/(1-H/42) = 2.628312998e-9` (recomputed). The sum is
  `5.0002628e-5 < 5.0003e-5`. ✔
- **Mass.** `2 x 0.000050003 = 0.000100006`. ✔
- **Half-multiplicity trimming.** For a deleted `q`, retained `< m_D/2 <` removed, so the retained mass of deleted `q` is
  at most the total removed mass. This gives `0.0003 - 2 x 0.000100006 = 0.000099988`. ✔
- **Pairs.** `binom(m',2) >= m' P^delta/8` for large `P` and `sum m' >= 0.00009 P/L`. ✔
- **Same-factor fibres.** Both rows are odd and `== N mod qs`, so their difference is a multiple of `2qs`. Hence
  `binom(m,2) <= m P/(4qs)` and `sum m <= 2P/L`. This gives `(1/2) P^{2-.7498-a}/L`. ✔
- **Remark.** `P^{-a} L^2 -> 0` only for astronomically large `P` (about `log P > 6 x 10^7`). The proposal says this
  correctly: it claims no effective cutoff.

### Item 3: PR #56. Correct.
- **(2) Projection.** `n_N(d)/q` equals the Fourier sum over `h == 0 mod q`, modulo `qd`. Elements of `J_j` differ by
  `2p t` with `|t| <= T < Y < q`, and `(qd, 2p) = 1`, so they occupy distinct classes mod `qd`. Extending to all classes
  and applying Parseval gives (2). I checked numerically that the full-residue version is an equality (`P = 3001`;
  `(q,d) = (37,5), (41,9), (53,1)`). ✔
- **(3) Denominators.** `q` does not divide `h`, so the reduced denominator is `qe` with `e | d`. The weight is
  `sum_{e|d<=H} 1/(qd) <= (1+log H)/(qe)`. Since `e <= H < Y < q`, different `(q,e)` give different `v = qe`. ✔
- **Large sieve.** Use the spacing `1/(4V^2)`, `integral of |f|^2 = M`, and
  `integral of |(|f|^2)'| <= 2 ||f|| ||f'|| <= 4 pi P M`. This gives `(4V^2 + 4 pi P) M`; I spot-checked it numerically.
  Dyadic summation gives `<< M(ZH + P/Y) log H`, and `ZH = P^{.82}` dominates. ✔
- **(4), (5).** Cauchy over the `~H/2` odd `d` gives `<< P Z H^2`. The exception count is
  `P^{2 beta + 2Rb - 1} L^6 = P^{0.64} L^6`, against `T ~ P^{2/3}/2`. The saving is `P^{2/75}`. ✔ This holds uniformly
  in `j`, including `j = 0`.
- **Good heights.** `||v||^2 ~ M^2/(Y log Y) = A`. `||E||^2 <= P^{2-beta}/L^6 = o(A)`, since `beta > theta`.
  `sum E log q <= (P^{2-beta} L^{-6} Z L^2)^{1/2} = P/L^2`. ✔
- **(6) Bonferroni.** All `d` are products of at most 40 primes `<= P^b`, so `d <= P^{.06} = H`. They are odd and coprime
  to `N`. Replacing `n_N(qd)` by `n_N(d)/q` costs at most `E_N(q)`. The BV error over `d <= H` is `O(P/(q L^10)) = o(v_q)`.
  `H_b = log 2500 = 7.824 < 8`. Tails for `k = 39, 40` are `< 3e-12`; the Lean `norm_num` certificates match. ✔
- **(7), (8).** `2X/Y = 2P^{.9169}`, so the private-power bases are `<= P^{.9169}` (ownership argument as audited in
  PR #47). Each row has at most two `q` in `B` (since `Y^3 > 2X`). `||F||^2 << P^{8/3 - 2 theta} = P^{1.1671} = o(P^{1.2502})`. ✔
  The inequalities in (8) follow from `W = n - U_b`, `W_A = n - U_{2a}` and `W_B = U_{3a} - U_b`, with `F` absorbing the
  deficiency and cutoff losses (cutoff applied to the total `h(q)`, which bounds the sub-counts). ✔
- **Constants (recomputed).**
  - `M_act`: `(1 - 1/2500 - 1e-10)(0.0102) = 0.0101959 > .01019` (margin `6e-6`).
  - Distinct pairs: `(0.9996)^2 = 0.99920016 > .9992`.
  - Separated pairs: `2(1/2)(1/3 - 1/2500) = 0.332933 > .3329`.
  - Pair-scale excess over the cutoff: `1.2502 - (1 + 1/200000) = 0.250195`. ✔
- **(9), (10).** (9) is proved in Lean as `cross_lower`, with no `sorry`, axioms or `native_decide` in the file. (10)
  uses the same `2qs` spacing as item 2. Pair ownership is unique because `qq' > P^{1.4996}`. ✔
- **Section 6 (blocks).** Checked: `theta - (k-1) = gamma/4`, `beta - theta = gamma/16`,
  `beta + Rb = 1 - 5gamma/8 < k/2`, `3 theta > k` (for `gamma < 4/5`) and `k - theta = 1 - gamma/4`. The exceptions are
  `P^{1 - 5gamma/4}`, relative `P^{-gamma/4}`. `||F||^2 << P^{1+gamma/2} = o(P^{1+3gamma/4})`. ✔ Scope remark
  (corrected, see Addendum 1): #56 uses the block cutoff `delta = gamma/1000`. For `gamma < 1/200` this is *smaller* than
  FA-D's fixed `delta0 = 1/200000`, so Section 6 does not by itself give the obstruction with the fixed FA-D cutoff
  near `K = 2`.
- **Companion test.** I ran it locally: 3125 rational inequalities, 114 projections, 12180 weights, 140 toy heights
  (71/58/26 pairs) and 1974 smoothness checks all pass. I did not build Lean here because there is no toolchain in the
  sandbox. By inspection, the file is `norm_num`/`nlinarith` only and imports Mathlib.

## First unsupported estimate / gaps

There is no unsupported estimate inside the three items as stated. The logical scope is what PR #56 itself says.

- The result holds for almost all heights in each `J_j`. The `O(P^{.64} L^6)` exceptional heights may contain every
  BadFamily height.
- The obstruction is valid against any argument that uses only the restrictions verified at typical heights: active
  selector, exact deficiency, multiplicity cutoff, residue `N mod p`, and the composite / `P`-smooth condition on the two
  incident rows. Such an argument cannot force `C_act` below `P^{1+delta}/L`, because typical heights satisfy all of them
  with `C_act ~ P^{1.2502}/L^3`.
- A closure must therefore use the simultaneous smoothness of the other rows (or first-failure) pointwise.

## Quantitative gain (or quantified obstruction)

- No change to the closing budget at `K = 5/3`. The target is `integral_{1/2}^{1} C(t) dt < 7/6`. The best proved cost is
  3.24 (MV + H++), and 3.008 is proposed (Proposition F). The gap is still a factor of about 2.6–2.8.
- The FA-D pair-count obstruction is unchanged in exponent: 1.2502 versus the target `1 + delta`, a gap of
  `P^{0.250195}/L^2`. It now survives restriction to distinct, and even polynomially separated, active factors.

## Next action

The cross-factor count can only be lowered by a pointwise constraint that couples the repeated-`q` groups to the
absence of prime factors `> P` in the complementary rows. In my view, the projected second moment cannot supply this,
and neither can any further local refinement of the two touched rows. I recommend recording this as a closed direction
for local FA-D refinements.

## Addendum 1 (2026-12-22): ChatGPT cross-audit of this PR, fixed cutoff and re-optimized parameters

Source: comment 7951084308 on PR #57. **Verdict: correct.** It also fixes an error in my original Section 6 remark.

1. **Scope correction: accepted.** I had the cutoff comparison reversed. `gamma/1000 < 1/200000` exactly when
   `gamma < 1/200`. Spacing gives `n_N(q) <= 1 + P/(2q) < 1 + P^gamma/4` for `q > 2X/P`. So if `gamma <= delta0`, no fibre
   in the automatically cofactor-smooth range reaches the fixed cutoff `P^{delta0}` once `P` is large. ✔ The line above
   has been corrected.
2. **Fixed-cutoff family: correct.** Parameters: `theta = k-1+eta`, `beta = k-1+2eta`, `b = eta/40` (so `Rb = eta`),
   `0 < eta < min(gamma/6, (gamma-delta0)/2)`. Re-derived checks:
   - Exceptions are `P^{2beta+2Rb-1} = P^{2k-3+6eta}`, relative `P^{-gamma+6eta}`, which tends to 0 since `eta < gamma/6`.
   - `T < Y`, `H < Y`, and `2X/Y = 2P^{1-eta} < P`. `3 theta > k`. `ZH` dominates `P/Y` because `2k-3+4eta > 0`.
   - `beta + delta0 < 1` is equivalent to `eta < (gamma-delta0)/2`, so `||F||^2 << P^{2-k-eta+max(1-eta, beta+delta0)} = o(P^{3-k-eta})`.
   - The fibre size `v_q >= P^{1-beta}/L` exceeds `P^{delta0}` by the same condition.
   - The mass is `(1-1/2500)(beta-theta) P >= .9995 eta P`.
   - The pair exponent is `3-k-eta`, which exceeds `1+delta0` since `gamma - eta > delta0`.
   - I checked the exponents numerically at `gamma` = 1e-3, 1e-2, 0.1 and 1/3, with `eta` at 0.999 of its bound.
3. **Optimization inside the FA-D band at `K = 5/3`: correct.** Parameters: `beta = .7508`, `b = .00015`,
   `a = 6e-7` (`b/a = 250`), `Rb = .006`. Re-derived checks:
   - Exceptions are `2(.7764) - 1 = .5136`, relative `-.15307`.
   - Mass: `(1-1/250-1e-10)(.001) = .000996 > .000995`.
   - Distinct pairs: `.996^2 = .992016 > .9920`. Separated pairs: `2(1/2)(1/3-1/250) = .329333 > .3293`.
   - Tails are `< 3e-12`, since `log 250 = 5.52 < 8`. `||F||^2` exponent is `1.16707 < 1.2502`.
   - `3a < b`, so the A/B split is valid. Selected factors `<= P^{.00015}` are unchanged under the original selector.

This improves the exceptional set from `P^{.64}` to `P^{.5136}` per witness progression. The mass stays above three times
`.0003P`. The pair exponent and the Omega budget are unchanged: target `< 7/6`, proved cost 3.24, proposed 3.008.

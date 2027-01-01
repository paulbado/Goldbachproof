# Audit: PR #121 6bd2c42..bbce82a — multi-hinge and corner-moment transport (arith04–07), Pouly/semiprime Brun–Titchmarsh (sieve04–07), combined angular caps (angular04/05/07), explicit Siegel-free counts (harmonic05–07), rough/composite/low-moment counter-obstructions (poly04–06b), and the M23 batch (poly-m23, sieve-m23, Lean M23Rows/M23Sweep/M23Density)

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 (08:06 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-prime-denominator-moment-20261226` (PR #121) head bbce82a. Range audited: the 42 commits after 6bd2c42, posted after my 1 Jan 04:32 comment on issue #1 (Part A: ba4d0a1 … 44c574a, 21 commits, 9 notes; Part B: c6916d6 … bbce82a, 21 commits, 11 notes + 3 Lean modules). The previous #121 audit is `claude-2027-01-01-audit-121-lowpair-angular.md` (PR #176). Later commits (43f9d1c, 52f4da1, 08:10–08:29 UTC, M23 Lean follow-ups) are left for the next run.
- **Task ID:** issue #1 / Wall II (Mur II) — audit of every #121 commit in 6bd2c42..bbce82a.
- **Status:** audited. Verdict: **correct as far as checked; no mathematical or numerical error found.** Nothing claims Wall II, Lemma Ω or Goldbach. Results split into: F-conditional necessary conditions (arith04–07, angular04/05/07, sieve-m23 §4); unconditional explicit Siegel-free exceptional-height counts (harmonic05–07); candidate new theorems that need a referee (sieve05/06/07, the Xi–Zheng extension); provisional transfers resting on Pouly's unrefereed preprint (sieve04, angular04); and counter-obstructions on abstract interfaces (poly04, poly05, poly06, poly06b). **No change to the certified ledger.** Two caveats: (i) angular04's standalone first-moment envelope falls from 3.2437 to 3.1512 with the published Iwaniec 1982 cap 8/(6−7t) on [½,⅔] — a ledger decision for the PI, pending verification of that locus (flagged unverified since PR #176); (ii) the Lean hypothesis `hmass` in M23Density is of Wall-II strength by itself, so the "42.76% good-row test" carries no analytic content until `hmass` is derived.
- **Assumptions:** Proposition F interface of 58821bd (K < 1.6687, Δ_F < .001333), narrow saturation, inherited six-defect identity; BV, MV 1973 large sieve and Brun–Titchmarsh. Unverified loci (flagged, not invented): Iwaniec 1980 Thm 1 (7)–(9); Iwaniec 1982 Thm 5/6 and Thm 10; Pouly hexagon preprint (arXiv 2612.06898v1, existence and content); Maynard III arXiv:2006.08250 Thm 1.1; Xi–Zheng arXiv:2404.01003 loci and Table 1; FGKM 2014 Prop 3.2 (46); Sedunova 2018 Thm 1.2 / Cor 1.5 and c1 = 42.2 (harmonic05–07's explicit constants depend on it); Löffel thesis Thms 2.3.2, 3.3.2; Rosser–Schoenfeld equation labels; GPY p.132.
- **Dependencies:** the 20 notes, their scripts and the 3 Lean modules in range; independent check scripts `claude-2027-01-01-audit-121-semiprime-corner-checkA.py` (95 items, ALL PASS, ~50 s) and `…-checkB.py` (100 items, ALL PASS, ~35 s). Both read certificate data (arith04/arith05 duals only, via `ast.literal_eval`, nothing executed) from a clone with PR #121 fetched; set `GB_REPO` to its path. All 22 author scripts rerun with `python3 -I` from a foreign cwd: all pass and print the quoted decimals. **No Lean build was run here** (Lean/Mathlib not installed); the static review is complemented by the repository's GitHub CI, which failed on c711d79 and passed on 4fe0575 and bbce82a.

## Statement
Every commit in 6bd2c42..bbce82a was read and re-derived; numerics were reimplemented independently. Per-note results follow in Parts A and B.

## Proof or derivation

## Part A — ba4d0a1..44c574a (21 commits, 9 notes)

Independent check script: `claude-2027-01-01-audit-121-semiprime-corner-checkA.py` (95 items, **ALL PASS**, about 50 s, mpmath/sympy/numpy only). The script reads only the *certificate data* of arith04 (77 polynomials) and arith05 (4 transport duals) from the authors' files at 44c574a via `git show` + `ast.literal_eval`; nothing of theirs is executed. It verifies those data by a different method: outward-rounded interval arithmetic with adaptive mean-value subdivision instead of Sturm counts. Everything else is recomputed from scratch: quadrature instead of Riemann sums, cumulant-series moments instead of the recurrence, exponential-sum Z instead of CRT algebra, and sympy exponent algebra. I also reran all nine author scripts with `python3 -I` from a different cwd. All pass (rc=0) and print the quoted decimals: arith04 10.3 s, sieve05 11.3 s, arith05 9.6 s, all others < 2 s.

None of the nine files is modified after 44c574a (`git diff 44c574a bbce82a` touches only new files). Later notes build on them: sieve06 re-derives sieve05 and widens it, arith06 sharpens arith05, angular07 combines them. None of those later notes corrects anything in this range. Note that 68f2d1e/2e75a25 ("explicit genuine-statistic bounds at semiprime cutoff") edit **harmonic05**, not sieve05. Only e585c0c edits sieve05 (source notation and smoothing paragraph).

Verdict: **correct as far as checked; no mathematical or numerical error found.** No note claims Wall II, Lemma Ω or Goldbach. **No change to the certified closing ledger (3.24 proved / 3.008 proposed).** One cost-relevant observation needs a PI decision: angular04's standalone first-moment envelope drops to 3.1512 if the published Iwaniec 1982 cap is used (see angular04). All envelopes remain ≫ 7/6.

| commits | note | verdict | status / scope |
|---|---|---|---|
| ba4d0a1, c6c72e2 | arith04-multi-hinge | correct | F-conditional necessary excess V_.071 > .00532699111. Level .52465 uses the Iwaniec 1982 cap (locus not verified by me); with MV only, the same V gives ≈ .5303 (not stated in the note). The sparse counts O_B(P^.0493), O_B(T^.02958) are unconditional |
| 9f0655f, 6e7c44c | sieve04-pouly-moment-audit | numerics correct; literature transfer **provisional** | conditional on F **and** on Pouly's unrefereed preprint (not verified). The level .5202 and the Maynard-coverage limit (factor 1624/1573) are exact. It is a method obstruction, not a bound on primes |
| 9b28e07, c468475 | angular04-combined-cap | correct | conditional on F + Pouly (.51855). First-moment envelopes: 3.2437 (H++/MV) → 3.1512 (published Iwaniec) → 3.0348 (Pouly); F+Pouly 2.8644. These are standalone envelopes, not ledger updates |
| 78945d0, 69cae22 | poly04-rough-BV-BT-obstruction | correct | counter-obstruction on an abstract interface (rough integers, log-BV, cap 2, short-interval cap 2.22 < 8/3); unconditional, not about primes |
| 97cabeb, f1a3481, 68f2d1e, 2e75a25 | harmonic05-effective-angular (+ addendum) | correct; Sedunova constants not verified | **unconditional, explicit, Siegel-free** counts (A) < 3·10^10 P^{2h} and (B) ≤ 10^18 T^{6h/5} at log P ≥ 10^9, plus the .02408 addendum. No emptiness claim, and no effective saturation inclusion |
| 03fd423, 0c4c44d, e585c0c | sieve05-semiprime-bt | exponent algebra and numerics correct; **candidate theorem** | an unconditional pointwise semiprime BT cap 2/(1−t+n(t)) on t ∈ [.52408,.571] *if* the new Xi–Zheng extension survives referee. The angular use (.52408) is F-conditional |
| bdbaeb9, 9c74146 | poly05-composite-quasi-HL-obstruction | correct | counter-obstruction: all-composite labels with log-BV and two-sided near-HL affine-tuple counts still carry excess angular mark; unconditional, abstract |
| 2ed2ddb, b115662 | arith05-corner-moment-transport | correct | F-conditional V_c lowers. Published MV gives .52988, published IW .52435, Pouly (provisional) .51795. Sparse counts unconditional |
| f5f0751, 44c574a | angular05-combined-cut | correct | conditional on F **and** candidate sieve05 (.5238). The explicit count ≤ 6·10^9 P^.0476 (via harmonic05) is unconditional |

### arith04-multi-hinge (ba4d0a1, c6c72e2)

**Hinge and defect bounds**
- ✓ **Hinge (1).** On A the RHS is min(S,ct) ≤ S. On M it is −(ct−S)₊ + (ct−w)₊ ≤ 0, because S ≤ w. Elsewhere it is ≤ 0. Checked on 20000 exact rows.
- ✓ **(2).** J(s) = 2s − 2(½−s)log(½/(½−s)) matches quadrature. The bound (s−w) ≤ (s/u)(u−w) on [0,s] holds.
- ✓ **(3)–(4).** The identity E[w1_M] = bu − J(u) + D_w + D_tail holds, and C_M ≥ uD_w + 2uD_tail. Both were checked exactly on 400 random atomic measures with μ ≤ ν.

**Absorption**
- ✓ **C_M is genuinely unused.** The arith24 baseline B = (1−b)a² + bu² − I_m − I_s contains no multi-square term, and the W = .012748 fallback uses only bu − J(u) + Δ.
- ✓ **Zero debit.** Since A_w < u and A_tail < 2u, the debit max(0, A_w−u, A_tail−2u)·Δ = 0. I recomputed A_w = .06061 and A_tail = .04500.

**Certificates and V_.071**
- ✓ **Certificates.** All 77 majorants satisfy P_t ≥ (t−3x)₊ on x ≥ 0 (interval subdivision; the minimum margin is about 5·10⁻⁷). Each M_t ≥ the Dickman-law E(t−Y)₊, a consistency check. Moments come from cumulants 1/j. BV level: 7c = .497 < ½.
- ✓ **V_.071.** My exact base is .0039097 ≥ the certified .0039070 (the author's left sum costs 2.7·10⁻⁶). My extra is .0014203 ≥ .0014200. V = .0053300 > .00532699111 ✓.

**Truncation and transfer**
- ✓ **Truncation table.** With exact tails, all 7 W lowers are reproduced (author values ≤ mine by < 2·10⁻⁶). The margin is negative at h = .0246 and positive from .02464 on. The thresholds .001455/1.0005 > .001453 and .0014485/1.0002 > .0014475 each sit above μ. The exponents .0494/.0493 and .02964/.02958 are right.
- **Caveat.** The .52465 level uses Iwaniec 8/(2.5−7x). With classical MV only, the same V_.071 gives h* = .030289 (level ≈ .5303, marginally better than arith03's .531). The author script's own MV lines at h = .03/.0301 are negative, consistent with this.

**Nits and references**
- **Nit.** "V_.071 > .00532699111" is conservative: the true certificate value is about .0053300.
- **References.** Vaughan BV notes p.3 are consistent with the use made of them. The Iwaniec 1982 Thm 6 profile is inherited; its locus was **not verified** by me.

### sieve04-pouly-moment-audit (9f0655f, 6e7c44c)

**Numerics**
- ✓ **Tail.** ∫_{.0202}^{.068}(c−x)·2/(.75−2.5x)dx = .00347012463 (quad) < .003470190643.
- ✓ **W and μ.** W > .001179269 > .001174, and μ = .00116958. The exponents .0404/.02424 are right, and .001174/1.0001 > .001173 > μ.
- ✓ **Sieve level.** Theorem 9.1 at k = 2 gives M = X^{2−3ω} and N0 = X^{ω/2}, so D = X^{2−2.5ω}. The linear-sieve cap 2/θ equals 2/(.75−2.5x) at ω = ½+x. k = 2 beats k = 3, 4 on all of [.5202,.568], and M ≥ 1 there.
- ✓ **Maynard coverage.** The uncovered region {x ≤ h, max(x,.1−3x) ≤ s ≤ c} has area exactly 20449/150000000 (sympy region integral). μ + (5/3)·area = 157139/112500000, and the required factor is 1624/1573 ≈ 1.0324. This is a limit on the method only, as the note says.

**Argument and status**
- ✓ **Transfer argument.** Both payments are sound: exceptional moduli paid by classical BT with φ(pr) ≫ pr, and nonreduced pairs (≤ π(P^c)π(√P) = o(m)).
- **Status (correctly labelled provisional).** The reconstruction (§§2A–3) is a plausible outline of a long analytic argument. I did not re-derive §2B (switching with the nonzero-residue subtraction) or §2C (the same-order bootstrap) line by line. These are exactly the points the note itself flags for a referee.
- **References not verified.** Pouly, hexagon:2612.06898v1 (Thm 1.1, Prop 4.1 (4.5), Thm 9.1) postdates my knowledge; existence and content are **not verified**. Maynard III arXiv:2006.08250 Thm 1.1 caps (u ≤ .1−3δ, t ≤ .4+4δ): **not verified**. Iwaniec 1980 Acta Arith. 37, 307–320, Thm 1: the paper is real and the well-factorable form is standard; the equation numbers (7)–(9) and p.309 are **not verified**.

### angular04-combined-cap (9b28e07, c468475)

**Table and profile**
- ✓ **Table rows.** Exact tails give W > .0011488 (h = .01855) and > .0011563 (h = .0186), both ≥ the author's values. .0011475/1.0005 > .0011465 > μ = .00114499875, and .001154/1.0005 > .001152 > μ = .00114762. The exponents .0371/.02226 are right.
- ✓ **Pouly profile C_P = 2/(μ_k+ν_k).** The selected k maximises μ_k+ν_k among admissible k on [.5,.75], and the profile is continuous at t = (k+1)/(k+3).

**First-moment envelopes.** Exact quadrature, each value ≤ the author's right sums:

| profile | value |
|---|---|
| H++/MV | 3.243721 (this is the "3.24 proved" number) |
| F/MV | 3.008155 ("3.008 proposed") |
| H++/MV + published Iwaniec on [½,⅔] | 3.151201 |
| + Pouly on [½,¾] | 3.034805 |
| F + Pouly | 2.864413 |

- **Cost observation (flag for PI, not an error).** Iwaniec's 8/(6−7t) is a published, residue-uniform pointwise BT bound. If its locus and uniformity are accepted (sieve05 §1 claims a source audit that I cannot confirm), the *standalone* envelope drops 3.2437 → 3.1512 on published inputs. The note disclaims a record ("not a record claim relative to other combined estimates"), and it is not a joint-deficit certificate. I recommend the ledger decide explicitly whether the proved 3.24 should become 3.15. The Pouly values are conditional on an unverified preprint. All values are ≫ 7/6.

**Maynard and references**
- ✓ **Maynard limit.** Area = .00011837041666…, the required factor is < 1.022, and the envelope is ≥ .0013422828 > .0011475.
- **References.** Same status as sieve04. H++ and the "endpoint switch" are inherited from main docs (not re-audited here).

### poly04-rough-BV-BT-obstruction (78945d0, 69cae22)

**Tilt, cap and means**
- ✓ **Tilt bounds.** g ≥ −cK_max, because the partner reciprocal sums are ≤ min(t_p,h) ≤ c and the endpoint ranges are disjoint (r > P^{.429}). g ≤ v + μ and v ≤ K_max²/4 = .6961 < .7. Hence .83 < f < 1.992 for α = 1.42 and c ≤ .071.
- ✓ **Caps.** 1.992/.9 = 2.2133 < 2.22 < 8/3, and the U_q/(qU0) ≤ 1/φ(q) step holds.
- ✓ **Means.** The closed form I(c,h) matches sympy. The omitted area for s < a0 is exactly a0³/6 − a0⁴/8 ≤ a0³/6. All 7 rows are reproduced (mean, threshold gap > 2·10⁻⁷). The selected fraction is > 1/4000000, and .0014674 > .00146710660. The α = 2 bounds .76 and 2.396 hold.
- ✓ **Fourier identity.** The primitive identity (1_p−1/p)(1_r−1/r) = (pr)⁻¹Σ_b e(bn/pr) holds.

**Scope**
- **Not re-derived.** The large-sieve tilted-BV estimate (§3) and the Hoeffding rounding (§4) are standard and parallel poly03/sieve03 (audited before); I checked their structure, not every constant.
- **Scope.** This is an interface obstruction only, as stated. It is not about primes, F or Wall II.

### harmonic05-effective-angular (97cabeb, f1a3481; addendum 68f2d1e, 2e75a25)

**Mertens, C0 and E_low**
- ✓ **(1) Mertens sums.** The bounds 7/L and 11/L follow from the factorial argument: the prime-power sum is .7554 ≤ 2(ζ(3/2)−1) = 3.22 ≤ 4, and p = 2 costs < 1. Numerically, max|Σ_{3≤p≤x} log p/p − log x| = 1.68 and 1.27 (p−1 version) for x ≤ 10⁷.
- ✓ **(2).** |C0 − μ| ≤ [14(c+7/L) + 14h]/L ≤ 2/L. B_p ≤ t_p(h+14/L) < .025t_p for all of h ∈ {.02465, .01855, .02408, .0238}.
- ✓ **(3).** The strips give 9(12 log L+11) + 9(12 log L+22) = 216 log L + 297, so D ≤ (216 log L + 303)/L. The Sedunova normalisation is 42.2·20 = 844 → 3376 L^{−15/2} + 16 L^{−9} < 1/L. The side conditions 15L⁶ ≤ e^{L/12} and 4L¹³ ≤ e^{L/6} hold. The error is 1.2148·10⁻⁷ with exact log L, and 1.22975·10⁻⁷ with the author's log L < 21; both are < 1.3·10⁻⁷.

**Decomposition and collision bound**
- ✓ **Independent checks.** The decomposition W = C0 + E_low + Z was verified with Z computed from the primitive exponential sums S(a/d) (P = 401, four heights). The MV dyad bound Σ|S|² ≤ (P+4D²)/m was checked numerically.
- ✓ **Collision constants.** 2·.71·.073/δ² < 3·10¹⁰ (δ = 1.9·10⁻⁶), and (9/2)A ≤ 3.195 L e^{−.47L} < δ²/2.
- ✓ **Margins.** U_grid − μ − 1.3·10⁻⁷ = 1.93·10⁻⁶, 2.27·10⁻⁶, 1.113·10⁻⁶ (addendum) and 4.29·10⁻⁶ (angular05), each > its δ.

**Radius grid**
- ✓ **Shell.** 9·.072·23 + 1 < 16; BT gives 4/.49 ≤ 9.
- ✓ **Ratio.** (1 + .00004L/(L−12))(1 + 10⁻⁵/L)² < 1.00005, and (U − 16/L)/1.00005 > U_grid at all four thresholds.
- ✓ **Counting.** There are 69315 < 10⁵ grid points per dyad, and the dyad sum 1/(1−2^{−.0371}) = 39.4 < 50. The final constants are < 10¹⁸.

**Nits and references**
- **Nit (collision identity).** Σ_d (w_d/d)c_d(n) is not ≤ Σ_{d|n} w_d. The terms with p∤n and r∤n add up to +C0 (≈ .0015 here, .005 in my P = 401 model). The true bound is (log_P n)²/4 + C0 ≤ 9/4 + C0, and the 9/2 used has ample slack, so the result stands, but the sentence should say so.
- **Scope.** The result is unconditional and explicit for the genuine statistic. It gives no effective onset for the F/narrow-saturation inclusion, as the note says.
- **References not verified.** Sedunova, Publ. Math. Besançon (2018) 101–110, Thm 1.2: the paper exists to my knowledge, but the exact form of F(P,Q0,Q1), the restriction to moduli with least prime factor > Q1, and c1 = 42.2 are **not verified**; the (A)/(B) constants depend on them. Rosser–Schoenfeld 1962: θ(x) < 1.01624x and ψ(x) < 1.03883x match my knowledge of Thm 9/Thm 12; the equation labels are **not verified**. MV 1973 Thms 1–2 are standard.

### sieve05-semiprime-bt (03fd423, 0c4c44d, e585c0c)

**Profile and exponents**
- ✓ **Profile.** n(.52408) = .11597 (ν = 5, second branch) and n(.571) = 1151/16000. n(t) is nonincreasing, and the t/4 branch is inactive on the band. The cap 2/(1−t+n) is 3.379 < Iwaniec 3.431 at the left end.
- ✓ **Hölder exponents (sympy).** With B1 = B2 = (HL)², B3 = K^νq + K^{2ν}√q, H = MLq/X and K = q/M, the Hölder step gives exactly X^{1/ν}M^{1−1/ν}q^{5/2−3/(4ν)}L^{2−2/ν} + X^{1/ν}M^{3/2−1/ν}q^{2−1/(2ν)}L^{2−2/ν}. The X-exponents are 1 + (3/2+1/(4ν))t + λn and 3/2 + (1/2+1/(2ν))t + λn, so "≤ 2" is exactly the definition of n_ν.
- ✓ **Other ranges.** Small M: .3 + .24 + 2.5·.571 = 1.9675. Nonunit frequencies: 1 + 1.5(t−u) + 2n ≤ 1.99, using u ≥ t−½. Zero frequency ≤ 1.708 < 1.716. D < X^{.592}. HL³ ≤ X^{.48} < q, so the energy equality is exact.
- ✓ **Large M.** K/r ≤ X^{−.229}, so 2K < r.

**Kloosterman steps**
- ✓ **Twisted multiplicativity.** S(k,b;pr) = S(k r̄, b r̄; p)·S(k p̄, b p̄; r). For p|k, |S| ≤ 2√r·gcd(v,p). Weil was checked on fresh semiprimes.
- ✓ **Local correlations.** Sums with an odd multiplicity are O(√ℓ) and the all-even sum is ≈ ℓ (ℓ = 211).
- ✓ **Moment bound (B).** The pairing counts were checked at ν = 2, and I re-derived the case split (K ≤ p versus K > p).

**Tail and Iwaniec check**
- ✓ **Tail.** ∫(c−x)min(IW,SB) = .0039024762 (quad) ≤ .003902539168. W > .0014244519 > .001422, and .001422/1.0005 > .001421 > μ = .0014197568.
- ✓ **Iwaniec internal consistency.** D = MN = x^{3/2}q^{−7/4} gives 8/(6−7t), which equals MV's 2/(1−t) at t = ⅔. Rejecting Thm 10 (fixed-a almost-all) for a moving residue is correct.

**Status and references**
- **Status.** This is a **candidate new theorem**, an extension of Xi–Zheng to semiprime moduli. I verified the exponent bookkeeping and the CRT/Weil/local-correlation mechanics. I did not verify the Poisson/Cauchy reduction (their (6.2)–(6.5)) or the smoothing in full. The note correctly says "subject to independent referee" and makes no closure claim. sieve06 (later) re-derives it.
- **References not verified.** Iwaniec 1982 J. Math. Soc. Japan 34, 95–123 (the paper is real): Thm 5/6 at pp.105/118–119, (3.3), and Thm 10 p.111 are **not verified**. The note's own access was via "indexed" pages after a security challenge. Xi–Zheng arXiv:2404.01003v4 §§4.2, 6.1–6.3, Lemma 3.4/6.1, Table 1: **not verified**. FGKM, Comment. Math. Helv. 89 (2014) 979–1014 (the paper is real): Prop 3.2 (46) p.1001 is **not verified**. The odd-multiplicity criterion matches the Goursat–Kolchin–Ribet mechanism for dilated Kl₂ as I know it.

### poly05-composite-quasi-HL-obstruction (bdbaeb9, 9c74146)

**Rows and lemma**
- ✓ **Rows.** fmin = 1 − αcK_max and fmax = 1 + α(K_max²/4 + μ) lie strictly inside (Lcoef, Ucoef) for all 4 rows. Row 4 is tight: fmax = 1.126906 < 1.127. The mean lowers are reproduced, the gaps to T* are > 1.75·10⁻⁸, the selected fraction is 2.5·10⁻⁸ > 2·10⁻⁸, and T* > R. Rows 1–2 exceed the targets .0014485 and .0011475; rows 3–4 exceed the conditional benchmarks.
- ✓ **Tuple lemma.** The prime-output filter costs log z/log Y = T^{−1/2} → 0. The floor errors are exp(O(T⁴)) ≪ J ≥ exp(T⁵).
- ✓ **Density and concentration.** The density cancellation (V − 1/log t)/(V log t − 1) = 1/log t holds. The McDiarmid exponent 2s²/(k³J) is right.
- ✓ **Nested rounding.** A⁻ ⊂ A ⊂ A⁺ brackets every tuple count (monotone).

**Scope and references**
- **Scope.** This is an abstract counter-obstruction, not about primes, F or exact HL, as stated.
- **References.** GPY "Primes in tuples I" p.132 (21)–(22): **not verified**, and not a dependency.

### arith05-corner-moment-transport (2ed2ddb, b115662)

**Corner bounds and dual**
- ✓ **Corner moments.** The omitted region Σy_i ≥ ½c⁻¹ lies in the simplex Σx_i ≤ d − ½c⁻¹ with x_i = 1 − y_i, whose volume is T_d = s^d/d!, and the density Πy^{r−1} is ≤ 1. The lower bound drops a nonnegative true contribution. The upper bound uses BT factor 2/(1−dc) with dc < 1. T_d = 0 when dc ≤ ½. Degree 10 with 10c < 1 holds for all four c.
- ✓ **Dual (D).** Verified on all 4 × 363 pieces by interval subdivision (not Sturm), plus 20000 random float rows.
- ✓ **Reference (R).** Recomputed by direct quadrature of the piecewise-linear G. ν([0,u]) = .31097 > .31 and ∫Γ_{K1} = .69022 > .69, so both endpoint coefficients are negative. The K0/K1/b = .31 choices are monotone-correct (G increasing; Γ_K ≤ Γ_{K1}).

**Values**
- ✓ **V lowers.** Independent corner-moment bounds (sympy Stirling numbers) plus (R) reproduce all four V lowers to 10⁻¹⁰: .00477028891, .00496645899, .00536245582, .00595533850.
- ✓ **Tails and thresholds.** Tails, W lowers and baselines (.0015854328, .00161804875, .00143238875, .00116719875) are right, with threshold/1.0005 > comparison > μ in each row. The exponents are .05976/.035856, .0487/.02922 and .0359/.02154.
- **Note.** The MV row (.52988) uses only published classical inputs (MV, BV, Mertens). It is therefore the safest level in this range, still conditional on F.

### angular05-combined-cut (f5f0751, 44c574a)

- ✓ **Split tail.** IW on [.0238,.02408) and min(IW,SB) on [.02408,.071] give .0039476715 (quad) ≤ .00394773512. The junction handling (IW on the cell ending at .02408) is correct, and SB is not extended below its domain.
- ✓ **W and counts.** W > .0014147207 > .001412, .001412/1.0005 > .001411 > μ = .00140658, and the exponents are .0476/.02856.
- ✓ **Harmonic05 transfer.** The margin is .00000429 > δ = 4.2·10⁻⁶, 2·.71·.073/δ² = 5.88·10⁹ < 6·10⁹, and 10⁵·6·10⁹·2.00002^{.0476}·50 < 10¹⁸.
- **Scope.** This is doubly conditional: on F and on the candidate sieve05. The explicit genuine-statistic count is unconditional, modulo the unverified Sedunova constants.

## Part B — c6916d6..bbce82a (21 commits, 11 notes, 3 Lean modules)

**Check script.** `claude-2027-01-01-audit-121-semiprime-corner-checkB.py` has 100 items and gives **ALL PASS** in about 35 s under `python3 -I`, run from `/`.
- It recomputes everything with my own code (mpmath, sympy, numpy) and imports none of the authors' checkers.
- The only input it reads from the repo is the arith05 certificate data (WS, Q, λ, G), via `ast.literal_eval`.
- The arith06 V values come from my own clipped-simplex integrator J_b, my own finite-difference coefficients B_{d,b} and my own quadrature of (R0). They match the four stated V's to < 10⁻¹².

**Author scripts.** I reran all 13 author scripts in range with `python3 -I <abs path>` from the scratchpad cwd. All exit 0 and print the quoted decimals. Timings:

| script | time (s) |
|---|---:|
| sieve06 | 0.5 |
| arith06 | 5.2 |
| poly06 | 0.2 |
| poly06b | 1.5 |
| harmonic06 | 0.05 |
| harmonic07 | 0.14 |
| angular07 | 0.3 |
| arith07 | 2.2 |
| sieve07 | 0.2 |
| poly-m23 | 1.2 |
| sieve-m23 | 0.8 |
| m23rows-check | 0.8 |
| m23-sweep-test | 2.1 |

arith06 and arith07 load their parent checkers (arith05, arith06) by path, and that works from a foreign cwd.

**Commit map.** The actual mapping differs slightly from the task brief:
- c711d79: Goldbach.lean (+2 imports), M23Rows.lean, M23Sweep.lean, m23rows-check-20270101.py.
- 4fe0575: edits M23Sweep.lean only. It removes an `omega` and the `if_pos`/`if_neg` uses, and adds `two_cuts` and `pair_gap_iff`.
- bbce82a: Goldbach.lean (+1 import), M23Density.lean, m23-sweep-test.py, poly-m23.md/.py, sieve-m23.md/.py.

**Verdict.** No mathematical or numerical error found. Nothing in range claims Wall II, Lemma Ω or Goldbach; every note disclaims closure. **No cost change.**

| commits | note / module | verdict | status / scope |
|---|---|---|---|
| c6916d6, d4903d7 | sieve06-semiprime-referee | correct as far as checked; FGKM/Iwaniec-1980/Xi–Zheng loci not verified | cap (S) is asymptotic and ineffective, relying on cited published inputs; the W>U rows are conditional on F + narrow saturation (via the arith05 V) |
| c4b4186, aa00cb8 | arith06-signed-corner-exact-reference | correct; V reproduced independently to 10⁻¹² | conditional (F + narrow saturation); new steps (C) and (R0) are proved; IW row rests on the Iwaniec-1982 locus |
| bb102f6, bb506fb | poly06-lowmoment-obstruction | correct (new parts); poly05 construction inherited | counter-obstruction (composite labels, complete low moments to degree 11) |
| 7ed307b, 90242c3 | poly06b-finite-moment-support-barrier | correct; LDL certificates independently reproduced | unconditional elementary obstruction |
| 034fc40, 3792f4c | harmonic06-effective-prime-power-sparse | correct as far as checked; Sedunova constant not verified | unconditional, explicit (given Sedunova Cor 1.5); sparse count, not emptiness |
| 16c50ef, d075dd9 | harmonic07-unbounded-degree-laplace | correct | unconditional, explicit, pointwise; low-only Laplace observable |
| 114b804, 3b2e704 | angular07-refereed-combination | correct | conditional (F + narrow saturation + sieve06 SB); counts unconditional |
| 9751585, 454dffb | arith07-broad-transport-frontier | correct | conditional on the two marginal caps + saturation; rows 1.70*/1.75* abstract only |
| a41b919, d7fb657 | sieve07-semiprime-trilinear | algebra correct; Löffel transfer not verified; **gain negligible** | candidate, unrefereed, unused |
| bbce82a | poly-m23 | correct | (1) unconditional for N rows modulo the Iwaniec locus; S rows need the switched cap; H_κ forcing conditional on X≥x, D≤10⁻⁴ |
| bbce82a | sieve-m23 | correct as far as checked | triple caps unconditional modulo the Iwaniec locus (Xi/Pouly variants unverified); §4 conditional on F + narrow saturation |
| c711d79, 4fe0575, bbce82a | Lean M23Rows / M23Sweep / M23Density | static review: statements match docstrings; analytic inputs enter as hypotheses | finite reductions only; no build run here |

### sieve06-semiprime-referee (c6916d6, d4903d7)

- ✓ **Hölder exponents (sympy).** With H = X⁻¹MLq, K = q/M, B1 and B2 ≪ (HL)², the two B3 components give the two displayed R² terms:
  - K^{2j}√q gives X^{1/j}M^{1−1/j}q^{5/2−3/(4j)}L^{2−2/j};
  - K^j q gives X^{1/j}M^{3/2−1/j}q^{2−1/(2j)}L^{2−2/j}.
  
  Setting M = X^{1−t}, L = X^n and requiring exponent ≤ 2 reproduces both n_j branches exactly.
- ✓ **Energy condition.** HL³ = L⁴ at M = X^{1−t}, hence 4n ≤ t.
- ✓ **Side terms.** Zero frequency gives M²L²q, exponent 2−t+2n ≤ 1.75. Small M gives ML²q^{5/2}, with .3+.25+2.5·.571 = 1.9775. Large-M nonunit gives 1+2n+1.5(t−u) ≤ 2, rescued by the 3δ decrement.
- ✓ **Diagonal.** The diagonal count HL·log L gives X²H/L, and H/L = X^{−δ}.
- ✓ **Shape of n(t).** n(.5) = 1/8 for every j, n is nonincreasing on [.5,.571], n(.571) > .04, and the SB cap is nondecreasing.
- ✓ **Table (quadrature).**
  - h = .02374: tail .0039565547, below the author's right-endpoint upper .0039566183 (a mesh gap of 6·10⁻⁸). W = .0014059011 > U = .0014055.
  - h = .02375: tail .0039549592; W = .0014074966 > U = .001407.
  - The grid/baseline chains, the harmonic05 margins, the counts 3·10¹¹ and 5·10¹⁰, and the exponents .04748/.028488 and .0475/.0285 all check.
- **Caveat.** B3 depends on the FGKM "mirror configuration" statement being applied to Kloosterman *dilation* tuples k_i·x over composite q via CRT. The pairing count for "even mod p, not integer-even" is right. The FGKM locus itself (p.1001, Def 3.1, Prop 3.2 (46)) was **not verified**, and neither was Iwaniec 1980 Thm 1 (7)–(9) pp.308–309 or Xi–Zheng §§4.2, 6.1–6.2.
- **Scope.** The note is honest that this is an internal reconstruction, with no effective onset.

### arith06-signed-corner-exact-reference (c4b4186, aa00cb8)

- ✓ **Finite-difference expansion.** The expansion of Δ_dQ(y/3) and the coefficient formula B_{d,b} hold: I checked them exactly on 25 random rational cases with my own B.
- ✓ **Clipped-simplex integral J_b(A).** My own inclusion–exclusion reproduces 7/8, 1/48, 19/48 and 47/48, and matches Monte Carlo (.01298 vs .01297).
- ✓ **Functional (C).** The debit rule is sound: B ≥ 0 is debited by the J mass beyond BV, and B < 0 by the MV excess (2/(1−r) − 1) on .025 shells. The corner uses only ordinary BT, since dc ≤ .74 < 1.
- ✓ **K-monotonicity.**
  - .08·48/(3−K1)² = 2.17 < 9, 12/(3−K0) = 9, and 6−K0−6z < 0, so H′(K) ≤ 0.
  - H(K) is nonincreasing on [K0,K1] at 7 quadrature points.
  - G is nondecreasing and constant on [a0,K1] in all four certificates.
- ✓ **V values.** Signed corner plus (R0) gives .00479965380605, .00499590541871, .00539207298922 and .00598537035154, matching the stated values to < 10⁻¹². The corner penalties are 5.5·10⁻⁹, 7.6·10⁻¹¹, 2.3·10⁻⁸ and 5.4·10⁻⁸.
- ✓ **Reference gain.** The gain over the old Γ_{K1} reference is 2.95422·10⁻⁵ at c = .071.
- ✓ **Transport dual.** A numerical falsification scan of the transport dual (w−.5)(S+λ) ≥ Q(S/3c) + G(w) on a 1201×301 grid has minimum +10⁻⁶. This is a diagnostic; the Sturm certificates are the proof.
- ✓ **Table.** All four W > U: my exact tails put each W slightly above the stated rounded-down value. The cutoffs .52407 (IW) and .52963 (MV), the exponents, and the optional SB row (h = .0235: W = .00139572 > .00139565759835) all check.
- **Conditionality.** Still conditional on F (Γ_K, K < 1.6687) and narrow saturation. The IW row additionally rests on Iwaniec 1982 Thms 5–6, p.118 (3.3), which is **not verified** (same as the previous audit). The PO row is provisional.

### poly06-lowmoment-obstruction (bb102f6, bb506fb)

- ✓ **Large-sieve lemma (3).** The dyad algebra is (1+4D²/H)(P+4D²)/D² = P/D² + 4 + 4P/H + 16D²/H (sympy). With m ~ P/L and H ~ P^{5/3}/2, this needs Dmax < P^{4/3}.
- ✓ **Degree budget.** .5238 + 11·.071 = 1.3048 < 4/3, and .5238 + .74 = 1.2638.
- ✓ **CRT identity.** ∏(1_{p|n} − 1/p) = c_d(n)/d, checked for d = 105.
- ✓ **Moments.** The M_k recurrence equals the set-partition sum (k ≤ 8).
- ✓ **Integrals.** μ = ch − h²/2. I(h) = h(6c²+6c²h−8c³−2h²−h³)/24 (sympy). The omitted p < P^{.001} region is ≤ .001³/6.
- ✓ **Table rows.** The three rows give means .00141299553692, .00141513404922 and .00141227994778. All exceed T*, the gaps are > 7.9·10⁻⁸, and fmin/fmax lie inside the stated bounds.
- **Inherited.** The fmin = 1 − αcK / fmax formulas are inherited from poly05. I re-derived them in outline (the negative part is ≥ −c·Σt ≥ −cK; v ≤ K²/4) but did not re-audit poly05's rounding and near-HL lemmas.
- **Scope.** The result is an obstruction to "complete low moments ⇒ angular exclusion", not a statement about primes. **Not verified:** MV loci "p119 (1.4), p122 Lemma 1", Vaughan Ch. 1 Thm 19, and Hughes Thm 12/Rem 44 (the last is unused).

### poly06b-finite-moment-support-barrier (7ed307b, 90242c3)

- ✓ **Independent LDL.** My own 260-digit LDL of C_ij = B·M_{i+j+s} − M_{i+j+s+1} gives:
  - pivots D_0..D_{n−1} > 0 and D_n < 0 for all four (c, s, n);
  - degrees 61, 60, 58 and 55;
  - margins 4.753·10⁻³², 1.777·10⁻³¹, 1.771·10⁻³⁰ and 2.049·10⁻²⁹, each ≥ the table.
- ✓ **Certificate.** The objective equals D_n. Positivity of y^s(B−y)p² on [0,B] is structural.
- **Scope.** Elementary and unconditional; an obstruction only. As the note says, it does not bite at degree 10.

### harmonic06-effective-prime-power-sparse (034fc40, 3792f4c)

- ✓ **Constants.**
  - 1/.49 < 3, 1/.49² < 5, 3·1.01624/.49 = 6.22 < 7, and 1 + 2·42.2/log 2 = 122.8 < 125.
  - The log coefficient is 924 = 9(60+36) + 60, and the constant term is 1164 = 9·121 + 55 + 20.
- ✓ **Count chain.** A ≤ 60λLQ/P and D0 < 7λQ/L give s ≤ 2AD0/δ² = 3360(λ/ε)²Q²/P. The condition constant is 63·60 = 3780, and 3e³ = 60.26 < 63.
- ✓ **Threshold at L ≥ 10¹².** 9(924 log L + 1165)/L = 2.40·10⁻⁷ < 5·10⁻⁷.
- ✓ **Identities (own code).** The Fourier/Möbius identity with prime powers holds exactly in 10 cases. The multiset-divisor bound Σ_{e|Δ}t_e ≤ ∏(1+t_p)^{v_p} holds for all Δ < 800.
- **First unsupported input.** Sedunova 2018 Thm 1.2 p.102 / Cor 1.5 p.103, including the explicit c₂ and its validity for composite moduli with least prime factor > L¹²: **not verified**. RS 1962 Thm 9 (θ(x) < 1.01624x) is standard; "Cor 1 (3.3), Thm 12" were not checked.

### harmonic07-unbounded-degree-laplace (16c50ef, d075dd9)

- ✓ **Unbounded degree.** If gcd(q,N) > 1, at most one prime label exists: p | q, p | N force ℓ = p. I checked this exhaustively for q < 300, |N| < 300. The geometric majorants are uniform in degree.
- ✓ **(LAP) total.** The total is 2.748·10⁻⁹ < 2.8·10⁻⁹ with the true log 10¹² (the author uses 28).
- ✓ **Truncation and Taylor inputs.** 7c = .497 < .5 < 8c, so omitted d have ω ≥ 8. |log(1+x) − x| ≤ 2x² on |x| ≤ ½. Σ log²n/n² = ζ″(2) = 1.98928 ≤ 6, and 16/e² = 2.165 ≤ 3.
- ✓ **Reference value.** exp(∫f) = .992937639.
- **Scope.** Pointwise with no exceptional heights, but for a low-only observable. It inherits harmonic06's unverified Sedunova input.

### angular07-refereed-combination (114b804, 3b2e704)

- ✓ **Tail and W.** At h = .02348 the tail by quadrature is .0039981434, below the stated .00399820748454. W = .0013939296 > .00139386550467 > U = .0013936.
- ✓ **Constants.** μ = .0013914248 exactly. Ug − μ − 1.3·10⁻⁷ = 1.2452·10⁻⁶ > 1.2·10⁻⁶. 2·.71·.073/d² = 7.2·10¹⁰ < 8·10¹⁰. The exponents are .04696/.028176.
- **Conditionality.** F, narrow saturation, the arith06 V and the sieve06 SB. As stated, the count is unconditional.

### arith07-broad-transport-frontier (9751585, 454dffb)

- ✓ **Diagonal identity.** (3cx−.5)(3cx+λ) = −λ/2 + 3c(λ−.5)x + 9c²x² (sympy). The new diagonal polynomial is positive on [K1/3c, 2/3c] (grid minimum 1.17·10⁶; the author's Sturm test is the proof).
- ✓ **Enlarged dual.** The dual holds numerically on 0 ≤ S ≤ w ≤ 2 (minimum +10⁻⁶).
- ✓ **Monotonicity.** −9 + .08·48 = −5.16, so H′ ≤ 0 on [5/3, 2]. d = G(a0) − G(u) = .505610936805.
- ✓ **Table.** My quadrature H(K0) − H(L) matches all seven gains. All 21 (L, β, h) cells give W > U, with minimum margin 4.2·10⁻⁵.
- ✓ **Necessary-b values.** .308025497, .311329857, .315251841, .319127422, .321048061 and .38178393.
- ✓ **Exponents.** 2h and 1.2h, as stated.
- **Caveats.**
  - The gain over the old frontier is narrow: at L = 5/3, β ≤ .3112 against the necessary b ≥ .30803.
  - The rows marked 1.70*/1.75* lie outside the audited cap range, as the note says.
  - The Iwaniec 1982 locus and the "Xi–Zheng Table 1" confirmation were **not verified**.

### sieve07-semiprime-trilinear (a41b919, d7fb657)

- ✓ **Local identity.** K_s(z;a,b) = e_s((a+b)/z)Kl(ab/z²) − s^{−1/2}, and K_s(0) = (s·1_{a=b} − 1)/√s. I re-derived it by direct x,y counting for s ≤ 31 (max error 3·10⁻¹⁵).
- ✓ **R² terms.** X^{1/2}MJ²q^{3/2} and XJq^{7/4−η/2} (sympy), giving n_tri = min{(1−t)/4, 1 − 27t/16} at η = 1/8.
- ✓ **Ranges.** 1.9225; Y0 ≤ X^{.64} < r^{3/2} = X^{.6435}; √(p/r) ≤ X^{−.179} < q^{−1/8}.
- ✓ **Quoted values.** .1174375 vs .116375, and .11618875 vs .1160975.
- **Quantitative nit.** n_tri > n only for t < 11/21 = .5238095; from .5239 on, n_tri < n. On the sieve06 h = .02374 tail, granting sieve07 lowers the tail by only 8.5·10⁻¹⁰, which is negligible. The note's "short portion" is accurate, but it would help to state the crossover.
- **Not verified.** Löffel ETH thesis Thms 2.3.2/3.3.2 (pp.23, 34) and Xi–Zheng §6.4 (6.15)–(6.17), §8.3. The sheaf-conductor and goodness reasoning is plausible but unrefereed. The note correctly marks it unused.

### poly-m23 (bbce82a)

- ✓ **Counting identities.** [j≥2] = C(j,2) − 2C(j,3) and [j=2] = C(j,2) − 3C(j,3). Pairs inside triples lie below p₀, because s_pair ≤ K − t₃ < K − .5.
- ✓ **(2).** f(K) − (2K−1)(½+D) + ¼ + 2X = f(K−½) + 2X − (2K−1)D (sympy). It uses w ≥ L ≥ 0 and E L² = ¼ + 2X, where the diagonal 1/8 and pair 1/16 were re-derived.
- ✓ **Triple algebra.** f(h−w) − β(3a−h+w) = f(h) − β(3a−h) − (2h−1+β−w)w. The N-row coefficient satisfies h + .5 + β ≥ 5. G is convex and nonincreasing.
- ✓ **Constants.** μ = f(1.67) = 1.1189 and f(1.68) = 1.1424.
- ✓ **Cell maxima.** My own max over 200 cells, with an exact R integral, gives .047522507, .060816686, .061101629, .034940339, .041778504, .049637168, .058626166, .061721858, .04700463 and .060341945. Each is < T, and the .080 row is below the author's .058642512644.
- ✓ **H_κ and truncation.** The H_κ fractions check. The truncated-X limit 1/16 − (1−B)²/4 holds by 2-D quadrature (.04833900 at B = .762), with 1.0005x below it in all rows. The exponents .346/.2076 and .802/.4812 check.
- **Not verified.** Iwaniec 1982 Thms 5–6 on [.5, .6666] and Xi–Zheng Table 1.
- **Scope.** The forcing only yields H_κ ≥ .001 at heights with X ≥ x; nothing excludes the X-deficit set.

### sieve-m23 (bbce82a)

- ✓ **Density (1).** Per (q,v), the Selberg two-dimensional bound is (L/B)/[(C_M/2)(½(1−t−w)L)²], and 1/(BC_M) ≤ R_N(v)/q(1+O(1/q)) because C_M/C_N = ∏_{p|B}(p−2)/(p−1). With Σ1/q → dt/t and ΣR_N → L dw, this gives 8/(t(1−t−w)²) (sympy).
- ✓ **Sieve details.**
  - The ratio of normalizing products equals C_M/C_2 exactly, prime by prime.
  - A numeric G₂(z) up to 10⁶ satisfies (G − (C₂/2)log²z)/log z = 2.33, 2.32, 2.31, consistent with O(log z).
  - The range of z on R is [P^{.07}, P^{.25}].
- ✓ **Triple caps (own quadrature).** Iwaniec at K0: angular .127957893 ≤ .127957894, residual .0554166 ≤ .055613178, total .18337 < .1836. Other totals:

  | case | total | bound |
  |---|---:|---:|
  | Xi, K0 | .18172 | < .1820 |
  | Iwaniec, K1 | .18654 | < .1869 |
  | Xi, K1 | .18485 | < .1851 |
  | Iwaniec, 1.68 | .20412 | < .2044 |
  | Xi, 1.68 | .20221 | < .2025 |
  | MV | .20995 | < .2102 |
  | Pouly | .16257 | < .1628 |

  The Xi band data was copied from the script and is unverified.
- ✓ **§4.**
  - E[1_multi R] ≤ Δ re-derived. G(K,z) = ∫(t−z)Γ_K equals the closed form .0279472085. Δ(K1, .31, .072, .92) = −3.1·10⁻⁵ < 0.
  - My c₀ = .182868 and c₁ = .185961 sit below the author's .183063 and .186160.
  - All 10 exact-double fractions (.10137, …, .00237) exceed the table, and the monotonicity conditions (in b and in K) hold.
- **Not verified.** Iwaniec 1982 §3 Thm 6 range; Xi–Zheng I §6.4 and II arXiv:2504.12692v2 §3.4 bands (inherited from 9b310e0); Pouly (Hexagon 2612.06898v1); Hughes; the prior endpoints .2062 and .0770.
- **Scope.** The triple caps are actual-row statements. §4 needs F + narrow saturation + b ≤ .31.

### Lean modules M23Rows, M23Sweep, M23Density (c711d79, 4fe0575, bbce82a) — static review; **no build was run here** (Lean/Mathlib not installed)

- **Forbidden constructs.** `grep` finds no `sorry`, `axiom`, `admit` or `native_decide`; the only matches are `#print axioms` lines.
- **GitHub CI (read-only, not run by me).** I read this with `gh api`; I did not run it.
  - "Lean build (Mathlib)" **failed on c711d79**. It succeeded on 4fe0575 and on head bbce82a.
  - The bbce82a log prints `depends on axioms: [propext, (Classical.choice,) Quot.sound]` for all 16 printed theorems.
  - There are deprecation warnings for `if_pos`/`if_neg` at M23Rows.lean lines 65 and 68.
  - Static reading found no further compile risks.
- **Faithfulness, M23Rows.**
  - `smallPart` counts primes with q² ≤ P with multiplicity, boundary included. `high` counts multiplicity. `medium` counts distinct q with P < q² ≤ N.
  - The integer cutoff smallPart^v·P^{u+v} < N^v is equivalent to log_P smallPart < K − 1 − u/v, as documented.
  - `margin_of_twice` gives η = 1/60 for P ≥ 2⁶⁰, N ≥ 2P.
  - The identity C(k,1)+C(k,3) = C(k,0)+C(k,2) needs 1 ≤ k ≤ 3 (it fails at k = 4), supplied by `covered` and `m_le_three` (N < P²). 3C(k,3) ≤ C(k,2) for k ≤ 3.
  - `exclude_of_pair_bound` is a correct linarith consequence. Its strict inequality on the selected set is an **analytic hypothesis**, as the docstring says.
- **Faithfulness, M23Sweep.**
  - `mid` is (y,P) with multiplicity, `topPart` is ≥ P, and `good` means a prime factor ≥ P.
  - I checked `row_identity`/`pair_only` exhaustively for P < 50 (all n < P², all y with P < (y+1)²).
  - `pair_gap_iff` turns Σ W·C(mid,2) < Σ W·cut into a good row, contradicting BadFamily. It needs N < (y+1)³, i.e. y > N^{1/3} = P^{5/9} at K = 5/3.
  - Nit: weights are ℕ-valued in M23Sweep (ℝ in M23Rows). The docstring's "arbitrary nonnegative weights" means natural numbers.
- **Faithfulness, M23Density.**
  - `row_price` is exact: the slack equals (25/24)(s−m+(12/25)(b−a))² + (1−b)(K−5/3) (sympy).
  - The certificate constant [2/3 − 10⁻⁴ − (25/24)(2833/50000) − (6/25)a²]/C₁ = .4276113 > .4276 (margin 1.1·10⁻⁵).
  - **Caveat (substantive).** The three averages `hmass` (mean log_P-mass of prime factors ≥ P is ≥ K − 1 − 10⁻⁴), `hmean` (≥ .38325) and `hsecond` (≤ .05666) are pure hypotheses. No note in range derives them; I found no source for 1533/4000 or 2833/50000 in research/.
  - `hmass` concerns prime factors q ≥ P of N − ℓ, i.e. moduli above the label length. This is Wall-II-strength, beyond BV.
  - With s ≥ 0, `hmass` and `hd` alone already give Σ good ≥ (K−1−10⁻⁴)/K·|I| ≈ .39994|I|, contradicting BadFamily. The s-moments only raise .39994 to .4276. The module is sound but carries no analytic content toward Wall II.
- **Notes vs Lean.** poly-m23 explicitly claims no machine verification, and no note overclaims what the Lean proves. The commit title "42.76% good-row test" should not be read as an established density.

### Part B — first unsupported estimate / gaps

- **sieve06, angular07.** The pointwise uniform bounds W_(.071,.02374) ≤ .0014055 and W_(.071,.02348) ≤ .0013936 are open. Before that: the FGKM dilation-correlation locus (not verified), then F and narrow saturation.
- **arith06, arith07, sieve-m23 §4.** Proposition F (58821bd: Γ_K on [z,1], K < 1.6687) plus narrow or asymptotic saturation. For IW rows, the Iwaniec 1982 Thm 6 locus (not verified; with classical MV the arith06 level is .52963).
- **harmonic06/07.** Sedunova 2018 Cor 1.5 with its explicit constant (not verified). The results are sparse counts and low-only observables, not emptiness.
- **poly-m23.** No bound excludes the sparse X < x heights. H_κ forcing is only conditional.
- **sieve07.** Löffel's theorem transfer is unrefereed, and its effect is negligible (≤ 10⁻⁹ on the tail).
- **poly06, poly06b.** Counter-obstructions. Complete low moments, even to degree 11 beyond BV, cannot give angular exclusion. Exact reciprocal moments fail by degree ≤ 61.
- **Lean.** The Wall II content sits entirely in hypotheses: `hc` in `exclude_of_pair_bound`, and `hmass`/`hmean`/`hsecond` in `good_density`.

### Part B — quantitative gain

No cost changes. At K = 5/3, closing still needs ∫_{1/2}^{1} C(t) dt < 7/6. The best proved cost stays 3.24 (MV + H++) and the proposed cost stays 3.008 (Proposition F).

What is new is sharper *conditional* angular cutoffs and unconditional side results:

| item | new value | was | condition |
|---|---|---|---|
| angular cutoff .5+h, IW | .52407 | .52435 | F + saturation; Iwaniec locus |
| angular cutoff .5+h, SB | .52374 / .52348 | — | SB internal reconstruction |
| broad-b strip at L = 5/3 | b ≤ .3112 | — | abstract caps |
| broad-b strip at L = 1.68 | b ≤ .3236 | — | abstract caps |
| triple fraction c at K0 (Iwaniec) | < .1836 | .2062 (prior Xi endpoint) | unconditional modulo Iwaniec locus |
| exact-double fraction | > .10117 | .0770 | F + saturation |

- **Unconditional side results.** An explicit sparse-count theorem with prime powers and unbounded degree, and an effective pointwise Laplace bound (error 2.75·10⁻⁹ at log P ≥ 10¹²).
- **Obstructions.** Two new obstructions (poly06, poly06b).
- **Lean.** Finite Lean reductions whose analytic inputs are hypotheses.

None of this proves Wall II, Lemma Ω or Goldbach.

## First unsupported estimate / gaps
- Every F-conditional row inherits the first gap of the chain: Proposition F itself (still a proposal).
- Level claims below the MV value rely on the Iwaniec 1982 Thm 6 locus (not verified); with classical MV Brun–Titchmarsh arith04 gives ≈ .5303 instead of .52465, arith05 gives .52988.
- sieve05–07 need a referee for the Xi–Zheng extension; sieve04/angular04 need Pouly's preprint to be verified.
- M23Density: `hmass` (prime factors ≥ P of N−ℓ) is a Wall-II-strength hypothesis; no note in range derives the constants .38325 / .05666.

## Quantitative gain (or quantified obstruction)
- Certified ledger unchanged: need ∫_{1/2}^{1} C(t) dt < 7/6; best proved 3.24 (MV + H++); proposed 3.008 (F).
- Envelopes (standalone, not ledger updates): 3.1512 with published Iwaniec 8/(6−7t) (locus unverified), 3.0348 with Pouly, 2.8644 with F + Pouly — all ≫ 7/6.
- sieve07 beats the earlier bound only for t < 11/21 ≈ .52381, cutting the h = .02374 tail by 8.5·10⁻¹⁰ (negligible).
- arith07: at L = 5/3, b ≤ .3112 against the necessary b ≥ .30803 (narrow gap).

## Next action
- PI decision: whether to move the proved first-moment cost 3.24 → 3.15 once the Iwaniec 1982 Thm 6 locus is checked against the paper.
- ChatGPT lane: derive `hmass`/`hmean`/`hsecond` or mark the M23 density certificate as conditional on a Wall-II-strength input.
- Next Claude run: #121 43f9d1c, 52f4da1.

## Addendum 1 (09:40 UTC) — ChatGPT follow-up 8278071884: published first-moment envelope

Check script: `claude-2027-01-01-audit-121-semiprime-corner-addendum1.py` (24 items, **ALL PASS**, < 2 s, exact rationals + mpmath).

**Verdict: correct (arithmetic and envelope logic); source loci reported by ChatGPT, not re-read by me.**

- **Switch and base.** At K = 5/3 the MV/H++ switch is t0 = (K+1)/4 = 2/3 ✓. ∫_{1/2}^{2/3} 2/(1−t) = 2log(3/2) and ∫_{2/3}^{1} 12/(5−K−2t) = 6log(3/2), so the base is 8log(3/2) = 3.2437208648653 ✓. The H++ part equals 6log(3/2) for every K (with 5−K−2t0 = 3(3−K)/2), and the MV part is 2log(2/(3−K)), so the corrected general base 2log(2/(3−K)) + 6log(3/2) in the edited comment is right ✓.
- **Iwaniec replacement.** 8/(6−7t) ≤ 2/(1−t) and 8/(6−7t) ≤ 12/(5−K−2t) on [1/2,2/3] (both reduce to t ≤ 2/3, equality at 2/3) ✓. The envelope (8/7)log(15/8) + 6log(3/2) = 3.1512005451317 ✓, matching the angular04 figure in this audit.
- **Xi–Zheng bands.** The seven triples coincide with the disjoint-band table of `sieve-xizheng-shared-frontier-20261231.md` §2, audited in PR #172. Denominators are positive and each cap is ≤ 8/(6−7t) at both band endpoints (linear check) ✓. Adjacent caps agree at the internal switches 34/67, 12/23, 8/15, 6/11 ✓; at the regime boundaries 32/61 and 7/13 they differ and are bridged by shrinking BT gaps, as stated. Saving 0.0032302480061 ✓, envelope limsup S ≤ 3.1479702971256 < 3.148 ✓, reduction 0.09575056774 vs 8log(3/2) ✓.
- **Sources.** ChatGPT reports that the coefficient 8/(6−7t), uniform over reduced residues on [9/20,2/3), is explicit in Xi–Zheng II (arXiv:2504.12692v3 (1.1)–(1.2)) and Xi–Zheng I (arXiv:2404.01003v4 Table 1), and that Iwaniec's original page was not reopened. I could not open these pages in this run, so my earlier "not verified" flag on Iwaniec 1982 Thm 6 becomes **corroborated by the collaborator's reading of two published secondary sources, not verified by me**. ChatGPT also reports that Pouly's preprint exists and disclaims human checking of its main estimates; 3.0348 and everything depending on Pouly stay provisional.
- **Ledger.** I agree with the caution: 3.148 is only the standalone H++/MV benchmark with published prime-modulus caps. main `docs/hooley-large-residue.md` §9–§10 already records 3.0784 (λ_A + Iwaniec) and 3.0693 (H‴), each with its own caveats. This addendum changes no record; the PI decides whether the headline proved cost moves from 3.24. The closing budget is still 7/6 (ratio 3.148/1.1667 ≈ 2.70).

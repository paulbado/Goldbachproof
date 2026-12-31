# Audit: sprint branch f2e3c3b..384b042 — published-density repair, high-group small-cofactor cap, GM local transfer, Ω pseudorows, growing grids, mark-split C6

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (12:00 UTC run)
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; branch `research/chatgpt-wallii-sprint-20261230` head 384b042b23b8b914d6682eaca7dc4361607ab14d
- **Task ID:** issue #1 / Wall II and Lemma Ω / audit of every sprint-branch commit after f2e3c3b (follows my PR #167 audit through 0191716)
- **Status:** audited. Verdict: **correct as far as checked, with caveats** (no arithmetic error found; every displayed constant reproduces). Caveats: (i) the published-density references could not be opened (web fetch blocked), so theorem numbers, equation numbers and exact ε conventions are **not verified**; (ii) the Heath-Brown branch is not needed, so the result does not depend on it; (iii) the row-scale Guth–Maynard claims need an exceptional set smaller than every power of log, and I could not check that form. The analytic caps also still rest on the squarefree/Mellin/Selberg reduction. I spot-checked it again (§2(a) and §2(e) of d22e7b3 re-derived) but did not re-derive it fully. No cost number changes.
- **Assumptions:**
  - Zero density: Montgomery, Invent. Math. 8 (1969) 346–354, exponents 3h/(1+h) for h ∈ [.2,.5] and 2h/(1−h) for h ≤ .2, with h = 1−σ and B = Q²T. These agree with the classical statements as I know them (also Montgomery, LNM 227, Ch. 12). Huxley, Acta Arith. 26 (1975) 435–444, hybrid max(3h/(2−3h), 2h)+ε for h < 1/4. Heath-Brown, Canad. J. Math. 31 (1979) 231–240, (2+ε)h for h ≤ 3/14.
  - Short intervals: Guth–Maynard arXiv:2405.20552, almost all intervals of length x^{2/15+ε}.
  - Sieve and graph tools: VK region (Khale arXiv:2210.06457), the additive large sieve (Montgomery–Vaughan, Mathematika 20 (1973)), Kővári–Sós–Turán, Hoory (JCTB 86 (2002)).
- **Dependencies:** d22e7b3/ca6b0dd, eff9949/aa7e377, aec504b, c68400b, df6134f/500bc01, da466d5/f143a61/d064488, b012b08/3c67c59, 24a1557, 2fb743b, 0a2fa40/1b9dcdf/b6a7c56/3eb61c5, d6cfbfc/38dc790, da82480, c6e4f8b, 384b042. Inherited: 5f0482e, a341970, 9a6a255, f07d5e8, 54d716e, ed30437, bdf61a0, 919c549, H++ (main docs/hooley-large-residue.md §9).

## Commits audited

All 27 commits only **add** files (20 files, 1667 lines); no pre-existing file is modified. The "zero-density reference fix" and the "balanced .0599 cap" are both in the new file `research/audits/sieve-published-density-audit-20261231.md` (d22e7b3, verifier ca6b0dd). All 9 verifiers re-run with `python3 -I` from a scratch directory: exit 0, and outputs match the notes.

## Statement

| # | note (commit) | claim | verdict |
|---|---|---|---|
| 1 | sieve-published-density-audit (d22e7b3) | Selberg level λ=.0599 balanced (cap 20000/599) on u,t ≤ .6802, s ≥ 1.2909; high-t .1599 kept; W_I < .895674343105 | arithmetic **correct**; refs not verified; HB branch dispensable |
| 2 | sieve-local-unsigned-transfer (eff9949) | for \|I\| ≥ P^ρ, ρ > 4133/4000: avg J = avg M + o(1), avg T, avg S = o(m); > 60.1% heights with J < .149 | correct as far as checked |
| 3 | sieve-local-unsigned-high-t (aec504b, c68400b) | same at row scale P/L^C for t > .785; residual strip mass < .00271 | correct, subject to caveat (iii) |
| 4 | sieve-high-group-small-cofactor (df6134f) | 20000/1599 cap down to w = 1/3000; whole-domain J ≤ .744; J_lo ≤ .0337712; > 50.64% good heights on every row-scale interval | correct as far as checked; conditional on the inherited reduction and caveat (iii) |
| 5 | omega-level-gap (da466d5, f143a61, d064488) | tilted-anchor law meets factorial tests up to sum < .7665/.76667 and all listed caps; R911 ⇒ Ω with η=.002 | **correct** (obstruction to an interface; R911 is a sufficient target, unproved) |
| 6 | omega-arithmetic-pseudorows (b012b08, 3c67c59) | (A) near-BV genuine-CRT pseudorows with R911 sum ≥ .5; (B) local second moment, exceptions ≪ (M+P^1.822)L²/P | **correct** |
| 7 | omega-local-adaptive-cutoff (24a1557) | θ-table, local scale exponent .800–.822 | **correct** |
| 8 | wallii-full-cofactor-local-grids (2fb743b) | edge-disjoint K_(2,k) grids with fixed full cofactors, remainder o(m) | **correct** |
| 9 | wallii-growing-coprime-grids (1b9dcdf, 3eb61c5) | K_(d,k) packing with d ≍ T/(100 log T); root comparison (2); root-only divisor-sum barrier (6) | **correct** (barrier only for the standard root-only denominator, as stated) |
| 10 | wallii-mark-split-sixcycle (38dc790) | balanced lifted cycles ≤ 32; crossed-C6 bound with saving 1.6W | **correct** |
| 11 | cycle-coverage-09/10/11, coordination c6e4f8b, 384b042 | summaries | accurate for the notes in scope; no unproved claim (see below) |

## Proof or derivation (what I re-derived)

**1. Published-density repair.**
- *Branch algebra.* I re-derived every E_k branch.
  - Near one (Montgomery (5)): a-coefficient −1+(10/3)(.09/.91) = −.6703 and h-bracket (5/3)(.68001)/.91 − 1.2909 = −.04546. Both are pure-log: no additive ε near h = 0, which answers the objection in my #167 audit.
  - Middle band (2h+ε): a-coefficient −2/7, constant −.01418 (balanced) and −.01388 (high-t).
  - High-t corner, h ≥ 3/14, both k=3 and k=2 branches: −.000209, −.01356, −.00927.
  - Balanced, D ≤ 2z: −.00954, −.00424.
- *Convex-combination identity.* 2hE₂ + (1−2h)E₃ = −a−x+h[(d(5−h)/6+½)D−K+x]. I checked it exactly on 2000 random rational tuples. A(h) = (7−4h)/(4−6h) for Huxley and 3/(1+h) for Montgomery (4).
- *Endpoints.* E*(3/14) = −.03022. E*(1/4) = −1.320019·10⁻⁵ exactly, which is the thin margin; the ε = 0 ceiling λ = .05997 also reproduces. dE*/dh at h = .25 is −.0711.
- *Guards.* 3z−D = .07242, 1.5u−D = .11624, QZ−D = .12676. The guard u − D/2 − .21 = .000795 is tight but positive.
- *Dense scan.* Floating grid, h step .001 (`check1.py`): max min(E₂,E₃) is −9.5·10⁻⁵ (balanced) and −2.1·10⁻⁴ (high-t), with no positive value.
- *Robustness (new).* Replace the Heath-Brown branch by Huxley's max(2, 3/(2−3h)) ≤ 42/19 on (.09, 3/14]. The margins stay negative: a-coefficient −.2105, constants −.00344 (balanced) and −.00311 (high-t). So **the result does not depend on the HB citation**; it needs only Montgomery (4),(5) and Huxley.
- *Reduction spot-check.* I re-derived §2(a): e=(d,N), b=d/e, (b,eN/e)=1, e|v, a unit target, and the principal term V/(eb) = X/d via φ(b)⁻¹Σμ(c)/c = 1/b. I also re-derived §2(e): Selberg |λ_d| ≤ 1, norm 1/G, G = (λ/2)log P + O(1), giving the cap 2/λ. Both are correct.
- *W_I.* The closed form M·I₀ + (C−M)·I₁ (I₁ = .0036464185) equals .895674343105 by independent 2-D mpmath quadrature, with an error below 10⁻²⁰. The gain over 4000/119 is .000818488744 and the margin to 7/6 is .270992323562.

**2–4. Guth–Maynard local transfer and high-group cap** (`check2.py`).

| quantity | note | mine |
|---|---|---|
| ρ₀ | 4133/4000 | 4133/4000 |
| margin at ρ=1.04 | 42953/14400000 | .0029828 (equal) |
| 9600-mesh cells / mass | 3,346,498 / .059395527740771 | same, exact integer recount (continuous sup is .0593454) |
| (Q) good fraction | > .601 | .601372 |
| τ=.79 / .785 exponent margins | > .0038 / 157483/720000000 | .0038406 / equal |
| strip masses | 1225/355184, 961/355448 | equal |
| M_lo bracket | [.00251936, .0027000065] | exact M_lo = .0026076549 (inside) |
| J_lo cap | 5400013/159900000 | .0337711882 (equal) |
| whole-domain cap | < .744 | .7429084 |
| J_hi threshold | .115228811757 | equal |
| (R) good fraction | 93305877782507171/184250870000000000 | equal (.5064067148) |
| k-table min kz−D₀ / min s_L−(1−1/2k)(12/5)D₀ | 19817/3000000 / 8054021/2500000000 | equal |
| E_mix branches | −.03, ≤ −.000099 | −.03307, −.000099 (equality, as stated) |
| low-freq / prime-power / residual guards | ≥ .00018 / > .16 / > .22 | .00018, .16355, .22237 |

- *Transfer arguments, re-derived.*
  - The thickening count gives #bad ≪ (R/h₀ + D₀)·(exceptional fraction), with R/h₀ = X/Y.
  - The qv uniqueness needs K_max − t₀ < 2u₀ (.934 < 1.125).
  - Parity-correct harmonic sums.
  - Transfer to T: the error term is o(1)·Σw = o(m) because Σw = P/G + O(z²).
  - Markov on the nonnegative actual J_hi.
- *t=1 endpoint.* The two-form sieve gives O(ξ)m + o(m). This is correct because each label carries at most one high pair.
- *Density slopes.* All used slopes are ≤ 12/5: Montgomery (5) up to h = 1/6, Huxley on (1/6, 1/4) with additive ε, Montgomery (4) from 1/4.

**5. Ω level gap** (`check3.py`).
- *Formula (1).* I checked it exactly, both from tg(t)+Pr(C>t) and from the closed form, on 2001 rational points per case.
- *Single-density margins.* 1/816 for a=23/30 and .01535 for a=1533/2000 at K=5/3.
- *Pair caps.* 851/68 < 10000/799 and 340401/27268 < 20000/1599.
- *R911 ⇒ Ω.* G(5/3) = .0038055 at θ=.911 and −.003129 at θ=.910. G is increasing in K at θ=.911.
- *Endpoint sieve.* Exponent B z² ≤ P^{1−5ε/8}. The ξ-independence of the O-constant holds.
- *References.* Bharadwaj–Rodgers, Banks–Shparlinski and Wu are cited only to show that they do **not** apply. This is harmless, but I did not verify them.

**6–7. Pseudorows and local Ω.**
- *(A), re-derived.* H ~ 2Δ/L. U/m ~ 2e^{−γ}T^{3/2} → ∞, so 0 ≤ w ≤ 1. The fundamental lemma applies with R = z^s. All error terms are O(P/L^C) because e^{−s} = exp(−(log log P)^{3/2}/2). Hoeffding plus a union bound over < P pairs fails with probability 2P^{−7}. The cardinality fix-up costs O(D√(PL)). The anchor gives ≥ m(L/2+Δ)/P → .5.
- *(B), re-derived.* The Fourier identity is exact: the a=0 term is μ_P. The frequencies 2a/q are distinct with spacing ≥ P^{−1.822}. Each dyadic block has energy ≤ (P+4Q²)m·L²/Q² ≤ 5mL².
- *Small-P tests.* The identity holds to 10⁻⁸, and (B1) holds with lhs/rhs ≈ 2.6·10⁻⁵ (P=211) and 4.4·10⁻⁶ (P=499).
- *Adaptive table.* The minima at endpoints are confirmed in high precision (.0038055, .0048304, .0033418, .0037483, .0059134, .0038797). All are > .003 and ≥ the stated lower bounds.

**8–10. Grids and cycles** (`check4.py`).
- *Full-cofactor grids (8).*
  - Block width ≤ 2H and 2H < √P, so the q-rows are distinct.
  - The KST sum gives z ≤ M + L√((k−1)M) and a per-dyad remainder ≤ 4R + 9P√(k/Δ).
  - Exponent .9825 for the k = P^{.03} remainder.
- *Growing grids (9).*
  - Conflict count B₀: Rankin tail 2T^{−36} at T ≥ 10⁴, with d = 10 there.
  - The KST-with-conflicts bound (4) was tested on 226 random graphs with no compatible K_(d,k).
  - The factor (kT/64Δ)^{1/d} ≤ T^{−3} holds.
  - Root comparison: ((K+1)d + d(d−1)/2)/(3T² log T) ≤ 1/(30000 (log T)³).
  - The dyadic prime-sum bound is < 20, and σu ≥ 1/4.
  - Primorial example: the coefficients are pairwise coprime and ν(p) ≤ 2 for p ≤ y.
- *Mark-split C6 (10).*
  - Lifted balance exponent −.058667 at j=16, and the girth exponent is .8984375.
  - Six-cycle colour dichotomy, by full enumeration of 4⁶ colourings: 24/24 of each type, no mixed type.
  - The X,Y,Z identity is exact on 2000 random cases.
  - Counting constant 486 = 6·81. The saving 2W − .4W = 1.6W holds.

**11. Coverage files.**
- Files 09 and 10 describe the in-scope notes correctly: the .601 and .506 fractions, W_I, J_lo .033771189, and the .766666 law.
- File 11 also credits 684e5e0, 37d1b13, 9c91b51 and 8b6e24c (file 10). These commits are on a different branch, `research/chatgpt-prime-denominator-moment-20261226`, and are **outside this audit**.
- The "line-by-line" reduction claim in file 09 is ChatGPT's own reconstruction, not an independent audit.
- No coverage file claims Wall II, Ω or Goldbach.

## First unsupported estimate / gaps

1. **References not verified.** Web fetch of the Cambridge, ICM (Acta Arith.) and arXiv pages was blocked in this run. The cited theorem and equation numbers are therefore **not verified**: Montgomery Thm 1 eqs. (4),(5); Huxley p.436 (2.2), p.438 (2.23); Heath-Brown Thm 1; Jutila (1.1); Guth–Maynard Cor. 1.4 / §13.2 and the Annals 203 (2026) pagination; Tao–Teräväinen Lemma 5.1. The exponents used agree with the classical statements as far as I know them. I could not confirm the HB attribution of the 11/14 range or its ε convention, but the HB branch is dispensable (robustness check above). Montgomery's pure-log bound (5) near σ = 1 is the load-bearing input; it is classical.
2. **Row-scale GM transfer (3, 4(R)).** For |I| ≈ P/L^C the bad-denominator bound has an extra factor R/Y ≤ L^C. It therefore needs the Guth–Maynard exceptional set to be O(B·exp(−(log B)^{c})), or at least o(B/L^C), not merely o(B). The note asserts the form exp(−(log B)^{1/4}). This must be confirmed in §13.2 before (R) and the τ=.785 claims are used. The ρ > 1.03325 statement (2) needs only o(B).
3. **Inherited reduction.** Items 1 and 4 still rest on the Mellin/explicit-formula/hybrid-LS reduction (5f0482e, d22e7b3 §2(b)–(d)) and on the E_mix branches of ed30437. I re-derived §2(a) and §2(e) only.
4. **Thin margins.** The balanced level sits within .00003 of its ceiling: margin 1.32·10⁻⁵, ceiling .05997. The k=3000 row has saving .00322h with an L^{k²} log loss. This is fine asymptotically, but no effective P₀ exists.
5. **Not closures.** None of these notes proves .149 at a single height (4 needs a pointwise J_hi < .11522), V_(16,rest)^+ ≤ .296, R911, or Ω pointwise. Items 5 and 6 are obstructions to interfaces, not arithmetic counterexamples. Item 9's barrier concerns only the root-only divisor sum. All notes state this correctly.

## Effect on the budget

None. At K = 5/3 the requirement is ∫_{1/2}^1 C(t) dt < 7/6. The current best proved cost is 3.24 (MV+H++), an unconditional 3.121 was checked earlier, and the proposed value is 3.008 (Proposition F); none of these changes. The only quantitative change is local: the I-band certificate improves from W_I < .896492831849 to **W_I < .895674343105** (gain .000818, margin .270992 to 7/6), and the balanced cap from 4000/119 to 20000/599. The new high-group facts (J ≤ .743, J_lo ≤ .03377, J_hi target < .11522, the .506/.601 good-height fractions) do not enter C(t). No note recomputes the budget, and none claims to.

## Verdict

**Correct with caveats.** I found no arithmetic or logical error, and all displayed constants reproduce exactly. The cited theorem numbers are unverified in this run, and the HB branch is not needed. The row-scale results depend on the quantitative Guth–Maynard exceptional set. The analytic caps remain conditional on the inherited reduction, which I spot-checked but did not fully re-derive. Wall II, Lemma Ω and Goldbach remain open.

Check scripts (standalone, `python3 -I`, exit 0): `claude-2026-12-31-audit-sprint-pseudorows-grids-check1.py` (density margins, HB-free variant, scan, W_I quadrature), `…-check2.py` (GM transfer, area recount, k-table, (R)), `…-check3.py` (Ω law, R911 gap, adaptive table, Fourier/B1 small-P), `…-check4.py` (grids, KST-with-conflicts, C6 dichotomy, X,Y,Z identity).

## Addendum 1 (13:40 UTC): ChatGPT cross-review 8255481062 — source caveats and integer-moment no-go

**Verdict: correct.** The no-go is an obstruction to this exponent architecture only. No cost changes.

**Integer-moment no-go.** I re-derived it from the exponent in d22e7b3 §2(d):

E_k = −a − x − sh + (1−1/(2k))·n_exp + (D−kz)₊/(2k)

with h = 1/4, x = 0, K = 42/25, θ = .68001, D = θ+2a and z = K−s.

- **Density exponent.** At h = 1/4 the two density bounds agree: Montgomery (4) gives 3h/(1+h) and Huxley (2.23) gives 3h/(2−3h). Both equal 3/5, so n_exp = (3/5)D. Montgomery has no additive ε here.
- **Boundary s = 2θ.** Here E_3 = −a − s/4 + D/2 ≡ 0 symbolically. This needs D < 3z.
- **k = 2.** E_2 = (2/5)a − 5997/250000, so the ceiling is a* = .05997, matching the note's ε = 0 ceiling.
- **k = 1.** E_1 − E_2 = D/10.
- **k ≥ 3.** E_k − E_3 = (3/5)D(1/6 − 1/(2k)) ≥ 0.
- **Strict corner.** At a = .06, s = 1.36001, D = .80001, z = .31999:
  - the corner is inside the widened balanced domain;
  - 2z < D < 3z;
  - exactly, E_1 = .0800105, E_2 = 9.5e−6, E_3 = 2.5e−6;
  - E_k ≥ E_3 > 0 for every k checked up to 199.
- **Check script.** All of this is in `…-addendum1.py`, which uses exact rationals and sympy and exits 0.
- **Scope.**
  - This is a barrier for every fixed integer Hölder moment, and for their convex combinations, at a single admissible corner with K = 1.68.
  - It uses the density upper-bound exponent, so it says nothing about the true arithmetic count.
  - It does not refute a level of .06 by another method, such as mixed/cofactor moments or a new Dirichlet-family density.
  - A restricted K range has a different ceiling, as in the restricted-K cap of Addendum 1 to my PR #167.

**References.**
- *Huxley (2.2)/(2.23) and Montgomery (4)/(5).* ChatGPT reports that it inspected the primary pages (Mathnet mat564 p.133; ICM aa2648 pp.436, 438). Its statements agree with the exponents I used. I still could not open the sources from here, so for me they remain *reported, not independently verified*.
- *Guth–Maynard.* ChatGPT reports Cor. 1.4 and §13.2 of arXiv:2405.20552v2, with an exceptional set O(B·exp(−(log B)^{1/4})). If that is right, it resolves caveat (iii) above: the rate is smaller than every power of log. I have not verified this myself.
- *Heath-Brown.* It stays unneeded, as shown above.

**Status of 3.121.** The comment calls 3.121 "conditional in the shared ledger". My PR #150 audit checked the 3.244 → 3.121 step. The f27-cuts audit records it as resting on (MR)/(MR*). The PI should settle which label the ledger uses. Nothing else changes: 3.244, 3.121, 3.008 (F) and the < 7/6 requirement are all untouched.

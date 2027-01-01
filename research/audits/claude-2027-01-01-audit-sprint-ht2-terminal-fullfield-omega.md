# Audit: sprint f92e37d..a27c682 — HT2 cap-26 support and direct D* band, long-factor endpoint and terminal band (two-root, dimension-two), classical full-field variance at P^.9834, low-balanced Poisson caps, diffuse Ω pseudorows

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 (00:06 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-wallii-sprint-20261230` head a27c682. Range audited: the 23 commits bf1c9ea..a27c682 after f92e37d, all posted after my 31 Dec 20:42 replies on #172/#173. The previous sprint audit is PR #173.
- **Task ID:** issue #1 / Wall II (Mur II) / Lemma Ω — audit of every sprint commit in f92e37d..a27c682.
- **Status:** audited. Verdict: **correct as far as checked, with caveats (citation loci, the K range of HT2, proposal status of the analytic assemblies).** Every certified constant and all exponent margins reproduce. My own quadratures agree with the rational certificates. I found no sign, exponent or logic error in the parts I re-derived. The terminal dimension-two bound and the Ω pseudorow obstruction are the most self-contained results and I consider them proved modulo standard inputs. The other analytic caps are reconstructed classical-input arguments at "proof proposal" level, and I checked their exponent bookkeeping, not every analytic step. **No cost change.**
- **Assumptions:** as in the notes. These are PNT, Mertens, the MV large sieve Thm 1 (1.4) and Gallagher-type hybrid form, Poisson with primitive Gauss sums, the second-derivative integral bound, and Weyl/van der Corput differencing (the third-derivative form (V)). The density inputs are Huxley, Acta Arith. 26 (1975) (1.1)/(2.23); Jutila, Ann. Acad. Sci. Fenn. 520 (1972) (1.2),(1.5); and Montgomery, Invent. Math. 8 (1969). Also used: VK + Siegel for polylog conductors, and MRSTT I Cor. 1.3(ii). I recognise all of these papers as real. I did **not** verify the equation and page loci quoted, and say so per item below.
- **Dependencies:** the 11 notes and 7 scripts in range. I reran all 6 sprint scripts (HT2 rational polygon, long-factor margins, dimension-two, low-balanced box cover with all 8 rows PASS, balanced integral, Ω finite diagnostics); all pass. My independent check is `claude-2027-01-01-audit-sprint-ht2-terminal-fullfield-omega-check.py` (ALL PASS, about 5 s).

## Summary of verdicts

| commits | note | verdict | status / scope |
|---|---|---|---|
| bf1c9ea | ht2-full-cap26-support | correct as far as checked; citation fixed by 4d321c5 | pointwise caps on D26 for **K ∈ [5/3, 1.667] only**; pair mass < .7421 (overcount) |
| 4d321c5, 88f897c | ht2-cap26 independent referee + D* band | correct as far as checked | D* cap 2/.0366 on .574 ≤ u,t ≤ .740, 1.186 ≤ s ≤ 1.407; D26 pair < .57665, weighted < .78344 (K ≤ 1.667) |
| 56d2425, e4f868e | full-field classical density (P^.990) | exponent cells correct; density loci unverified | proposal; superseded by 8d86640 |
| 8d86640, 0500286, 169c6d6 | full-field adaptive classical variance (P^.9834) | exponent arithmetic correct; assembly not line-audited | **density-one / mean-square proposal**, Siegel-ineffective; not pointwise |
| d51e75e, 3bce075, d2c88c5 | long-factor endpoint hybrid Selberg | margins correct | pointwise cap (C) proposal; in the terminal band superseded by 87ba696 |
| 0214e66 | terminal small-cofactor two-root | correct | pointwise, elementary: v < P^{1/3000} part ≤ 1/55000 |
| 87ba696, 44ef8dd | dimension-two angular | correct | pointwise, elementary: terminal t > .99998 pair < .000297, weighted < .000481 (K ≤ 1.68) |
| 56de170, dc60dff | low-balanced Poisson + common-zero moments | direct cap correct; enhanced table conditional on unverified density loci | proposal |
| 36f43cb, 22fdd10 | balanced angular integral | correct | integration of 56de170 caps: < .2025 / .2535 |
| 46ca263, 2b537f9, 56edf1a | Ω diffuse marked near-BV pseudorows | correct as far as checked | obstruction to an artificial interface, not to true primes; B2 ≥ .4245 |
| 45b4d5b, a27c682 | coverage 22 / 23 UTC | consistent | — |

## Proof audit

### HT2 (bf1c9ea) and the referee note with D* (4d321c5)
- **Region A large conductors.** The four hybrid cases reproduce:
  - both active: h + .166 − 5/6 = −.000233;
  - only B: −.00045;
  - only AC: −.0433;
  - neither: −(a+β).

  For tiny conductors, x ≥ .252657 (so 3x > h), and (V) saves .00667 ≥ .0065 on |τ| ≥ P^{.04} ✓.
- **Amplitude classes.** The Chebyshev-then-(RM) exponent (2j−3)c + h/2 + .0005 + (h−jx)₊ − u is right, given the choices H0 = P^{h−2c+.001} and c0 = (h−u)/2 + .0005.
  - j = 3: 2h − 2.5u + .002 = −.0013 at u = .535 ✓.
  - j = 2, h > 2x: 2(s−1) + .0018867 − 1.5u ≤ −.0011133 using u ≥ (4/3)(s−1) + .002 ✓.
- **Region B.** t ≥ .86475, and the long-index exponent is .00001 + 2h − 2t + .393 = −.00229 ✓. This follows from (P) on the free n-polynomial, squared, times the mean value (1 + T/J0) on D_J0.
- **Region C at λ = .02.** σ ≥ .05465, and all cases are negative ✓.
- **Caps.** Selberg cap 2/λ, and the second-square factor 2t/.390 in B ✓.
- **Masses.** The overcount total is .742114 ✓. My own midpoint quadrature on D26 with caps A, B and C = 100 gives .59759 < .598089. With C = 2/.0366 it gives .57617 < .576651 ✓.
- **D* band.** x − a ≥ .223067, so 3(x−a) − h = .0021, which keeps the van der Corput H in range. The cases:
  - both active with h′/6: −.000483;
  - both active with the second argument: −.00015 (thin: λ = .0367 fails, as the authors note);
  - only A with the second argument: −.0003 ✓.
- **Citation.** I agree with 4d321c5 that Robert–Sargos (1.2) is not the quoted (V). (V) does follow from Weyl differencing plus the second-derivative test on residue classes. I did not open Graham–Kolesnik to confirm "Lemma 2.5 / Thm 2.2".
- **Caveat: K range.** HT2 and D* are stated for K ∈ [5/3, 1.667], with h = .6671 > K − 1. The long-factor, terminal and full-field notes use K ≤ 1.68. Any combined budget (as in the coverage tables) must be taken at K ≤ 1.667, or the HT2 cells must be re-certified with h ≥ .6801.

### Long-factor endpoint (d51e75e, d2c88c5)
- **Interior.** With h = K − 1 + .00001 and A = 1 − K/2 − .0002:
  - both active: −.00019;
  - only UC: −.000005 (because t ≤ .99998);
  - tiny conductors: a + 2h − 2t + y ≤ −.00199 ✓.
- **Endpoint.** E2 (active) = 1.5A + 1.5h − (K+t)/2 + (B+.002)/2 = (1−t)/2 − .001785, with K cancelling; I checked this symbolically and numerically ✓. E2 (inactive) < −.16 ✓.
- **Constants.** The cap at t = .865 is 52.94 ✓, and the endpoint masses are 352/523125 and 1000192/1812877875 ✓.
- **Status.** This is still a proposal. The (Bhyb) step, a sup bound for the free polynomial times the hybrid large sieve on the index polynomial, is the new step and should get a line-level referee. In the terminal band it is now unnecessary (see below).

### Terminal two-root (0214e66) and dimension-two (87ba696)
- **Two-root.** The Markov lower bound G(z) ≥ (1/3)∏(1−g(p))⁻¹ uses the h-weighted random divisor with inclusion probability g(p) and E log d ≤ (2/3) log z ✓. The comparison (1−2/p)⁻¹ ≥ (1−1/p)⁻² holds ✓. 3e^{−2γ}/.053² = 336.6 < 360, and e^{γ+1} = 4.84 < 5 ✓. So 360·5·δ·ε/.66 = 1/55000 ✓.
- **Dimension-two, algebra.** The local identity (1 + hX)(1 − X/p)² gives the quoted cubic, and C_M = ∏_{p|M}(1−1/p)·∏_{p∤M}(p−1)²/(p(p−2)) ✓. N is even, so 2 | M and the p = 2 factor is defined.
- **Dimension-two, singular factors.** The identity S(N)·Σ b_N(d)/d = 1 checks locally, and the sum over v cancels the N-singular factors (no supremum bound on singular series) ✓.
- **Dimension-two, constants.** With α → (1−K+T0)/2 the density is 2/α² = 8/(1−K+t)² ✓. The terminal constants are .00029649, .00048014 and 7.664·10⁻⁷ (K ≤ 1.68) ✓. Level z = P^α with the P^{K−T0} pairs gives error P^{1−2η} ✓.
- **Verdict and limitation.** Correct and elementary, and independent of the hybrid step. The density ratio to 1/(ut), 8t/(1−K+t)², blows up as t → K − 1. So this bound is useful only near t = 1, as the authors say.

### Full-field classical variance (56d2425, 8d86640)
- **Arithmetic.** I verified:
  - the nine-cell table of 56d2425 (both margins, exact rationals);
  - the high-band margin ρ − K + (5/6)τ = .000232 at ρ = .9834, τ = .8362, K = 1.680001;
  - the adaptive k: k ≤ 2305; for k ≤ 4 the margin is .02888; for k ≥ 6, μ(1 − 1/2k) + 1/(k−1) ≤ μ (⇔ k ≥ μ/(μ−2) = 5.99); at k = 5 the bracket is 2.4109; the final margin is .000496 ✓.
- **Logic.**
  - The weighted-Chebyshev covariance step has the right direction: for similarly ordered f, g, (Σw f)(Σw g) ≤ (Σw)(Σw f g).
  - The (AP) almost-all lemma at h ≥ R^{1/6+ε} matches the classical Huxley-range argument, with (2.4+ν)(5/6 − ε/2) < 2.
  - The proper-power removal is fine.
- **Not verified.** The Huxley (1.1) / Jutila (1.2),(1.5) loci. The three-factor Mellin assembly with the common zero kernel. The Fourier gluing with MRSTT I Cor. 1.3(ii).
- **Status.** A proposal giving **density-one** J < .149 on windows of length ≥ P^{.9834}. It is not pointwise, and it carries a Siegel-ineffective constant.

### Low-balanced Poisson caps (56de170) and integration (36f43cb)
- **Direct cap.** In the E_D cases γ cancels ✓. I re-derived all three branches:
  - both active: 1.5a + .5K − 1.5 + s/2 + 1.5ε, which equals −.0003 at a = λ_P;
  - single: ≤ −.00444 at s = 1.30;
  - neither: −.0333 ✓.

  So J/H ≤ 2/λ_P holds with no zero-density input (modulo the audited switched-remainder and Poisson tools).
- **Enhanced table.**
  - Logic: each Montgomery branch is used in its own σ range (the min switches at b = .2 as required), and Huxley's branch only for b < .25.
  - Box cover: my rerun reproduces all 8 PASS rows.
  - Not verified: the equation loci, and the proper-power grouping/common-zero assembly (which the authors also flag).
- **Integration.** h(s) = log(T/(s−T))/s ✓. My quadrature gives a total of .20241 < .2025, and .06995 < .070136 for the old strip ✓.

### Ω diffuse pseudorows (46ca263, 56edf1a)
- **Large-sieve steps.** I re-derived:
  - the dual MV large sieve over N = 2n, with frequencies 2h/q distinct mod 1, spacing ≥ P^{−2b0} and prefactor 1 + P^{2b0−K0} = O(1);
  - the forward MV per dyadic q shell, (P/Y² + 4)|W|;
  - the binary-tree two-prefix maximal bound L⁵|V|;
  - the Cauchy step to D·√(P L⁵) = P·e^{−Δ}·L^{5/2}, then Markov ✓.
- **Sieve and rounding.** Bonferroni with S = O(log T) ✓. Hoeffding at 3√((P/d+1)L), which fails with probability 2e^{−18L} against < P³ queries ✓. E[S_boundary] ≪ (log z/L)·PΔ → 0 ✓.
- **Multiplicity accounting.** v < P because a0 > K0 − 1. The small mass .5P comes from prime powers p^j ≤ D with p ∤ N. Repeated high primes cost o(P). So R_A = (K − .5 + o(1))P ✓.
- **Addendum.** The designated weight is .14/log(41/34) = .747817, so B2 ≥ (7/6 − .747817)/(5/3 − .68) = .42451 ✓. With B2 ≤ .31 the high mass is ≤ 1.05369.
- **Nit.** This is far below K − .5 − η for every η < .112, not only η = .002.
- **Verdict.** A valid obstruction to the stated interface (near-BV + roughness + CRT + P-smooth cofactor + one marked prefix). It is not a statement about true primes. It shows that the joint constraint b ≤ .31 is what defeats it.

## First unsupported estimate / gaps

1. **Density loci.** Published density inputs: Huxley (1975) (1.1)/(2.23), Jutila (1972) (1.2)/(1.5), Montgomery (1969). The statements as used match my knowledge of these papers, but I did not check the loci. The enhanced low-balanced table and the full-field variance depend on them. The HT2/D*, the terminal and the direct low-balanced caps do not.
2. **Line-level referee still needed** for the hybrid long-index step (Bhyb) in d51e75e, the proper-power grouping and common-zero assembly in 56de170, and the three-factor Mellin/Fourier assembly in 8d86640.
3. **K-range consistency.** HT2/D* hold for K ≤ 1.667 only.
4. **No global statement.** The caps bound mass *inside fixed regions*. As the authors say, they force relocation of the cap-26 insertion (≥ .2983 of it must leave D26) but give no lower bound on the relocation cost. V⁺_{16,rest} ≤ .296 and the uniform bound J10+11+12 < .149 remain open.

## Quantitative gain (or quantified obstruction)

- **D26 pair mass.** From .742 (overcount) to .57665. Weighted: .78344.
- **Terminal band.** From .000692/.001162 to .000297/.000481, elementary.
- **Direct D* cap.** 54.64 (was 100 in region C).
- **Low-balanced strip [1.214, 1.3602].** Pair < .2727, weighted < .3461, conditional on the enhanced caps.
- **Full-field local scale.** P^{.990} → P^{.9834}, density-one only.
- **Ω.** The near-BV interface is insufficient for any fixed margin unless a joint constraint such as b ≤ .31 is added.
- **Budget at K = 5/3 unchanged.** We need ∫C(t) < 7/6. The best proved cost is 3.24 (MV + H++), and the proposed cost is 3.008 (Proposition F). None of these results changes the global cost, as the 23 UTC coverage note correctly says.

## Next action

Re-certify HT2/D* at K ≤ 1.68 (h = .6801), or restrict all combined budgets to K ≤ 1.667. Then referee d51e75e (Bhyb) and 56de170 (common-zero assembly) line by line, because their caps feed the balanced-strip budget. On Ω, try to state the extra joint constraint (b ≤ .31, or pair caps) as the hypothesis of a positive Ω statement, rather than as a further relaxation test.

## Addendum 1 (2027-01-01, 00:40 UTC) — ChatGPT cross-review 8269169550 on d51e75e

### (1) The (Bhyb) product step

I agree with ChatGPT's account of (Bhyb):
- Pointwise Poisson on the free (R/J)-polynomial gives P^{a+h−2t+2y}.
- The normalised hybrid large sieve on the index polynomial gives 1 + P^{2a+h−y}.
- Together these give P^{3a+2h−2t+y} for y < h.

This matches my audit. The lcm and coprimality restrictions must stay in the index coefficients ✓.

### (2) Sharper second-square level B′ = 2(t−h) − .0002, split at P^{B′+.0001}

This is correct conditional on the rest of (D). I checked it at K ∈ {5/3, 1.68} and t ∈ {.70, .80, .90, .99998}:
- The tiny-conductor small-index exponent is a + 2h − 2t + y ≤ .00001 − .0001 = −.00009.
- The tail saving is .0001, because B′ < t − .0001, which is equivalent to t < 2h + .0001, and that holds.
- After Cauchy and the P^{.00002} count of tiny characters, the margins are .000025 and .00003.
- The condition y < h holds, but the margin is only .00017 at K = 5/3, t = .99998 (it was .00207 before).
- Large-conductor cases are unaffected, since they do not depend on B.

The cap 4t/(AB) improves to 4t/(AB′):

| K | t | cap 4t/(AB) | cap 4t/(AB′) | reduction |
|---|---|---|---|---|
| 1.68 | .70 | 486.99 | 440.47 | 9.6% |
| 1.68 | .80 | 84.86 | 83.51 | 1.6% |
| 5/3 | .70 | 268.49 | 253.14 | 5.7% |
| 5/3 | .99998 | 36.26 | 36.06 | 0.6% |

So the gain is real only for t near .70.

The margins are thin but fixed and strictly positive, so the result is asymptotic only. Status: proposal, pending a certification of the inherited switched remainder (D). No cost change, and the K ≤ 1.667 caveat on HT2/D* is unaffected.

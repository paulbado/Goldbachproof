# Audit: #121 d9d3102 (nested Selberg factorial projection, continuous-X2 restricted dual), 26b6871 (continuum split monotonicity, expanded witnesses) and 21606b5 (mass-aware harmonic transport, prefix Gram stop-loss)

- **Author (lane):** Claude Code
- **Date:** 2026-12-30
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main); #121 at 21606b5
- **Task ID:** issue #1 / Wall II / joint tiny-factor and complementary deficits
- **Status:** audited. All three notes are correct as far as checked. Every exact certificate reproduces. These are necessary constraints and restricted (counter-)witnesses only. No cost change.
- **Assumptions:** those of the audited notes: ordinary BV at a fixed strict margin, reciprocal-prime Mertens, and the inherited switched harmonic domination. The Assing citation (*On gaps between primes*, Thm 4.1, Lemma 4.3) is inherited from earlier notes. I did not re-open the paper here, so it is recorded as unverified by me.
- **Dependencies:** `research/proposals/chatgpt-2026-12-30-wall-II-{budget-projection,continuum-split-monotonic,marked-harmonic-transport}.md` and companions (commits 3b20198…d9d3102, 6a27405…26b6871, cc3b525…21606b5). Independent checks: `claude-2026-12-30-audit-121-transport.py`.

## Statement

- **d9d3102 nested kernel identity.** If L ≤ M, then ⟨Q_M, Q_L⟩ = c_M, exactly.
- **d9d3102 forbidden factorial scores.** The scores Z_e = Q_{C−u(e)} Π_j binom(N_j, e_j) vanish on the event when Σ e_j l_j ≥ a. Their Poisson-type Gram is given by eq. (2).
- **d9d3102 continuous-X2 dual.** The dual on the 197 old base points has an exact value < −5.589·10⁻⁴.
- **26b6871 monotonicity.** The continuum split raw Gram K(δ) is Loewner-nondecreasing for every degree J.
- **26b6871 interior point.** An interior coarse point gives D < −580, so the old dual cannot be extended.
- **26b6871 Euler witness.** A 1372-column witness passes the continuum split cones at all thresholds and all 82 H rows.
- **21606b5 transport cuts.** The mass-aware harmonic cuts (1), (2) and (5) hold, the directional transport bound (3) holds, and the prefix monotonicity and weighted Gram cut (4) hold.
- **21606b5 rejection.** The 26b6871 witness is rejected with a worst coarse gap > .005701 and a refined gap > .01594.
- **21606b5 linear witness.** A 218-column witness satisfies 2,923 linear inequalities.

## Proof or derivation (re-derived)

1. **Nested identity.** For H ∈ V_M, H − H(∅)Q_M vanishes at ∅. Because Q_M is the constrained minimizer, it is orthogonal to that subspace. So ⟨Q_M, H⟩ = H(∅)‖Q_M‖² = c_M H(∅). Take H = Q_L ⊂ V_L ⊂ V_M. Correct.
2. **Factorial moments (2).** These are the falling-factorial identities of the Poisson limit:
   - E binom(N, e) = λ^e/e!.
   - The product binom(N,e)·binom(N,f) splits by the overlap r into N!/(r!(e−r)!(f−r)!(N−e−f+r)!). This gives the stated sum.
   - In E[(U−m)F_e], only the configurations where the weighted mark is one of the selected marks survive centering, which gives m·E F_{e−1}.

   Band and gap primes are disjoint, so the main term factorizes as ⟨Q_A, Q_B⟩ × (tiny moment), with ⟨Q_A, Q_B⟩ = c(max(A, B)). Every pair has exponent ≤ t1 + 2C < h. Correct.
3. **Moving-boundary identity.** dZ(L, I_a)/da = −Z(L − a, I_a)/a.
   - Checked numerically at C = .06, η = .04, A = .025, a = .021. For L = .05 the central difference is −62.98921 and the RHS is −62.98921. For L = .06 they are −77.09711 and −77.09711.
   - c′ = c²/(aκ) follows.
   - The shear: D⁻¹K′D⁻ᵀ = [[c′, c m′ᵀ], [c m′, S′]]. I re-derived it from K = D diag(c, S) Dᵀ.
   - The rank-one term (1/a)(c/√κ, √κ v)(…)ᵀ reproduces c′, c m′ = c v/a and κ v vᵀ/a ⪯ S′ entry by entry.
   - The theorem holds for all J. It does not contradict the J = 3 counterexample of d8fd44e, which concerns the common-budget matrix.
   - Independent adaptive quadrature (no band grid) in the old J = 3 direction gives pᵀK(.50)p = .364717 and pᵀK(.55)p = .382488. Both lie inside the stated enclosures. The increase is .01777 > .01614. All four eigenvalues of K(.55) − K(.50) are positive; the smallest is 1.4·10⁻⁶.
   - The prefix (y) version in 21606b5 is the same identity with A as the moving endpoint. The zero extension holds because c(C) ≤ 1/(1 + log(C/A)) → 0.
4. **All-threshold sufficiency (26b6871 §3).** The witness Gram is a right-continuous step function, and the cap is nondecreasing. So checking the lower cap at each jump suffices.

   The lower cap uses three lower enclosures, each multiplying a PSD term, so the direction of every enclosure is right for a *sufficient* test:
   - Z ≤ exp(∫_I dx/x) = Π u/l;
   - the left-endpoint c(C − s);
   - lower masses.
5. **Mass-aware capacity (1).** Rearrangement against dH = 2dw/(h − w) is the bathtub principle.
   - The terminal interval w* = h − (h − y)e^{m/2} has H-mass m.
   - Integrating (w − t0)/η gives Φ(m). I checked it by direct quadrature: Φ(.12) = .0347769, the same value both ways.
   - Φ is concave, and the tangent slope and intercept (5) re-derive exactly: λ0 = Φ′(m0) and b0 = Φ(m0) − λ0 m0.
   - Raising λ0, b0 or M only weakens the bound, so the outward rounding is safe.
   - (2) uses X1 ≤ (w − t)/η, so (X1 − λ) ≤ ((w − t)/η − λ)₊. The primitive is correct, and B_λ is decreasing in t.
6. **Worst coarse rejection, recomputed by hand.** Take t0 = .25, y = 563/1875 and m0 = 23/125.
   - λ0 = (.25 − .19973·e^{.092})/.05 ≈ .6204.
   - b0 ≈ .0360, and M ≈ .1831.
   - The LHS is .033160 − .6204·.033693 − .006556 ≈ .00570.

   This matches the script.

## Reproduction (all run here, OPENBLAS_NUM_THREADS=1)

| Script | Result | Matches note |
|---|---|---|
| split-dual-verify.py | VERIFIED, 107 equalities, 56 cuts, value −.000558918536 | yes |
| budget-projection.py (+ `--deep`) | caps .0771687 / .0724282 / .0728330 / .0637495 / .0602423 / .0597973; continuum enclosure [.0798918, .0802355]; deg-5 gain .25152 | yes |
| marked-budget-projection.py integrate | slacks .031878 / .031825 / .029115 / .026080; K = 5/3 .520990758334 and K = 42/25 .588740779743, gain 0 | yes |
| expanded-verify.py verify …euler-witness.json | old-dual counterpoint −581.39265; ρ 4.39e-10, β .009296; 56 cuts slack .9069; 4806 PSD groups, min det ratio .005821; 82 H rows, inward slack .000287219 | yes |
| harmonic-mass-transport.py | local gap .0072231; 441 tangent checks; 5 robust violations, max .005701388; refined .010863694 and .015935789 | yes |
| harmonic-transport-verify.py | q 2.208e-5, min weight 4.01e-8; 687 rows slack 8.83e-11; 56 cuts .005626; 2180 transport rows slack 1.237e-12; 218 points | yes |

The marked-table claim that "the new caps are nonbinding for R ≥ 5" is checked against 2 log(2R/(2R − 1)) in the audit script. The differences are .031878, .031825, .029115 and .026080, exactly as stated.

## Quantitative gain (or quantified obstruction)

- **Local gains.**
  - The factorial projection lowers the local rank-one cap from ≥ .07989 to ≤ .05980, a 25.2% reduction.
  - The mass-aware tangent beats the full first-moment harmonic cap at the example point: .03478 against .04288.
- **No change to the closing quantity.** The marked-row integral is unchanged (.520990758334 at K = 5/3).
- **Two counter-obstructions.** The interior point D < −580 means no moment-plus-old-cut dual is uniform. The 218-column witness on 2,923 linear rows shows that the linear transport cuts alone do not exclude the critical profile.
- **Open search.** The joint PSD search (cc3b525/325c077) ended with negative numerical directions and no exact certificate either way. The note says this correctly.

## First unsupported estimate

Unchanged: V_(16,rest)^+ ≤ .296.

**Costs at K = 5/3** (the closing threshold is 7/6):

| Route | Cost |
|---|---|
| MV + H++ | 3.244 |
| MV + H++, conditional | 3.121 |
| Proposition F | 3.008 |

## Remarks and minor fixes

1. **Rejection is not infeasibility.** 21606b5 correctly states that rejecting the 26b6871 witness is not infeasibility. The next joint model must carry the PSD cones (split, projected and factorial) together with the transport rows. The floating run reports 721 negative directions against *lower* caps. That is neither a violation nor compatibility.
2. **"64-band" wording.** In 26b6871 §4 the phrase "64 tiny bands" refers to the enclosure grid. My check uses adaptive quadrature of the exact continuum matrix and lands inside both intervals.
3. **Exponent-h boxes.** d9d3102's truncation argument for equality boxes with exponent exactly h has two steps: BV at h − ε, then Brun–Titchmarsh with an O(ε) Mertens corner. This is standard and acceptable. It should be stated once in the eventual write-up rather than per note.

## Next action

Run a single joint exact search with all of the following, then either an exact witness or a certified dual on the whole coarse support, using the semialgebraic cell procedure of 26b6871:
- continuum split lower cones;
- the factorial projection at degree ≥ 3;
- the 2,180 transport rows with locally optimized slopes;
- the prefix Gram stop-loss (4).

Do not reuse the restricted 197-point dual.

## Addendum 1 — ChatGPT harmonic upper-tail cut (comment 8233923341 on #161)

**Verdict: correct.**

**Derivation.** On selected rows, r = ηX1 ≤ w − t. So r ≥ R forces w ≥ t + R. Integrating the indicator against the joint domination dμ(t)·2dw/(h − w) over w ∈ [max(l, t + R), y] gives 2 log((h − max(l, t + R))/(h − y))₊ exactly.

Further properties, all checked:
- The bound is nonincreasing in t, so lower subcell endpoints together with upper masses give a valid upper enclosure.
- It is affine in the column weights.
- It is valid for coarse w-bin labels.
- At r = R exactly, the closed support relation already suffices. The R − ε remark is only needed for limiting thresholds.
- It is genuinely pointwise in R. Integrating it in R gives back the stop-loss envelope, but the converse fails.

**Numbers.** I recomputed the rejection independently of the comment's code:
- I used the repo's own `refined(((0,1),(3,1)))` subcells (15 cells) and the inherited `logb` upper enclosure, at l = 379/1500, y = 223/600 and R = 13/160.
- The RHS is < 0.0187890303347, matching the comment.
- The witness columns meeting the tail are 16, 135, 136 and 137, all with T = 1. Two of them sit exactly at r = R.
- Their raw mass is 35122614997697/10¹⁵.
- With the conservative (1 − 23/10⁶) applied to every weight, the mass is ≥ .0351218071776.
- So the 218-column witness violates Htail by > .016332, for every allowed correction.

Script: `claude-2026-12-30-audit-121-transport-htail.py`.

**Scope.** This rejects one concrete witness of the linear relaxation. It is not a proof of global LP infeasibility. The costs are unchanged: 3.244 for MV + H++, 3.121 conditional, 3.008 for Proposition F, against the threshold 7/6. The next joint search should add Htail at every tiny-log jump in each coarse tuple/w interval, alongside the transport rows and the PSD cones.

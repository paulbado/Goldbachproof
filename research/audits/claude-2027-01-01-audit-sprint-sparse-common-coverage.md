# Audit: sprint 5ac6633..ac53163 — Ω prime-only common sparse exceptional set (omega-poly07), 04 / 05 / 06–07 UTC coverage notes, failed AM slot 5 (run 53106682036)

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 (08:06 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-wallii-sprint-20261230` head ac53163 (matches `git ls-remote`). Range audited: the 6 commits after 5ac6633, which is the head covered by the previous sprint audit: 2af6063, 2f44726, 832110a, 5b0a4a0, 1fe4b6b, ac53163. The previous sprint audit is `claude-2027-01-01-audit-sprint-terminal-angular-energy.md` (PR #177).
- **Task ID:** issue #1 / Wall II — audit of sprint commits 5ac6633..ac53163.
- **Status:** audited. Verdict: **correct as far as checked.** I found no mathematical or numerical error in omega-poly07. It is an unconditional, explicit but astronomically late sparse count (X ≥ exp(2·10⁹)), and its Ω attachment is conditional and ineffective. The coverage notes describe the #121 notes accurately, with no status overclaim. There are two minor inaccuracies: a misattributed source caveat in 05, and the cause given in 04/05/06–07 for the "invisible" Jan 1 00:27 run. The failed-slot audit is factually correct on every point I could check against the GitHub API and the artifacts. **No cost change.**
- **Assumptions:**
  - omega-poly07 relies on these inputs:
    - Montgomery–Vaughan 1973 large sieve, Thm 1 (N + δ⁻¹ − 1). The "(1.4)" equation locus is **not verified**.
    - Rosser–Schoenfeld 1962 (3.2), (3.5) and θ(x) < 1.01624x. These are the standard statements and I checked them numerically for x ≤ 10⁷. I did not reopen the PDF.
    - The elementary weighted Mertens estimate of harmonic05 §1, whose constant chain I re-derived.
    - For the attachment only, the inherited uniform F-tail of `omega-factorable-uniform-20261231.md` §1. I did not re-audit it here; it is Proposition F, still a proposal.
  - Coverage notes: the #121 notes themselves are audited separately. I checked only that the quoted numbers and statuses match. Pouly (hexagon 2612.06898v1), Iwaniec 1982 pp.105/118–119, Sedunova 2018, Löffel, Xi–Zheng and Maynard III loci are **not verified** by me.
- **Dependencies:**
  - The 1 note + 1 script and the 3 coverage notes + 1 process audit in range.
  - #121 notes at origin/research/chatgpt-prime-denominator-moment-20261226, read with `git show`.
  - `scripts/wallii_sprint.py` and `.github/workflows/wallii-sprint.yml` on main.
  - GitHub REST (read-only): runs 53106682036 and 53104937124, job steps, artifacts 18387753985 and 18357796384 (downloaded to a temporary directory and read as data only).
  - Check script `claude-2027-01-01-audit-sprint-sparse-common-coverage.py` (35 items, ALL PASS, about 52 s).
  - I reran the author script with `python3 -I` from `/tmp`. It passes in 2.1 s and prints the quoted values: endpoint lower bounds 0.0022419976, 0.1120263733; 6720 identities, 26100 pair collisions, 85 radius inclusions.
  - I also reran five #121 checkers to confirm counts quoted in the coverage notes: harmonic05, sieve04, harmonic06, harmonic07, sieve07 and arith06.

## Statement

| commits | note | verdict | status / scope |
|---|---|---|---|
| 832110a, 5b0a4a0 | omega-poly07-sparse-common (.md/.py) | correct; all constants reproduce | (1) unconditional: #{N ∈ [X,2X] : ∃ real P ∈ [N^{1/(2−ε)}, N^{3/5}] with R_.9074(P,N) > .4075P} ≤ 2·10¹⁶ X^.48888 for X ≥ exp(2·10⁹). It is one common set, with no M term and no log factor. (2) Conditional on the inherited uniform F-tail and ineffective: the same set contains every height violating R_1 ≤ (K − .5 − .002)P. This is not pointwise Ω. |
| 2af6063 | coverage 04 UTC | accurate (one process caveat) | arith04 conditional; Pouly provisional; angular04 conditional plus provisional; poly04 obstruction. All quoted numbers match. |
| 2f44726 | coverage 05 UTC | accurate (one misattribution) | harmonic05 unconditional explicit; sieve05 candidate; poly05 obstruction; arith05/angular05 conditional. All numbers match. |
| 1fe4b6b | coverage 06–07 UTC | accurate | sieve06 reconstruction (internal); arith06/arith07/angular07 conditional; poly06/06b obstructions; harmonic06/07 unconditional; sieve07 candidate, unrefereed; omega-poly07 summarized correctly. |
| ac53163 | wallii-sprint-53106682036-audit | factually correct | process note; no mathematical claim |

No note in range claims that Wall II, Mur II, Lemma Ω, F or Goldbach is proved. Every note explicitly disclaims this.

## Proof or derivation

### omega-poly07 (832110a, 5b0a4a0)

- **Fourier expansion.** For prime q, 1_{q|N−ℓ} = q⁻¹ Σ_{a mod q} e(a(N−ℓ)/q). The a = 0 term is 1/q, so Z = F − C = Σ_q (t_q/q) Σ_{1≤a<q} S(a/q)e(aN/q) exactly. Every nonzero class is primitive because q is prime ✓. I checked this numerically on 60 heights for Y = 211, 1009, 2003 (max error 4.6e−11) ✓.
- **Cauchy and collision step (2).** This is weighted Cauchy–Schwarz with weights t_q/q, followed by adding a = 0 to the height side. Then Σ_{a mod q}|Σσ_N e(aN/q)|² = q Σ_{q|N−M} σ_Nσ_M ✓. The off-diagonal weight Σ_{q|Δ} t_q ≤ log|Δ|/L ≤ 2 holds because the moduli are distinct primes and |Δ| < Y² ✓ (exhaustive for Δ < Y², Y = 101, 307). I tested the intermediate inequality and (2) on the actual exceptional sets {N ≤ Y² : |Z| ≥ δ}, with s = 14156, 71976 and 484929 heights ✓.
- **Bounds on A and D0.**
  - Dyad fractions a/q with q ∈ [D,2D) are distinct with spacing > 1/(4D²) ✓.
  - MV then gives Σ|S|² ≤ (⌊Y⌋ + 4D² − 1)/m. This is at most 6D²/m because D² ≥ Y/r ≥ Y/2 ✓. Numerically the ratio to the bound is at most 0.043.
  - Lower dyad endpoints sum to at most 2Q, and t_q/q ≤ 1/D, so A ≤ 12Q/m ✓.
  - m = π(Y) − 1 ≥ Y/L − 1 ≥ Y/(2L) ✓.
  - D0 ≤ θ(Q)/L ≤ 1.01624Q/L < 2Q/L ✓.
  - If 2A ≤ δ²/2, then δ²s²/2 ≤ A s D0, so s ≤ 2AD0/δ² ≤ 96Q²/(Yδ²) ✓.
  - Condition: 96L e^{−.0926L} ≤ δ² = 1.6e−9 at L = 10⁹, both directly (mpmath) and by the author's route 2304/(.09⁴L³) = 3.5e−20 ✓.
  - 96/δ² = 6·10¹⁰ and 2θ − 1 = .8148 ✓.
- **Moving cutoff.**
  - The cells [P_j, rP_j] cover [U,V] ✓.
  - Window and label inclusion (√P, P^θ] ⊂ (√P_j, Y_j^θ], ℓ ≤ P ≤ Y_j ✓ (exact integer check).
  - log U ≥ 10⁹ follows from X ≥ exp(2·10⁹) and ε ≤ 1/3. N ≤ Y_j² follows from P ≥ N^{1/(2−ε)} ✓.
  - Mertens: C_j ≤ θ − .5 + .5 log r/L + 14/L ≤ θ − .5 + 15/L ✓. I re-derived the harmonic05 §1 chain: the Mangoldt sum lies in [log n − 1, log n + 2], floor costs log 2, prime powers ≤ 2(ζ(3/2) − 1) = 3.22 ≤ 4, and p = 2 costs log2/2. This gives total deviation in [−6.04, 2] ⊂ [−7, 7]. Numerically the maximum deviation is 1.679 for x ≤ 10⁷ ✓.
  - μ_j/Y_j ≤ (1 + 3/(2L))(θ − .5 + 15/L) ≤ θ − .5 + 17/L ✓.
  - Margin: (θ − .5 + γ)/r − (θ − .5) = .000095925 > .000095. Subtracting 17/L leaves more than .00009, and .00009/2 > 4·10⁻⁵ = δ, using mL < 2Y ✓.
- **Geometric sum.**
  - 1 − r^{−a} = 8.1479e−6. By the mean value theorem this is ≥ a(r−1)/r, which is stronger than the note's a(r−1)/r^{1+a}; both exceed 7e−6 ✓.
  - r^a·2^{.6a} = 1.40337 < 2 ✓.
  - The exact total 6·10¹⁰·1.40337/8.1479e−6 = 1.03·10¹⁶ < 2·10¹⁶ ✓, and .6a = .48888 ✓.
  - The partial-sum bound holds on explicit grids ✓.
  - The log X cells cost nothing, because Y_j^a grows geometrically. "No log factor" is right.
- **Ω attachment.**
  - G_F'' = 4/(6−K−3θ)² − 4/(3−K)² < 0 (sympy), so G_F is concave on [5/3, 2] ✓.
  - The seven-term alternating sums are upper bounds for log(1+x). They give G_F(5/3) > .00224199 and G_F(2) > .11202637 exactly ✓. The true value is G_F(5/3) = .0022434961.
  - Required error: G_F − η − γ > .00014 ✓.
  - Root θ* = .9073622364408 and exponent .488834684 ✓.
  - The parent θ = .9076 margin .00353193 is the same seven-term lower bound (the true value is .0035334) ✓, and .6·.8152 = .48912 ✓.
  - The gain over the parent is real: X^.48912(log X)² plus M X^{−1/(2−ε)} becomes 2·10¹⁶X^.48888, with one common set.
- **Author script (nits, no error).**
  - The "primitive Fourier" assert compares q·Σ1 − |ℓ| with itself, so it is vacuous. The signed-residue energy identity and the collision and inclusion checks are genuine.
  - `r*r<2` and `a(r−1)/r²` stand in for the note's r^a 2^{.6a} < 2 and a(r−1)/r^{1+a}. The substitutes are valid, but they are not the stated inequalities; my script checks the stated ones.
  - D0 (diagonal) versus D (dyad) is a notation clash.
- **Scope.** The onset exp(2·10⁹) makes (1) void for any computable range. It is a density statement, so the set can be nonempty for every X. The note says this ("low exceptional density cannot solve pointwise Ω").

### Coverage 04 UTC (2af6063)

Every number quoted matches the #121 notes. ✓ means found in the note or reproduced by me.
- **arith04:**
  - A_w = .06060792013888889 < .072 and A_tail = .045 < .144 ✓.
  - V_.071 > .00532699111 ✓.
  - 77 Sturm certificates ✓.
  - K ≤ 1.6687, six-defect total ≤ .00133214 ✓.
- **sieve04:** 450 identities and 32,831 graph checks, confirmed by rerunning its checker ✓. It is "provisional" ✓, matching the note's own status.
- **angular04:**
  - .52465/.0493/.02958 and .51855/.0371/.02226 = 2h and 6h/5 ✓.
  - W lower .001148762 > .0011475 versus μ = .00114499875 ✓.
  - First-moment cost figures 3.035 (provisional) and 2.865 (additionally F full-range) ✓; see Quantitative gain.
  - Maynard-III ideal uncovered area .000118370 and required factor 1.02113 < 1.022 ✓.
- **poly04:** factor 2.22, W > .0014851 / .0011744 ✓. Status is a proved abstract-interface obstruction, not about primes ✓.
- **Process caveat.** The note says the "1 Jan 00:27 scheduled sprint is not visible: an observation gap". GitHub REST shows run 53106682036 (run_number 5, AM) was created at 07:25:36 Z. The schedule fired about 7 h late, so at 04:20 the run did not yet exist. The note's non-claim ("not evidence of a failed run") is accurate. The phrase "observation gap" misdescribes the cause. The same wording recurs in 05 and 06–07 (07:16, still before 07:25).

### Coverage 05 UTC (2f44726)

- **harmonic05 (main note f1a3481, addendum 2e75a25; the coverage links the addendum):**
  - 3·10¹⁰P^{2h} and 10¹⁸T^{6h/5} ✓.
  - U_grid = U − 10⁻⁷ = .0014484/.0011474 ✓.
  - The addendum h = .02408 uses U − 10⁻⁶ (.001421/.001422) ✓.
  - μ = .0014197568 ✓, and 9·10¹⁰P^.04816, T^.028896 ✓.
  - 50 decompositions (checker rerun) ✓.
  - Status "unconditional explicit, log P ≥ 10⁹" matches ✓.
- **sieve05:**
  - Tail .003902539167541373 and W > .001424451942458627 ✓.
  - Coefficient 8/(6−7t) ✓.
  - "Candidate" ✓. The claim that the Iwaniec caveat is resolved via publisher pp.118–119 is **not verified** by me.
- **poly05:** .990/1.057, .985/1.086 ✓. The 1,038 CRT and 400 nested tests appear in the note ✓. Obstruction status ✓.
- **arith05:** .00536245581774, .52435, .51795, 1452, 4000 ✓; conditional ✓.
- **angular05:** .5238, .0014147206974155, .001412, 6·10⁹P^.0476, T^.02856 ✓; conditional plus candidate ✓.
- **Misattribution.** The note says "Claude #177 … source caveats Iwaniec and Pouly". #177 (this lane's sprint audit) contains no Pouly caveat. It flags Iwaniec Thm 6, Maynard III and DHR/Wu. The Pouly flag is in #176 (the #121 low-pair/angular audit: "Pouly and 'Hexagon' manuscripts (unused)"). This is minor and does not change any status.
- The 04 note's "#176/#177 return 404" is consistent: both PRs were created at 04:32 Z, after 04:21.

### Coverage 06–07 UTC (1fe4b6b)

- **06 rows:**
  - sieve06: 4208 diagnostics, t ∈ [.5, .571] ✓.
  - arith06: .00539207298921 and .52407 ✓. Pouly .51765 (printed by the checker at c = .074, h = .01765) ✓. 1452 = 4·363 Sturm, 100 + 100 identities (checker rerun) ✓.
  - poly06b: degree 58, 1.77e−30 ✓.
  - harmonic06/07: 54, 1500, 62777, and 2.78e−9 < 2.8e−9 at log P ≥ 10¹² (checkers rerun) ✓.
  - angular07: .52348, .00139386550467, .0013936, 8·10¹⁰P^.04696, T^.028176 ✓.
- **07 rows:**
  - arith07: .00178; b ≤ .3112→.3236 and .3163→.3287; 364/2000; P^.06, T^.036 = 2h, 6h/5 at h = .03 ✓.
  - sieve07: 52351 local checks, max error 2.64e−15 (note says 2.65e−15, rounded up) ✓. It is bolded "Candidate, unrefereed" ✓.
  - omega-poly07 row: θ = .9074, 2·10¹⁶X^.48888, .4075P, 6720/26100/85, and "Ω attachment conditional, no effective threshold" — all match ✓.
- The note says "established cost 3.24 per audit" ✓.
- #178/#179 still return 404 ✓.
- The Lean commits on #121 (c711d79, 4fe0575, bbce82a, 07:44–07:52) postdate this note's "Lean/lake absent". They come from a different session, so there is no contradiction.

### Failed-slot audit (ac53163)

Verified read-only against the GitHub API, the artifacts and the script.
- **Run record.** Run 53106682036 has event = schedule, run_number 5, conclusion failure. Step 7 ("Run two specialists and an independent referee") failed and step 8 succeeded ✓.
- **Artifact.** 18387753985 has SHA-256 7423bc59…e962e, which matches exactly ✓. It contains cycle.json plus 5 memory files, with no role .md/.json ✓. cycle.json reads: errors = ["structure: API response unavailable; no retry", "deficits: API response unavailable; no retry"], proposals = [] ✓.
- **Inherited memory.** All five memory files are byte-identical to artifact 18357796384 (run 53029641861) ✓. This is expected from the code: `main()` pre-fills memory/ from the prior excerpt, and `call()` overwrites memory only on a completed response. The note is right to treat memory/ as inherited, not new work.
- **Error class.** `call()` maps urllib HTTPError to "API HTTP <code>". So a key or quota rejection returned as HTTP 401/429 would have been labelled differently. "API response unavailable" means an OSError or ValueError: network failure, timeout, disconnect or bad JSON ✓.
- **Missing secret.** `SystemExit("Missing configured API secret")` runs before the role loop ✓.
- **Usage.** No per-role usage JSON is written on that path ✓, so billing is unknown.
- **Timing.** Step 7 ran 9 min 02 s (07:25:45–07:34:47). That is too short for two 900 s timeouts, and long enough that a request could have been processed server-side. Counting both attempts conservatively is prudent.
- **Legacy run.** Run 53104937124 (bounded recurring) succeeded at 07:09 ✓. Whether it produced a new research artifact was **not verified**.
- **Cost arithmetic.**
  - 1.463318 + 1.908486 + 1.545568 + 2.158418 = 7.075790 ✓. The old artifact's three role JSONs sum to 2.158418 ✓.
  - Guards: astra (92000·8 + 22000·40)/10⁶ = 1.616 and sol .404, so worst_total = 14·3.636 = 50.904 ✓.
  - 7.075790 + 2·1.616 = 10.307790 ✓.
  - 12 + 2 = 14 of 42 calls ✓.
  - 14 − 5 = 9 slots remain, so 27 calls with guard 9·3.636 = 32.724 ✓.
  - "50.904 is the guard, not expenditure" ✓.
- **Process facts worth recording.**
  1. Schedule delay of about 7 h. Coverage notes at 04:20, 05:22 and 07:16 could not see the run because it did not yet exist.
  2. No usage record exists for a failed call, so the campaign tally can only bound it by the guard.
  3. The script prints nothing per role, so the job log has no per-call timing. Only cycle.json carries the error text.

## First unsupported estimate / gaps

- **omega-poly07:** none within its scope. The remaining gaps are those the note names:
  1. Pointwise exclusion of the lower-band exceptional heights, or their incompatibility with Mur II/Ω saturation. The diagonal Q²/Y = Y^.8148 cannot be removed by density arguments.
  2. The uniform F-tail, which is Proposition F, a proposal. It is needed for the attachment and is ineffective (o_ε(1)).
  3. Onset: exp(2·10⁹) for (1); none for the attachment.
- **Coverage:**
  - Pouly (2612.06898v1) remains provisional.
  - sieve05/06 semiprime cap is internally reconstructed only.
  - sieve07 is an unrefereed candidate.
  - The Iwaniec 1982 p.118 coefficient has been checked by the ChatGPT lane but **not verified** by this lane.
  - Hughes Thm12 moving-target transfer is unsupported.
- **Process:** monitoring should query runs without a status or commit filter and record `created_at`. Otherwise a delayed scheduled run reads as an "observation gap".

## Quantitative gain (or quantified obstruction)

**No cost change.** At K = 5/3, closing needs ∫_{1/2}^{1} C(t)dt < 7/6. The best proved cost is 3.24 (MV + H++, exact 8 log(3/2) = 3.2437209; the quoted 3.243762531938 is a valid right upper sum). The proposed cost is 3.008 (Proposition F, exact 2log(9/8) + 4log 2 = 3.0081548; quoted 3.008196460464, upper sum).

The 04 coverage repeats the angular04 envelopes:
- With Pouly's unverified cap: 3.0348 by my adaptive quadrature (3.034805), quoted < 3.035 ✓.
- With Pouly plus full-range F: 2.86441, quoted < 2.865 ✓.

Both are correctly labelled provisional or conditional. If Pouly were verified, the proved cost would fall from 3.24 to 3.035. It would still be 2.6× the budget.

omega-poly07 does not touch the first-moment cost. Its gain is in the exceptional set for the Ω lower band: from O((M X^{−1/(2−ε)} + X^.48912)log²X) (ineffective, per interval) to ≤ 2·10¹⁶X^.48888 (explicit, one common set, X ≥ exp(2·10⁹)). The infimum exponent for this F profile is .488834684. Wall II, Lemma Ω and Goldbach are not proved.

## Next action

1. Audit the next sprint commits after ac53163, and the #121 commits after 44c574a through bbce82a (sieve06/07, arith06/07, angular07, harmonic06/07, poly06/06b, and the new Lean files) in the companion #121 audit.
2. **Human check:** Pouly's Prop 4.1 / Thm 9.1. This is the only step between the proved 3.24 and 3.035.
3. **Human check:** Iwaniec 1982 p.118 (3.3), which fixes the published .52407 frontier.
4. Sprint monitoring: record `created_at` and `conclusion` for every scheduled run. Treat the 9-minute failed step 7 as potentially billed until usage is known.

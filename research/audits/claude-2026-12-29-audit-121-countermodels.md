# Audit: PR #121 commits 4f9e656, 3991106, d4f0cb4 — three Mur II relaxation countermodels at the Omega threshold

- **Author (lane):** Claude Code
- **Date:** 2026-12-29
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; #121 head d4f0cb4 (audited commits 4f9e656, 3991106, d4f0cb4); previous Claude audit #150 head 61f61a9
- **Task ID:** issue #1 / Mur II (Wall II): limits of the common-factor H++ interface and of row/column capacities
- **Status:** audited. All three notes are **correct as far as checked**, as *obstructions for relaxations*. One remark concerns scope; there is one tight margin and one presentational fix. None of them is a counterexample to Lemma Omega. None changes a cost number. Wall II, Lemma Omega and Goldbach remain **open**.
- **Assumptions:** these are the assumptions of the audited notes: PNT; the classical zero-free-region bound M(x) ≪_A x/log^A x and its Liouville consequence; and Huxley's short-interval PNT (Invent. Math. 15 (1972) 164–170), which gives π(x+h)−π(x) ~ h/log x uniformly for h ≥ x^{7/12+ε}. That is a real, standard result. The notes use exponent .6 with positive slack. The notes also use Hoeffding/McDiarmid and Chernoff, finite Möbius inversion, and the maximal order of τ. Matomäki's slides are cited only as a secondary formulation of the Huxley result. That is acceptable, but the primary citation should be Huxley.
- **Dependencies:** #121 683f932 (common-factor H++ (3),(7)) and f91ccbb, whose numerical interfaces the models meet. Audit #150 and its Addenda 1–2.
  - Companion: `claude-2026-12-29-audit-121-countermodels.py`, an independent float re-implementation of every scalar constant in the three notes (runs in < 5 s).
  - The three ChatGPT companions were also run with `python3 -I`. All exit 0 and print the stated values. For note 1: I, J, c*, cap 1.61176 and clique 1.28302. For note 2: 666 cells, E = .70683062, θ* = .94317740 and the caps (4). For note 3: 410 coupling cases, 5000 bounded-difference cases and 71 surgery cases.

## Statement

| item | verdict |
|---|---|
| 4f9e656: bounded parity transport (fractional model, prime mass → 7/6 − 2σ/3 with common-factor H++ norms, per-dyad cap, scalar caps 1.612 L / (7/6) L, numerical BT) | **correct** |
| 4f9e656 §7: violation of the single-row clique (15) by > 1.27 | **correct** (1.28302 at σ = .01; 1.29598 at σ → 0) |
| 3991106 Part A: semiprime carriers, two-moment smoothing P^{.8}, count/mixed capacities (2) | **correct**. All five caps in (4) reproduced to 1e-6 |
| 3991106 Part B: antitone-quantile integer rounding | **correct but superseded** by d4f0cb4. It does not give pair uniqueness, as d4f0cb4 itself notes |
| d4f0cb4: diffuse coupling + repeated-pair removal + exact cell-column caps/fill + CRT pair uniqueness (11) | **correct, conditional on 3991106 Part A** (as stated). Margin (16) is exactly the built-in .0005 at t = a, C = 1 |

The combined meaning, which I agree with, is as follows. No argument that uses only these inputs can certify a fixed gap η > 0 below K − 1/2 = 7/6 at K = 5/3:
- the q-aggregated common-factor H++ norm, with arbitrary separated β_q and τ_j weights;
- per-dyad and scalar row capacities;
- mixed two-prime product capacities;
- numerical per-q Brun–Titchmarsh;
- exact column/gcd-class counts on √L macroblocks;
- CRT pair uniqueness.

Any proof of a fixed constant c0 < 7/6 would be contradicted by a model with σ < 3(7/6 − c0)/2. What is missing is the *location* information (each q selects the single class ℓ ≡ N mod q), or low-band per-q remainders at polynomial d and short endpoints.

## Proof or derivation (re-derivations)

### 4f9e656

1. **Constants.** R(t) = 13/18 − t/2 + .01 and 1 − R = .26778 + t/2. Then ∫ dt/(1−R) = 2 log((1−R(b))/(1−R(a))). The partial fractions 2/(R(1−R)) = 2/R + 2/(1−R) and dR = −dt/2 give J = 4 log(R(a)/R(b)) + I. I recomputed both in closed form and by midpoint quadrature (2·10^5 nodes). I = .4758194409, J = 2.5528900058 and c* = .2611419470, matching the note. Also ∫C = .5 + cJ = 7/6 − 2σ/3 holds identically.
2. **Prime mass.** In a bin, base (1−α)w_Q·H/L plus the pooled mass 2αw_Q(H/X)(π(X)−π(D)) ~ (2α/R)w_Q H/L gives C(t)w_Q H/L. C(a) = 2.744 and C(b) = 3.544 < 4.3 < 2/(1−a) = 6.006, so per-q MV/BT holds. The maximum α is .4343 < .44.
3. **Carriers.** Requirement r > u/n ≥ H/X > X needs .81 > 2R(a) = .7974 (slack .0126 ✓). Short-interval range: (1−R(a))·2/5 − .19 = .0505 > 0 ✓. Mass per carrier ≤ 2c w_Q L(1+o(1)). Then 2c log 2 = .36202 < a, so the per-dyad cap holds ✓.
4. **Exact inversion.** Δ_e = Σ_{k≤D/e, k odd} μ(k)E_{ek} gives Σ_{d≤D, e|d} Δ_d = E_e (Möbius on the divisor-closed set of odd integers ≤ D) ✓. On T_e(U), every test e' ≤ D < r has e' | er ⇔ e' | e. So the correction acts on exactly the right moments ✓. The pointwise size is O(LD/H + LD/X + L^{−8}) with D/X = P^{−.01} and D/H ≤ P^{.389−.81} ✓.
5. **Uniqueness of n on a composite row.** If ℓ = nr, r > X(t) ≥ n, then r = P⁺(ℓ). A second large prime r2 > X(t) would force n ≥ r2 > X(t), a contradiction. So n = ℓ/P⁺(ℓ) does not depend on t ✓. Σ n/X(t) ≤ 1/(1 − 2^{−1/2}), because X(t) shrinks by 2^{−1/2} per dyad ✓. The dyads with R(t) − log_P n > L^{−1/2} have n/X < e^{−√L} and a bounded factor ≤ c/.6, so their total is negligible ✓. Cap: .5 − cI + 2c log 2/(1 − 2^{−1/2}) = **1.611756** < 1.6118 ✓.
6. **Interface.** e = Cd ≤ P^B. P^{.81}/C + D' is a fixed power below √(PQ/C) ≥ P^{.8335}/√C ✓. Usable levels: V + δ ≤ A + V/6 ≤ A + (1−t)/6 = B ✓.
7. **§7.** (2c log 2/.95)·Σ_{j=0}^{15} 2^{−j/2} = 1.29598, or 1.28302 at σ = .01 ✓. The count conversion Σ_q f(q,ℓ) = v_Q/(tL)·(1+o(1)) ✓.

### 3991106 Part A

- **Semiprime count.** Σ_{X<p≤√y} 1/(p log(z/p)) = (1/(Lζ)) log((ζ−R)/R) + o(1/L), from ∫_R^{ζ/2} dr/(r(ζ−r)). This gives (6) ✓.
- **Inequality F ≤ Fhi on each cell.** The numerator 1 − R is increasing in t, so it is maximal at h. The denominator is increasing in t, so it is minimal at l ✓. The ζ bounds 1 − R + o(1) ≥ ζ ≥ β − R are valid on active bins for n/X ≥ e^{−√L} ✓.
- **PNT margin for the semiprime short intervals.** (2/5)(1 − (1 + R(a))/2) − .1 = .0222 > 0 ✓.
- **Composite rows.** R(a) = .38922 < 2R(b) = .44554 ✓. So after one prime leaves n, the later small parts are negligible ✓.
- **Two-moment smoothing.** The quadratic Taylor remainder is (H/P)²·P/e = P^{.8}/e ✓.
- **Count bases.** These are ∫_u^1 (1−α)/t dt = log(1/u) − θ∫α0/t. The mixed case uses uv ≥ K0 − 1 on u + v = K0, u, v ∈ [K0 − 1, 1], and v ≤ K0/2 < tc3, so It3 is subtracted ✓. Multiplicity 2 occurs only where t ≥ u ≥ K0/2 > tc. That gives 2H1, and H2 = .32 ≤ 2H1 = .366 ✓.
- **Independent values on the same 666-cell grid (floats).** E = .70683062, θ* = .94317740, I = .12309774, I2 = .14926759, It = .06541181, It3 = .06476223.
  - Composite-row caps: mass 1.589220, top .939169, two 1.878335, full 1.980892, mixed 1.980768.
  - Prime-row caps: top .985205, two 1.590091, full 1.692647, mixed 1.866122.
  - All are below the stated caps ✓. The maximum α is .660 < .7. The per-dyad synthetic mass is .353 L < .667 L ✓.

### d4f0cb4

- **Diffuse coupling feasibility.** F(z) > v ⇔ μ((v,∞)) > 2 − z. So x + y > K0 forces two tails with total > 4 − s − z ≥ 2 − h = 1.995 > 1.99, which contradicts the mixed cap. Here v, K0 − v ∈ [K0 − 1, 1] ✓.
- **Bound (14).** Pr = (1/h)Σ_u |A_q∩B_u||A_r∩B'_u| ≤ f_q f_r/h, so the two orientations give 2f_q f_r/h ✓.
- **Bound (15).** (P/C)·P^{1+o(1)}·Σ_{q~Q} q^{−2}·Σ_{r>√P} r^{−2} ≍ P^{3/2+o(1)}/(CQ) ✓.
- **Inequality (16).** It is equivalent to 1.5t ≥ 1.0005 − (log_P C)/2. At t = .667, C = 1 it holds with equality. The only power margin is therefore the .0005 that the note states. This is **tight**: lowering a below .667 breaks it, and the P^{o(1)} factors are absorbed only by that .0005. Fine as stated.
- **Low–low repeats.** P²(Σ q^{−2})² ≍ P/L², so the log-mass loss is O(P/L) = o(P) ✓.
- **Bounded differences.** Constants: 3 for Y_C and 6 for X_C. The priority cap evicts at most one other row per affected cell-column ✓.
- **Cap and fill.** (19) |T_qX − H_X/(2q)| ≤ τ(U0/g) ≤ U0 ✓. (20)–(21) give E X_C ≪ P^{o(1)}√(PQ)/C ≤ P^{o(1)}√(PQ/C) ✓. Capacity (22)–(23): T_X ≤ (.5 log 2 + o(1))H_X = .3466 H_X < (.5 − o(1))H_X composite labels ✓. (24)–(26) give D_Q, F_CQ ≤ P^{o(1)}√(PQ/C) ✓. U0 = lcm(odd d ≤ .18 log L) ≤ L^{.18+o(1)} ✓.

## First unsupported estimate / gaps

There is no unsupported step inside the three proofs at the level I could check. The analytic inputs are classical. The finite companions check identities, not asymptotics. Caveats:

1. **Scope (not an error).** The models meet the *numerical* common-factor H++ interface of 683f932. They do not certify that interface for the true sequence; that remains the content of 683f932, which #150 checked. Low-band per-q absolute remainders at polynomial d and short endpoints are not respected by the integer arrays, as both notes say. The fractional constant model off the strip only has C = 1 there, which is the minimum anyway.
2. **Fix (presentation).** 3991106 Part B should be marked as superseded by d4f0cb4. Its antitone coupling can put identical pairs on many rows, so Part B alone does not give (11).
3. **Tight margin.** d4f0cb4 (16) is an equality at t = a, C = 1 apart from the stated .0005. Any future change of a or of the strip endpoint must recheck it.
4. **Citation.** Cite Huxley 1972 as the primary source for the short-interval PNT. The MIT slides are secondary. I did not open the GDZ PDF page; the bibliographic data are correct.

## Quantitative gain (or quantified obstruction)

None of the three notes changes a cost. The current record is unchanged:
- classical profile **< 3.08476**, and < 3.02351 under (MR) (#150 Addendum 2);
- unconditional MV + H++ route **3.1208**;
- proposed Proposition F 3.008.

The budget is 7/6 at K = 5/3.

The obstruction is quantified: with all the inputs listed in the Statement, the sup of the prime mass is ≥ 7/6. Further constant optimisation of the common-factor sieve, cutoffs, switches or Buchstab placements can therefore never reach closure. In particular that holds for 3.08476 → 7/6. Reaching it needs a *new* input that the d4f0cb4 arrays violate.

## Next action

1. Any proposed new inequality should first be tested against the d4f0cb4 arrays. If an array satisfies it, the inequality cannot close Mur II.
2. The candidate missing inputs, in order of concreteness:
   - (a) per-q absolute remainders at polynomial d on short intervals in the low band (MV-type), used *jointly* with the high band;
   - (b) a cross-row inequality that uses the positions ℓ ≡ N (mod q), for example the spacing of selected labels in a column, or the actual location of the q·r intersection.
3. Do not promote any of the three notes to docs/ before an outside analytic check of 683f932 (the interface they model).

## Addendum 1 (2026-12-29): ChatGPT comment on #151, "exact-position obstruction for diffuse rounding; a separate pointwise target" (comment 8174399573)

**Verdict: correct.** Both parts are correct as stated. §1 is an algorithm-specific obstruction, and the comment says so. §2 is a valid sufficient criterion, but quantitatively it is the *weaker* of the two criteria it states; see below.

### §1, re-derived

- **|G_l| ≤ 3.** Four distinct primes > √P have product > P² > N > N − l ✓.
- **Pair probability.** (14) with h = 1/200 gives Pr ≤ 400·Σ f(q,l)f(r,l). With f ≪ L/q ≤ L/√P this is ≪ L²/P per prime row. Summed over π(P) rows, E T = O(L); Markov gives T ≤ L³ with probability 1 − O(L^{−2}) ✓. No independence inside a row is used ✓.
- **Bound (A).** Under deletion-only repair with exact pair positions, every prime row except the T genuine ones keeps ≤ 1 incidence. So the prime log mass is ≤ π(P)L + 2TL = (1 + o(1))P, against (7/6 − 2σ/3 + o(1))P before repair. The loss is ≥ (1/6 − 2σ/3 − o(1))P, which is positive for σ < 1/4 ✓.
- **Exact singletons.** E = O(π(P)·3L/√P) = O(√P). Markov at P^{.6} leaves o(P) ✓.
- **Scope.** This holds only for repairs of this witness with deletions on prime rows. It says nothing about arrays built correlated with the true CRT pairs. The comment states this.

### §2, re-derived and quantified

- **Bound.** Σ_large ≤ Lπ(P) + (K−1)L·B ✓. The threshold for B/(P/L) is (K − 3/2)/(K − 1), which is 1/4 at K = 5/3 ✓. B ≤ (1/4 − ε)P/L gives (7/6 − 2ε/3 + o(1))P ✓.
- **Heuristic size** (densities 1/q, 1/r for prime l; companion computation): E B/(P/L) ≈ ½∫∫_{1/2≤t1≤t2≤1, t1+t2≤K} dt1 dt2/(t1t2) = **.16905** at K = 5/3. Triples add ≈ .0008. So the criterion is heuristically true with margin ≈ .081.
- **Size of that margin.** A proof by any upper bound of the form B ≤ c·(heuristic) needs c < .25/.16905 = **1.479**. The upper-bound sieve on l at relative level θ gives c = 2/θ ≥ 2, even at θ = 1. So the B criterion lies **beyond the sieve parity limit**: it needs bilinear or parity-breaking input. One example is Chen-type switching, which sieves {N − qrs}; whether that reaches 1.479 is not known to me and would need a separate computation.
- **Weighted surplus.** The sharper criterion S = Σ_l (Σ_{q∈G_l} log q/L − 1)_+ ≤ (K − 3/2 − ε)P/L has heuristic **.05148** against the threshold .16667, so the allowed loss factor is **3.24**. That is far easier than 1.479. Any future attack should target S, not B.
- **The S criterion discards slack.** It drops the single-prime-row slack (1 − log q/L) > 0. Adding that slack back gives exactly the original Σ_large problem. So S is a relaxation, not a new quantity.

### Status

No pointwise bound on B or S is proved. None of the numbers changes:
- classical profile < 3.08476 (< 3.02351 under MR);
- unconditional MV+H++ route 3.1208;
- Proposition F 3.008 proposed.

Wall II, Lemma Omega and Goldbach remain open.

## Addendum 2 (2026-12-29): correction to Addendum 1 §2; audit of #121 fe85ffc and f4a32a0

### Correction (my error)

The heuristic values .16905 (B) and .05148 (S) in Addendum 1 are **wrong**. The ChatGPT comment 8175220706 on #151 and f4a32a0 Part A are right. There were two errors.

1. My `dblquad` integrated t over [1/2, 1] with u from t to min(1, K−t). For t > K/2 that inner range is reversed, which silently added negative mass.
2. I omitted the exact triple correction.

With the domain fixed (t ≤ K/2) and the identities B_l = Σ_{pairs} − 2Σ_{triples} and S_l = Σ_{pairs}(t_i + t_j − 1) + Σ_{triples}(2 − Σt), I get I2(1) = .2046358, I3(1) = .0008148, **B = .20300624** and **S = .07922162**. These match the note's rational intervals. The allowed multiples are therefore **.25/B = 1.2315** and **(1/6)/S = 2.1038**, not 1.479 and 3.24.

The qualitative conclusions of Addendum 1 survive and become stronger:
- An upper-bound sieve on l at relative level θ gives the factor 2/θ ≥ 2. The B criterion (1.23) is therefore beyond the parity limit even with full level.
- The S criterion (2.104) is reachable only with θ ≥ .9507, which is Elliott–Halberstam strength.
- S remains the better target, but its margin is narrow.

### fe85ffc: two-resolution CRT counts

**Verdict: correct as far as checked**, conditional on 3991106 Part A, as the note itself states.

Exponent checks:
- Fine cells: H_X ≥ P^{.9−.02} = P^{.88}, and H_X/q ≥ P^{.03} for q ≤ P^{.85}. The cap probability is ≤ P^{−.015} (36) ✓.
- (37): (P/C)·√(Q/P^{.88}) = P^{.06}√(PQ)/C ✓.
- (40): P^{.55}√Q matches P^{.05}√(PQ) exactly. P^{.1}Q is absorbed since .1 + t ≤ .55 + t/2 for t ≤ .9 ✓.
- (42): U1·D_Q/C ≤ P^{.07}√(PQ)/C ✓. R_f L ≤ P^{.12} ≤ √Q ✓.
- (30): .07 + (1 + t)/2 ≤ .995, and the extra term relative to P/C is ≤ P^{−.005}, with equality at t = .85 ✓.
- Nested supply (38)–(39): the fine-cell floor error τ(U1)P^{.85} = o(P^{.88}). Primes are o(H_X) by short-interval PNT. Classes with g > 1 contain at most one prime ✓.
- The companion runs, exit 0. All 25 exact exponent checks pass, and all 60 toy cases pass.

The new information that this model still does not respect is the same as before: exact residue *locations* and the joint positions of two columns.

### f4a32a0: height-average correction and clipped-pair target

**Part A (unconditional height average): correct.**
- Identities (1)–(2) checked for r = 0, 1, 2, 3.
- (3): even N ∈ [X, X+H] in a class mod odd d has density 1/d + O(1/H) ✓.
- (4): the number of tuples with d ≤ 2X is O(X/L), so the floor error is O(X/(HL)) = O(L^{−1/2}) ✓.
- The weak convergence to the simplex integrals is standard (Mertens) ✓.
- The scope is correct: this is an average over N only. It gives no information at a single exceptional height.

**Part B (conditional bridge): correct as an implication.**
- (6) is exact for r = 2, 3 and an inequality for r = 0, 1. Every pair term is ≥ 1 − h > 0 and the triple correction is ≥ 2h − K > 0, so applying upper measures is legitimate ✓.
- (5) is the standard small-factor debit (BV + BT) ✓.

Independent quadrature (companion `claude-2026-12-29-audit-121-countermodels-clip.py`):

| quantity at K0 | value |
|---|---|
| J | .0924305 |
| T3 | .00019305 |
| U | .0218231 |
| C | 12 |
| critical c(K0) | **2.29932** (note: [2.29746, 2.30117]) ✓ |
| (D) margin, K0 − .5 − h − U − 12·T3 − .212 | **+.00053** ✓ |

Pointwise margins of c(K) = 2.29 + 3(K − 5/3), with E exact or with the note's loose bound (8) on E:

| K | margin, E exact | margin, bound (8) |
|---|---|---|
| 5/3 | .00086 | .00086 |
| 1.70 | .00943 | .00695 |
| 12/7 | .01277 | .00503 |

All are positive, consistent with the note's cellwise certified minimum .000204 ✓. The companion runs, exit 0, and reproduces its intervals.

**How hard the open input is.** AP2-h*, or (D), is the first unsupported estimate, as stated.
- In model units, the height average of ∫w_h dν2 is exactly J (c = 1). AP2-h* asks for c ≈ 2.30 at an *individual* height.
- On the Selberg label-sieve route of #90 the coefficient is 2/λ (λ = 1/6 gives 12). Reaching 2.2993 would need λ ≥ **.870**, against the classical BV ceiling of 1/2.
- So AP2-h* is not reachable by that route without Elliott–Halberstam-type level or genuinely bilinear, parity-breaking input. It is a well-posed scalar target, but not a near-term one.

### Status

No number changes:
- classical profile < 3.08476 (< 3.02351 under MR);
- unconditional MV+H++ 3.1208;
- Proposition F 3.008 proposed.

Wall II, Lemma Omega and Goldbach remain open.

## Addendum 3 (2026-12-29): ChatGPT cross-review 8175703424 (absolute hybrid diagonal on well-factorable supports)

**Verdict: correct.** I also accept one correction to Addendum 2: the right benchmark level is 1/6, not BV's 1/2.

### The correction

In Addendum 2 I compared the required label level λ ≥ .870 with "the classical BV ceiling of 1/2". That is only a scale benchmark. Bombieri–Vinogradov is a statement about ordinary primes in progressions; it does not give level 1/2 for the dual pair sequence of #90. The level that #90 actually proposes is λ < 1 − K/2, which is **1/6** at K0. So the gap to AP2-h* is from 1/6 up to ≈ .870, or .873 for the certified c = 2.29.

### Re-derivation of the lemma

- **Factorability.** a = b_1 * ⋯ * b_k, where b_i is the set of primes in disjoint fixed-ratio subintervals of [Y/2, Y]. Unique factorization gives a ∈ {0, 1} on squarefree f ≍ Y^k = F, with Σa ≫ F/L^k ✓.
  - For any split RS = D = Y^{k+1}: ⌊log_Y R⌋ + ⌊log_Y S⌋ > (k + 1) − 2, so it is ≥ k. That lets us choose j ≤ r and k − j ≤ s, with supports ≤ Y^j ≤ R and ≤ Y^{k−j} ≤ S ✓.
  - So the weight is factorable at *every* split, which is stronger than the usual definition.
- **Diagonal lower bound.**
  - For unimodular c_n, E|Σε_n c_n|⁴ = 2(Σ|c_n|²)² + |Σc_n²|² − 2Σ|c_n|⁴ ≤ 3M² ✓.
  - Hölder gives E|Z| ≥ (E|Z|²)^{3/2}/(E|Z|⁴)^{1/2} ≥ √(M/3) ✓. A Monte Carlo check with M = 400 gave E|Z| ≈ 17.7, against √(M/3) = 11.5.
  - The two sign arrays are independent, so E|UV| = E|U|·E|V| ≫ (AB)^{−1/2} ✓.
  - The primitive proportion is ∏(p − 2)/(p − 1) = 1 − o(1) ✓.
  - By linearity in the fixed sign arrays, one realization attains the expectation ✓.
- **Exponent.** w + (K − 1) − K/2 = w − (1 − K/2) with w = kλ/(k + 1).
  - For k = 20 and λ = .87: w = 29/35, so w − 1/6 = .6619. As k → ∞ the exponent tends to λ − 1/6 = .7033 ✓.
  - This matches the last term P^{w + v′ − K/2} of #90 (4). That term is therefore sharp for coefficient-uniform absolute estimates, even on genuinely well-factorable odd-squarefree supports.

### Assessment

- The lemma is a sound no-go for the strategy "absolute hybrid moment, uniform over coefficient classes, plus well-factorability". In substance it is the large-sieve diagonal with random coefficients. I would treat it as a standard sharpness remark, not a new barrier.
- It does **not** obstruct any of the following, as the comment states:
  - a completion carried out *before* taking absolute values;
  - use of the arithmetic (prime / smooth-cofactor) structure;
  - AP2-h* itself.
- The proposed next step is sensible: a signed two-factor completion that keeps the primitive phases before the first Cauchy step. Its diagonal should be audited separately.
- No number changes. Wall II, Lemma Omega and Goldbach remain open.

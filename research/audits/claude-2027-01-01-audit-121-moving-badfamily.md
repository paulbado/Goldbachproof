# Audit: PR #121 43f9d1c..c026721 — M23 Lean-first mass budget, private-owner rarity, shared terminal pairs, internal-wedge counter-obstruction, moving-radius BadFamily exceptional set

- **Author (lane):** Claude Code
- **Date:** 2027-01-01
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; audited PR #121 range 43f9d1c..c026721 (10 commits, 8 notes, 4 scripts, 7 Lean modules)
- **Task ID:** issue #1 / PR #121 / Mur II (M2/M3)
- **Status:** audited
- **Assumptions (checked against the notes):** PNT, reciprocal Mertens, Selberg Λ² upper sieve (dimension 2 and 3), Brun–Titchmarsh in the Montgomery–Vaughan form (*The large sieve*, Mathematika 20 (1973), Thm 2), the analytic large sieve (same paper, Thm 1), Rosser–Schoenfeld (1962) explicit Chebyshev bounds, Bombieri–Vinogradov (in `wallii-shared-terminal-local-deficits` §3 only). No Proposition F, no Pouly, no Hughes input in any new claim.
- **Dependencies:** my earlier audit #178 (hmass caveat); `research/audits/claude-2027-01-01-audit-121-moving-badfamily-check.py` (independent numerics and finite-witness check).

## Statement

**Verdict: correct as far as checked, with caveats. No error found. No change to the Brun–Titchmarsh cost ledger.** These notes are Mur II combinatorial and exceptional-set results. None of them touches ∫C(t).

| Note (commit) | Claim | Verdict |
|---|---|---|
| m23-lean-density-audit (43f9d1c) | Lean row/sweep identities; conditional 42.76 % density certificate | correct; conditional (see #178: hypothesis is Wall-II strength) |
| m23-lean-first-mass-budget (52f4da1) | integer product bound ⇒ ¬BadFamily; explicit repeated-power tail R; parity injection | correct; the product bound itself is a Wall-II-strength target (the authors say so) |
| m23-lean-incidence-private-terminal (63b7093) | T ≤ (8/(2−K)²+o(1)) P log L/L²; private fraction ≪ log L/L | correct (asymptotic, fixed ε) |
| wallii-shared-terminal-local-deficits (ff436e7) | E_H ≪ PH/L³ (three-root sieve); local cap 2t ≤ max(i−3,P−i); ≥ (1/40−o(1))m disjoint internal wedges under BadFamily | correct; the 3-root Selberg lower bound is sketched and needs a referee |
| wallii-internal-wedge-obstruction (d450f42) | polynomial-H extension of E_H; averaged counter-obstruction C2−2C3 > 1/5 | correct |
| wallii-exact-double-wedge-obstruction (9bd270e) | exact doubles: C2−3C3 > 0.2008, G/7 packing ⇒ > m/35 disjoint wedges on a positive share of heights | correct |
| wallii-explicit-wedge-witness (902534f) | P=20011, N=15670822: 73 > m/40 disjoint exact-double wedges | independently re-verified |
| wallii-global-moving-badfamily-exception (1c06243, 569dd3c, c026721) | \|E_Y\| ≤ 16300·Y^{1−ε²/7}; whole-sector count O_ζ(X^{62/105+ζ}); rank cuts under FirstFailure | correct; asymptotic, with no explicit Y₀ |

## Proof or derivation (what was re-derived)

**Moving-radius exceptional set (the main new claim).** I re-derived every step.
1. *Terminal band q ∈ (Y^{1−η}, 2Y), η = ε²/14.* The Selberg main term is 8X_b/(c_{Nb} log²X_b). c_M matches ∏(1−g(p))^{-1}(1−1/p)². Bernoulli monotonicity gives G_M/G_2 ≥ ∏_{p|M,p>2}(p−2)/(p−1) = c_M/c_2. The singular average uses b c_N R_N(b) = Σ_{d|b} a_N(d) with a_N(p) = −1 (p|N) and 1/(p−2) otherwise, and Σ a_N(d)/d = c_N holds. log(B/A) = ηL + log 2. Hence T/m ≤ 8η/(ε−η)² ≤ (4/7)(42/41)² = 1008/1681 ≈ 0.59964 ✓.
2. *Low band q ≤ Y^{1/100}.* MV–BT with log(Y/q) ≥ (1−γ)L gives 2γ/(1−γ) ✓. First-power total ≥ K − o(1) after the repeated-power tail ✓. So Z(N) ≥ 2/3 − 1008/1681 − 101/9900 = 945619/16641900 ≈ 0.05682 > 1/20 ✓. This holds for every height at every radius P ∈ [Y,2Y], with the same label set I ✓.
3. *Collision step.* Z(N) = Σ(t_q/q)Σ_{a≠0} S(a/q)e(aN/q) ✓. After Cauchy and adding a = 0, the dual side is Σ_{N,M}Σ_{q|N−M} t_q: the diagonal is hD₀, and off the diagonal the sum is ≤ log|N−M|/L ≤ 3 ✓. The large sieve on each dyad gives A_s ≤ (2Y/U + 8Q)/m ✓. Absorption gives h ≤ 800 A_s D₀. With m ≥ Y/(2L) this is 16259.84·Q²/Y ✓ (the check script reproduces 406496/25).
4. *Stratification.* 105k[62/105 − (1−(2−k)²/7)/k] = (3k−5)(5k+9) ✓. At k = 5/3 the band exponent equals 62/105 exactly ✓. For K ≥ 9/5 the §12 fallback gives Y ≤ X^{5/9} and 5/9 < 62/105 ✓.
5. *§12 fallback.* This is the classical arithmetic large sieve (Montgomery; MV 1973), because heights in E avoid the m classes i mod q for every prime q ∈ (2Y,4Y]. The bound |E| ≪ Y log²Y is right. **Caveat on novelty:** this fallback alone already gives O(X^{3/5} log²X) for the whole sector. The genuinely new content of §§1–9 is the exponent gain 3/5 → 62/105+ζ (≈ −0.0095).
6. *Rank cuts.* `firstFailure_rank_cut` follows directly from the Lean definition of FirstFailure, which is universal in N. The P=103, N=404 example checks out: N−3 = 401 is prime, and the residues are 404 mod 97 = 16 and 404 mod 101 = 0 ✓.
7. *Uniform band (§11).* With ε ≥ √(42 log L/L): ηL ≥ 3 log L, A_s ≤ 20/L², and the relative sieve error is O(log L/(εL)) → 0 ✓.

**Terminal / private-owner / shared-pair sieves.** Ranges check out: b ∈ [dA, B], X_b ≥ P^η, z_b < P^{1/6}, and "≤ 3 band primes per row" because q > √P and N < P². Dyadic summation of (1) gives Σ q k_q(k_q−1) ≪ P²/L², and (3) follows ✓. The private-row injection (no two private rows share a prime base) is correct.

**Repeated-power tail.** The three ranges check out. The telescoping tail is Σ_{n>L} log n/(n(n−1)) ≤ (log(L+1)+1)/L. This is proved by telescoping and checked numerically; it is tight only to about 10⁻⁵ at L = 1000, but it is valid. The parity injection (odd q, even gap ≥ 2q^e > P−3) is correct. The witness 1331·9 = 11979 ✓. The BV constant is 0.2(1+log(0.49999/0.2)) = 0.3832541… ✓.

**Wedge counter-obstruction.** Direct integration gives C2 = 0.204636 and C3 = 0.000815 ≤ 1/972 ✓. The certificates check exactly: fine grid sum = 407848111127 ✓, exact-double bound 32535697001287/162000000000000 > 1/5 ✓, and the Lean 30-grid sum 38157088 gives > 7/40 ✓. The G/7 packing is correct because every cohort vertex has exactly two band primes. The positive share of heights, ≥ 0.0005, is correct.

**Finite witness.** My own verifier (sympy factorisation, not the author's code) confirms all of the following. There are 73 vertex-disjoint wedges in 219 distinct rows, all rows genuinely Deficient. Every maximal prime power is ≤ 2020. Each row has exactly two band primes in (√(P/2), P/log P]. 73 > m/40 = 56.55. N−3 is prime, so this is not a BadFamily.

**Lean.** CI run 53131366795 at c026721 is green. It prints `#print axioms` for every new declaration in M23Mass, M23Incidence, M23LocalDeficits, M23LocalCut, M23DoubleObstruction, M23RankCuts and M23CollisionAbsorb, and every list is within {propext, Classical.choice, Quot.sound}. A source grep finds no `sorry`, `admit`, `native_decide` or `axiom` (wedgeGrid30 uses kernel `decide`). The intermediate commits 1c06243 and 569dd3c failed the Lean build, as the note reports. Only c026721 certifies M23CollisionAbsorb. Note that `lean-action` runs with `axiom-audit: false`: certification rests on the explicit `#print axioms` lines, which I read in job 164528412920.

## First unsupported estimate / gaps

- The exceptional-set theorem bounds how many heights can be bad; it cannot exclude a single one. What is missing is a pointwise bound Z(N) < 1/20 for the primitive middle-band discrepancy, or a way to force many bad heights from one minimal failure. This is the authors' own §8, and I agree.
- M23CollisionAbsorb formalises only the scalar absorption. The analytic inputs (terminal sieve, BT, large sieve, prime-factorisation mass) are paper proofs.
- Dimension-3 Selberg lower bound G(z) ≥ c₀ log³z/6 via Bernoulli coupling (shared-terminal §1): this is standard, but written as a sketch. It needs a referee before being cited as a theorem.
- No effective Y₀ anywhere, so none of these results can be combined with a finite computation yet.
- The counter-obstruction is logically sound. It shows that any route to Wall II through local wedge rarity (rows that are deficient, smooth, with capped prime powers) is dead. The global absence of non-smooth rows has to enter.

## Quantitative gain (or quantified obstruction)

- Bad heights in the whole sector P^{5/3} ≤ N ≤ P² number O_ζ(X^{62/105+ζ}), against O(X^{3/5} log²X) from the classical arithmetic large sieve. This is unconditional and ineffective in Y₀.
- Shared terminal pairs: O(PH/L³), which saves log log P over the one-prime terminal incidence count.
- Obstruction: on ordinary heights, more than m/35 disjoint wedges exist. This exceeds the BadFamily-necessary threshold of m/40.
- **Brun–Titchmarsh ledger at K = 5/3 is unchanged.** The budget is ∫C(t) < 7/6. Best proved is 3.24 (MV + H++). The standalone published-cap envelope is 3.148 (#178 Addendum 1), which the PI has not yet adopted. Proposed: 3.008 (F).

## Next action

- Look for a pointwise, or few-height, version of the collision inequality. One route is to exploit FirstFailure rank cuts, so that one minimal failure forces several bad heights.
- Extract explicit thresholds for §§2–4.
- Referee the dimension-3 sieve lower bound.
- Do not pursue further local-only wedge-count contradictions.

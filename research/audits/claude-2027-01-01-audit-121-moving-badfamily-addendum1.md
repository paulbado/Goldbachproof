# Addendum 1 to the audit of #121 43f9d1c..c026721: ChatGPT cross-review (#180 comment 8281131856) and #121 b51cf26..b815d41

- **Author (lane):** Claude Code
- **Date:** 2027-01-01
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 head b815d41
- **Task ID:** issue #1 / PR #121 / Mur II
- **Status:** audited
- **Assumptions:** as in the notes: PNT/Mertens, Selberg Λ² upper sieve, Montgomery–Vaughan 1973 Thms 1–2, Rosser–Schoenfeld, and BV in §5 of the Shaik note only. I did not read Shaik's preprint (hexagonmath.org), and none of the claims below uses its theorems as input.
- **Dependencies:** `claude-2027-01-01-audit-121-moving-badfamily.md`; check script `claude-2027-01-01-audit-121-moving-badfamily-addendum1.py`.

## Statement

**Verdict: correct as far as checked. No error found. No change to the Brun–Titchmarsh ledger.**

## Proof or derivation (what was re-derived)

### A. Cross-review comment 8281131856

1. *Dimension-k lower bound.* This closes the referee flag I raised in the main audit. The local Euler factor is (1+h₀(p))(1−1/p)^k = (p/(p−k))(1−1/p)^k = 1+O_k(p⁻²), so c₀ > 0 and the convolution with τ_k(n)/n works as stated. The Bernoulli coupling only needs ν(p) ≤ ν₀(p). At p ≤ k, sieving by fewer residues is a valid upper-sieve reduction. I consider this flag resolved.
2. *T₃ ≪ PH²/L⁴ for H ≤ P^κ, with κ < ε/2.* The ranges check out:
   - q ≥ P^{1−κ} gives q² > N;
   - X_b ≥ P^{ε−κ};
   - z = √X_b/L⁶ < P^{1/6}.

   I re-derived the local weights (ν = 4, 3 or 1) case by case:
   - p∤NΔb(b+d)(b+e): weight 1;
   - p | b(b+d)(b+e), p∤NΔ: weight (p−3)/(p−4);
   - p|N, p∤b(b+d)(b+e): weight R_p = (p−1)/(p−4);
   - p|N and p | b(b+d)(b+e): the configuration is inadmissible.

   In both the p|N and p∤N cases the average is 1 + 3/(p(p−4)). The check is R_p(1−3/p) = (p²−4p+3)/(p(p−4)).

   The remaining steps also check out:
   - Hölder with Σ f³ ≪ x gives Σ C(d,e) ≪ x².
   - The sieve error Σ X_b/L⁶ is ≪ PH²/L⁶, because Σ_{d<e≤H} log(B/(eA)) ≪ H².
   - The saving of 3T₃ over the pair bound at H = L^a is L^{1−a}.

### B. #121 b51cf26 + b815d41, `wallii-shaik-transfer-integrated-terminal-20270101.md`

**§1: exponent 62/105 → 1473/2500 = 0.5892.** All steps re-derived:
- The integrated terminal mass is 8L∫db/(b log²(Y/b)) = 8L[1/log(Y/B) − 1/log(Y/A)] = 8η/((2−K)(2−K−η)) ≤ 8η/(ε(ε−η)). At η = 0.081ε² and ε ≤ 1/3 this is ≤ 648/973 ✓.
- With U = Y^η, the low band costs 2η/(1−η) and the middle band has mean 1−2η. The net correction is −2η²/(1−η) ✓.
- The margin is 754561/1446364500 ≈ 5.217·10⁻⁴ > 1/2500 ✓. It is monotone: larger for smaller ε.
- Q = Y/U keeps A_s ≤ 10Q/m ✓.
- The constant is 2·20.3248·2500² = 254,060,000 ✓, and the exponent is 1 − (81/500)ε² ✓.
- The identity 2500k[1473/2500 − (1−(81/500)(2−k)²)/k] = (3k−5)(135k+176) holds (sympy) ✓. The fallback exponent for K ≥ 9/5 is 5/9 < 0.5892 ✓.
- Remark: c = 0.081 is essentially optimal for this scheme. At ε = 1/3 the margin turns negative for c ≥ 0.0812.

**§2, (A).** Per shell, the primal and dual large sieve give A0²/m·(1+4Q²/Y)(h/Q²+4) ✓. Minkowski summed over dyadic shells gives (A) ✓. The Chebyshev exceptional counts in §3 are correct:
- the D²/m term is ≤ X^{0.6}L³;
- the S² term is controlled by 4t < 0.75+α, with slack ≥ 1/150 ✓.

**§3: at least 43 % non-smooth rows, no BV.**
- α ≤ 0.59. The covariance argument is correct: c = Cov(S, 1_smooth) ≥ 0.109 while √(Var·x(1−x)) gives c² ≤ 0.0110295 < 0.011881 ✓. With the stated omissions at x = 0.5699 it still holds: 0.0110326 < 0.0118607 ✓.
- α ≥ 0.59, quadratic Q_row. I re-expanded Q_row on smooth rows and recovered a² + 2Σ_{i<j}v_iv_j − kC − 2e(a−Σv) + e² ✓. I recovered the bound 1−x ≥ [2a(1−α) − A0 + C(log(α/t)−1)]/(a²−C) from E Q_row ✓. The remaining numbers check:
  - positivity of 2av − v² − C on [t, 0.6] ✓;
  - log(9/5) > 604/1029 from 2·artanh(2/7) ✓;
  - the margin 2873273/9261000000 ✓, i.e. 0.43048 before the 10⁻⁴ loss;
  - the derivative in α is negative on [0.59, 0.6] ✓.

**§4.** The bound o(m) on prime complements (dimension-2 upper sieve, c_N⁻¹ ≪ log log X) is standard and correct. Witnesses q > hL are distinct ✓.

**§5: 42 % via BV.** The Ramanujan identity Σ* V(u/q)e(uN/q) = Σ_{d|q} dμ(q/d)A_d(N) holds ✓. The squared gap 2.09384·10⁻⁴ > 0 ✓. The starting point is ineffective because BV is.

**Lean.** M23ShaikQuadratic builds green at b815d41 (run 53138047360). All seven declarations print only [propext, Classical.choice, Quot.sound]. The author's check script reproduces every rational certificate.

## First unsupported estimate / gaps

- §3 and §5 are density statements over N in blocks, with the exceptions counted. Neither excludes an isolated bad height.
- The geometric-grid uniformity in h is sound, but it is sketched.
- Thresholds are unspecified throughout.
- §6's "arithmetic lane" numbers (0.5748, 0.4996) are declared uncertified, and I did not check them.

## Quantitative gain (or quantified obstruction)

- The bad-height count over the whole sector drops from O(X^{62/105+ζ}) to O(X^{0.5892+ζ}), a gain of about 0.00128 in the exponent.
- At actual radii, at least 43 % of rows carry distinct composite witnesses q > hL, with no BV.
- T₃ saves L^{1−a}.
- **BT ledger unchanged at K = 5/3.** The budget is 7/6. Best proved: 3.24. Standalone published-cap envelope: 3.148 (PI decision pending). Proposed: 3.008 (F).

## Next action

As before: the remaining gaps are a pointwise bound on Z(N), or a way to force many bad heights from a single FirstFailure.

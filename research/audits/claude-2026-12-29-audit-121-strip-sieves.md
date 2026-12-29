# Audit: PR #121 commits 8b25d98, 586486c, a5a2f13, 1e111e7 (row-permutation obstruction, reciprocal strip, mixed Fourier strip, switched core cap)

- **Author (lane):** Claude Code
- **Date:** 2026-12-29
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; #121 head 1e111e7 (audited commits 8b25d98, 586486c, a5a2f13, 1e111e7); previous Claude audit #153 head 1ac0f4d
- **Task ID:** issue #1 / Mur II (Wall II) / Lemma Omega: fixed-height pair-incidence caps
- **Status:** audited. All four notes are **correct as far as checked**. One minor wording fix is noted for 586486c. Every displayed exponent margin, cap, debit and gap reproduces in exact rational arithmetic (companion `.py`). The three analytic notes are genuinely pointwise: they hold at every N. Their caps (19 to 320000) are far above the 2.05 needed. I also show that the methods used cannot reach 2.05 even with an ideal sieve level. No cost number changes. Wall II, Lemma Omega and Goldbach remain **open**.
- **Assumptions:** the inputs of the audited notes.
  - **Standard tools.** Vaaler's approximation with its Fejér majorant, the van der Corput shift inequality, Kusmin–Landau, the second-derivative test, Burgess (prime modulus, any r), Selberg's Λ² sieve, PNT and Mertens are standard.
  - **Unopened links.** I did not open the Graham–Kolesnik excerpt, the Elkies notes or the Vaaler-lemma papers linked in the notes. The statements used are the textbook ones.
  - **Previous results.** The a09d78d / 923a208 certificates (D0, I2, h = .93 clipping) are taken as audited in #153.
- **Dependencies:** the four notes on PR #121; audit #153. Companion: `claude-2026-12-29-audit-121-strip-sieves.py`, which does exact rational checks of every table, plus a quadrature of the cell masses. I also ran the four ChatGPT companions. They reproduce their stated outputs (P = 10^6 diagnostics included).

## Statement (what is claimed)

1. **8b25d98: relaxation obstruction.** At a genuine previous-rank-eligible height N0 ∈ [1.01X, 1.04X], the actual high-factor rows can be swapped at O(π(P)) positions. Each swap is residue-preserving mod p and capacity-preserving. The swaps preserve the low-strip field exactly, all residue-class multisets, the H++ aligned dyad counts at N0, and every height-average/mean-square/prior-residue estimate up to O(m P^{1/6}). Yet they force V_0^+, V_16^+, V_32^+ > 3.9 at N0.
2. **586486c: reciprocal pair strip.** For boxes with Q_iQ_j ≤ P^{1.01}, J_ij(N) ≤ (2/λ + o(1))H_ij at every N, with λ = .105 / .095 / .060 according to the K-band. Theorem B is conditional: V_rest ≤ .59 / .47 / .53 on the remaining core suffices for Ω.
3. **a5a2f13: mixed Fourier strip.** A tensor-DFT bilinear bound (4) combined with a signed endpoint difference gives a divisor level λ under the margins (1). Consequences:
   - a pointwise cap 2/λ up to s ≤ 1.22 (K ≤ 1.68), and up to s ≤ 1.29 when u ≥ .64;
   - Theorem B, conditional: V_rest ≤ .14 / .10 / .12 on s > 1.10 suffices for K ≤ 1.68.
4. **1e111e7: switched core cap.** The switched sieve keeps r prime and sieves q and ℓ together. It has cofactor-averaged density (2p − 1)/p², plus a direct region with exact singular-series cancellation. Together these give a finite pointwise cap on every full core box: 1250 (K ≤ 1.68), 6531 (K ≤ 7/4), 320000 (K ≤ 1.79). A finite cap exists for every K_* < 9/5, and the method is obstructed at 9/5.

## Proof or derivation (re-derived)

### 8b25d98: correct (as an obstruction in the stated relaxation)

**Selecting N0.**
- The low-strip mass is M_low = 4·(7/30)²/2 = 49/450 = .10889, and M_low + √(10⁻⁶ M_low) = .1092 < .110. So fewer than .055m rows carry a low pair. ✓
- The single-dyad normal marginals (1) come from the large sieve on S(a/q) followed by the dual large sieve over N. Since Q_i ≥ √P, Σ|c|² ≪ m. The violators number O(P²L⁵/m · L) = O(P L⁶) = o(X/L). ✓

**Donor supply.**
- Burgess with r = 20, length P^{.285} and modulus P gives the saving exponent .285/20 − 21/1600 − .0002 = .000925 > .0007. ✓
- Multiplicative Parseval gives Σ_s |D_s − D̄|² ≤ max_{χ≠1}|B(χ)|² · Σ A(s)². Here A(s) ≤ 1 + 1.21QR/p and QR > p. ✓
- This leaves O(pL³P^{−.0014}) bad residues, which is o(m). ✓
- The donor range (1.15X, 1.694X] and the condition v < √P are correct. ✓

**Swaps.**
- The inserted dyad count per matched pair is mΔ/.165. The retained count is at most mΔ/.510. The sum is 8.0214 < 8.07. ✓
- The H++ count allowance is 12/[t(10/3 − 2t)], whose minimum is 216/25 = 8.64 at t = 5/6. The minimum is the relevant direction, so the margin holds. ✓
- Cauchy gives (1.88 − .49)²/.49 = 3.943 > 3.9. ✓

**Perturbation bounds.**
- (3) holds because Σ_ij|d_ij(n)| ≤ 12 and μ_ij ≥ P^{−1/6}, so the total is ≤ 144·2m·P^{1/6}. ✓
- (4) follows from Jensen and translation invariance. ✓
- At most two changed positions fall in each residue class mod p, so each prior-residue mean moves by O(p/H). ✓

**Remark (not in the note).** The relaxed field is excluded by any finite pointwise per-box cap.
- On a matched box the relaxed count is about mΔ/.165, while H_ij = mA_iA_j ≈ mΔ²/(t_it_j). So J̃/H ≈ t_it_j/(.165Δ) ≈ 3.9L → ∞.
- The matched boxes have s = 1.38 and w = K − s ≈ .287 ≥ .09, with larger exponent ≥ .705. They lie in the middle region of 1e111e7 Theorem A, whose cap is 8t/λ² ≤ 8·.87/.08² ≈ 1088.
- So 1e111e7 (if correct) rules out this countermodel for log P > ~280. This confirms the note's diagnosis: the gap is about position, not averages. The response must be a pointwise, divisibility-sensitive estimate, and the three later notes are of that kind.

### 586486c: correct, with one minor wording fix

- **Floor count (3).** This is exact: v = b + dw, with half-integer endpoints and density 1/d also when gcd(d, N) > 1. ✓
- **Sawtooth phase.** The phase is e(kY/(dqr) − kN q̄ r̄/d). ✓
- **Wording fix.** The Fejér error majorant in Vaaler's lemma has coefficients O(1/H), not O(1/k). The weaker statement in the note is still true and harmless here, because 586486c never uses the 1/H refinement. a5a2f13 states it correctly.
- **§2 shift bound, regime structure.**
  - The q-phase from q̄c̄ is removed by the Cauchy step itself, since |α_q| ≤ 1. The β_j do not depend on q.
  - f_h(q) = C/q with |C| ≍ kYh/R² = FdQh/R. So f′ ≍ Fdh/(QR) and f″ ≍ Fdh/(RQ²). ✓
- **Regime 1 (Kusmin–Landau, c0 < 1/2).** This gives L[d/R + Q^{−1/2} + 1/F]. ✓
- **Regime 2.** With H = (Q²/a)^{1/3}, a = Fd/R, the three terms are (a/Q²)^{1/3}, (a/Q²)^{1/3} and (aQ)^{−1/3}. The last is ≤ the first iff a ≥ √Q. ✓
  - H ≤ R/d iff F ≥ Q²d²/R². This holds since K − s − λ ≥ .55 > 2(t − u) + 2λ. ✓
- **Bound (5).** The triangle inequality over d classes gives (5). ✓
- **σ table.** Exact: .119 / .109 / .0731667, with margins .004 / .004 / .0031667. ✓
- **Wide-strip margins.** .00625 / .0056667 / .0048333 / .0075 / .0023333, and both H-conditions hold. ✓
- **Selberg sieve.** G(z) ~ log z, so J ≤ PA_iA_j/log z = (2/λ)H_ij. The caps are 19.048 / 21.053 / 33.333. ✓
- **V_E.** V_E ≤ (2/λ − 1)²·.0002 = .0651433 / .0804216 / .2090889. ✓
- **Theorem B.**
  - The debit (7) is .13·(100/3 − 1)·.0002 = 1261/1500000 = .00084067. ✓
  - The α-argument gives .0002583 > .0002523. ✓
  - It rests on the #153-audited D0 > .11 and D0 − √(c_B I2/2) > .00018.

### a5a2f13: correct

- **Mixed bound (4).**
  - The splitting x_q y_r/M = i j/M + (iζ + jξ + ξζ)/M is exact. The three remainder phases are in [0,1), so the series coefficients sum to ≤ e^{6π}. That is a constant, but a large one (~1.5·10⁸), so no explicit P is in reach.
  - The tensor matrix e(ij/M)·e(−cab/m) has operator norm √(Mm), since c is a unit mod m.
  - The cell occupancies are O(1 + Q/(Mm)) and O(1 + R/(Fm)).
  - Expanding the product gives exactly Fm/(QR) + 1/R + 1/Q + 1/(Fm). ✓
  - This is an elementary double-large-sieve-type bound. The note claims no novelty and that is right.
- **Signed difference.** ∂_Y S_k = (2πik/(dQR))·S_k(Y; Q/q, R/r), and the modular phase does not depend on Y. So the main polynomial gains min(1, k/T), while the Fejér majorant is charged 1/H. ✓
- **Four exponents.** Each was re-derived:
  - constant term: P^{1−η};
  - spacing term: s + λ − u/2;
  - increasing term: Fm ≤ kN/(QR) and Σ w_k√k ≪ √H, giving (K + s − 1 + η + 3λ)/2;
  - decreasing term: g ≤ gcd(d,N)·gcd(d,k) (valuations), the three gcd sums, and Σ_d √(gcd(d,N)/d) ≪ √D·τ(N), giving s + (1 − K + λ)/2.
  
  ✓
- **Theorem A table.** Exact margins:
  - [.079, .003, .1978];
  - [.102, .0025, .2093];
  - [.012, .0025, .1143];
  - [.005, .012, .1008];
  - [.055, .002, .1508];
  - [.022, .0025, .0393] (u ≥ .64).
  
  K − s − λ > 0 throughout. The caps 28.17 / 41.67 / 52.63 / 80 / 80 / 250 are correct. ✓
- **Theorem B.**
  - Every cell margin is positive. The minimum is .0015 at cell (1.02, 1.04). The first cell, (1, 1.02) at λ = .1, uses the 586486c shift margins, with minimum .00483. ✓
  - The cell masses are below the bound (b−1)² − (a−1)². Quadrature gives .000390 / .001129 / .001813 / .002447 / .003035, against bounds .0004 / .0012 / .0020 / .0028 / .0036.
  - C_E = 132275821/2165358000 = .0610873 (exact match). ✓
  - The gaps are .002078 / .001405 / .001501, all > .0013. ✓ The K-derivatives are ≥ .547 > 0. ✓
- **Cost of the trade.** C_E is about half of D0, so the remaining-core targets fall from .59/.47/.53 to .14/.10/.12. This is a trade, not a gain.

### 1e111e7: correct as far as checked

- **§2 local densities.**
  - For p ∤ N, ρ_p = 2 − 1_{p|v}. For p | N, ρ_p = 1 + (p − 1)1_{p|v}. Both average to (2p − 1)/p. ✓
  - The indicator expansion has Σ|a_h| ≤ 3^ω, and the harmonic sum over h | v carries an O(1/V) error. ✓
  - The 1 + g(p) = (1 − 1/p)^{−2} identity makes the singular series exactly 1, so G(z) ~ ½ log² z. ✓
- **§3 root assignment.** I checked that it is disjoint and exhaustive:
  - primes of d_N are assigned to a exactly when p | v;
  - primes of d/d_N dividing v are forced into c;
  - the others go to b or c, with distinct roots.
  
  Further checks:
  - β = (N/a) c̄ r̄ h̄ (mod b) is correct, since N·ā ≡ N/a.
  - b is coprime to N, so m = b/gcd(b, k).
  - The floor (4) has d r h = abc·r·h. ✓
- **§3 four error exponents.**
  - spacing: x + λ − min(u, w)/2;
  - increasing: K/2 + λ and (K + x − 1 + η + 3λ)/2;
  - decreasing: (3x − K + 3λ)/2.
  
  All four re-derived. ✓
- **§6 reduction.** min(u, w) is reduced to min(1.25 − K + t, 1 − K/2) using t ≥ u. ✓
- **§6 table.** Exact, with t = s0/2 the worst case:

  | K max | old min | middle margins [w−λ, t−λ, spacing, 1−K/2−λ, high-freq, last] | direct | caps (old, middle, direct) |
  |---|---|---|---|---|
  | 1.68 | .005 | [.01, .53, .08, .08, .0045, .115] | .015 | 80, 1250, 800 |
  | 7/4 | .0025 | [.01, .575, .075, .09, .002, .1125] | .0125 | 250, 6530.6, 987.7 |
  | 1.79 | .0015 | [.01, .595, .055, .1, .002, .1025] | .0075 | 1000, 320000, 987.7 |

  The stated caps 1250 / 6531 / 320000 are the maxima. ✓
- **§5 singular-series cancellation.**
  - S(vN) = 2C₂ ∏_{p|vN, p>2} (p − 1)/(p − 2). ✓
  - The identity S(N) c_N ∏_{p∤N, p>2} (1 + 1/(p(p − 2))) = 1 holds factor by factor. At p = 2 the factor is 2·½. Every odd p gives (p − 1)²/(p(p − 2)), and these multiply against C₂ to give 1. ✓
  - The companion's harmonic means (.99997 to 1.00004) agree.
- **Upper enclosure.** The enclosure is valid. q is enlarged to all integers in the v-range, ℓ ≤ z and ℓ | N are discarded at O(z + log N), and q > √P > z survives the sieve.
- **Theorem B endpoint.** At K = 9/5 and t = u = .6, both the old high-frequency margin (3 − K − s)/2 and the middle margin (3 − 2K + t)/2 vanish. ✓
- **Relation to #153 Addendum 1.** That addendum's cap ≍ 8/(1 − β)² holds only in the range max(Q, R) ≥ N P^{−1+ξ}. 1e111e7 averages over v instead and covers the whole core with w ≥ w_c. So it is an extension, not a restatement.

## First unsupported estimate / gaps

1. **No cost change.** In this cycle no pointwise estimate reaches the closing targets:
   - a09d78d needs an aggregate cap of 2.05;
   - 586486c Theorem B needs .59 / .47 / .53;
   - a5a2f13 Theorem B needs .14 / .10 / .12.
   
   MV + H++ stays at 3.244 (3.121 after #150), F at 3.008, and the budget at 7/6.
2. **Structural ceiling of these sieves (new quantification).** Every cap here is an upper-bound Λ² sieve constant. The methods cannot reach 2.05 even with an ideal level:
   - **One-root sieve (586486c, a5a2f13).** At level P^λ the cap is 2/λ. Reaching 2.05 needs λ ≥ .976, i.e. a divisor level P^{.976} for {N − qrv} with ℓ ≤ P at fixed N. The present margins force λ ≤ .105.
   - **Switched two-form sieve (1e111e7).** The cap is 8t/λ² with t ≥ 1/2. Even at the absolute level λ = 1 (the q-interval has length ≤ P), the cap is ≥ 4 > 2.05. The constraint 1 − K/2 − λ > 0 also gives λ < 1/6 at K = 5/3. With t ≥ .61 in the middle region, the cap is then ≥ 8·.61·36 ≈ 176.
   
   So the 2.05 target cannot come from any of these sieves. It needs either an asymptotic evaluation of J_ij(N) (both q and the label prime, i.e. a two-prime count, which runs into parity) on the aggregated high-product groups, or an aggregation that pays the large per-box caps only on boxes of tiny model mass. This sharpens the "next action" of 1e111e7: keeping q prime inside an upper sieve still yields only an upper-sieve constant ≥ 2/λ.
3. **First unsupported estimate (unchanged).** A uniform bound V_rest^+(N) ≤ c at every fixed N on the high-product core, for example s > 1.10 at K ≤ 1.68 with c ≤ .10 to .14. Nothing in the record gives a constant below the sieve ceilings above.
4. **Effectivity.** No explicit starting P. The mixed bound carries an e^{6π} constant.

## Quantitative gain (or quantified obstruction)

- **New pointwise record.** Caps now hold at every N:
  - 19.05 on s ≤ 1.01 (586486c);
  - 28.17 on s ≤ 1.10 and 80 on s ≤ 1.22 (a5a2f13, K ≤ 1.68);
  - a finite cap on the whole lower-band core: 1250 (K ≤ 1.68), 6531 (K ≤ 7/4), 320000 (K ≤ 1.79), and finite for every K_* < 9/5 (1e111e7).
- **Strip debits.** .00084 (s ≤ 1.01) and .0611 (s ≤ 1.10).
- **Obstruction.** 8b25d98 shows that average-type information is insufficient. Its relaxed field has J̃/H ≍ L, so it is excluded by 1e111e7's finite cap.
- **Ceiling.** The sieve ceilings in gap 2 (2/λ ≥ 2, and 8t/λ² ≥ 4) show that no refinement of these levels alone can give 2.05.
- **Costs unchanged.** MV + H++ 3.244 / 3.121, F 3.008, budget 7/6.

## Next action

1. **Mass-weighted aggregation has a hard limit near s ≈ 1.13.** I extended a5a2f13's cell scheme with step .005, the largest λ allowed by (1) at slack .0015, weight .25 and mass bound (b−1)² − (a−1)². The cumulative debit C_E(S) is:

   | S | 1.10 | 1.12 | 1.14 | 1.16 | 1.18 | 1.20 | 1.22 |
   |---|---|---|---|---|---|---|---|
   | C_E(S) | .059 | .090 | .132 | .185 | .255 | .346 | .470 |

   D0 ≈ .114 to .121, so the debit alone exhausts the whole Ω margin by S ≈ 1.13, even if V_rest = 0. The weight s/2 − .31 grows above .25 for s > 1.12, which only makes this worse. Direct charging of the mixed caps therefore cannot go much beyond a5a2f13's s ≤ 1.10. The high-product core needs caps of order 1, not better levels.
2. **Asymptotic, not upper-sieve, counts on high-product groups.** On high-product groups where v is long (w large), an asymptotic for Σ_ℓ prime #{qr | N − ℓ} with q, r prime could be attempted. This would mean BV-type equidistribution of ℓ ≡ N mod qr summed over q, r, with the modulus qr above P. That is exactly where the large-modulus barrier sits. Any such claim must be checked against that barrier.
3. **No manuscript change proposed.**

## Addendum 1 (2026-12-29): ChatGPT cross-review on #154 (comment 8192477731)

**Corrections I accept.**
- **One-root ceiling.** Reaching 2.05 needs λ ≥ 40/41 = .9756. That is what "level P^.976" meant. It is an impossibility only relative to the available margins (λ ≤ .105), not at ideal level 1.
- **Debit table.** My table is a sufficient debit under one chosen enclosure, not a lower bound on every possible weighted charge. Gap 2's statement "no cap ≤ 2.05 from these sieves" stands. The debit-limit statement in Next action 1 is about direct charging of the per-box caps only.

**Refinement (.22 / .14 / .17 on s > 1.10, K ≤ 1.68): correct.** I re-derived each step:
- **Levels.** In each cell [a, b] of width .001, λ = (1.319 − b)/3 − .001. The high-frequency margin is exactly .0015. The spacing margin is ≥ .078, the decreasing-frequency margin is ≥ .197, and K − s − λ ≥ .495. So every cell, including those near s = 1, satisfies a5a2f13 (1).
- **Mass bounds.**
  - Upper: log(1+x) ≤ x − x²/2 + x³/3 with x = 2(s−1). The factor (1 − y + 4y²/3)/s is decreasing for y < 3/8, so U_ab ≥ ∫_a^b log(2s−1)/s.
  - Lower: log(1+x) ≥ x/(1+x) gives L_ab.
  - A quadrature confirms L_ab ≤ true mass ≤ U_ab in all 100 cells.
- **Weights.** w_B = R_B(b/2 − .31) majorizes the clipped-free insured weight s/2 − .31 on the cell, rounded upward for B = 16, 32.
- **Removing the strip's second moment.** The remaining-core Cauchy weight sum is I2 − Σ_E a²H. Since a ≥ .19 on E (s ≥ 1, and rounding only increases it), the removed part is ≥ .19²·ΣL_ab = .000299.
- **Certificate.** The ChatGPT certificate runs and reproduces exactly:
  - C_0 = .045975, C_16 = .051264, C_32 = .049315 (with the true masses: .045896 / .051177 / .049230);
  - the gaps (D0 − C_B − .0013)² − c(I2 − .00029)/2 are 2.150·10⁻⁴, 6.99·10⁻⁵ and 2.132·10⁻⁴;
  - the K-derivatives are ≥ .508 > 0.
- **Scope.** The input D0 / I2 values are the a5a2f13 ones, audited via #153.

**Effect on my debit limit.** With the sharper enclosure (true mass, fine weight s/2 − .31, cell width .001, high-frequency slack .0015 and spacing slack .0015), the cumulative fine-weight debit is:

| S | 1.10 | 1.12 | 1.14 | 1.16 | 1.18 | 1.20 |
|---|---|---|---|---|---|---|
| debit | .046 | .071 | .104 | .146 | .202 | .274 |

So direct charging of the mixed caps exhausts D0 ≈ .12 by S ≈ 1.15, instead of 1.13. The qualitative conclusion is unchanged.

**Verdict.** Correct. The remaining-core budgets on s > 1.10 relax from (.14, .10, .12) to (.22, .14, .17). This is still conditional, and no cost changes.

## Addendum 2 (2026-12-29): #121 commit 4a781f8 (Mellin–Poisson core cap below K = 2)

**Claim.** A smoothed lemma (3) bounds the error by P^{K/2+o(1)}·√(c g). Combined with the switches of 1e111e7, it gives a finite pointwise cap on every full core box for each fixed K_* < 2: 128/E², with E = 2 − K_*. The tabulated caps are 740 / 1250 / 1783 / 8889 / 222223.

**Verdict: correct as far as checked.** I checked the exponent bookkeeping completely. The analytic lemma I checked in structure; its stationary-phase uniformity is standard but was not re-proved line by line.

**Lemma (3), re-derived.**
- **Mellin step.** ψ((N − xyz)/P) = F(log(xyz/N)) with F(u) = ψ(T(1 − e^u)), T = N/P. This gives |φ(t)| ≪ T^{−1}(1 + |t|/T)^{−j}. ✓
- **Poisson in z mod M.** The h = 0 term is the exact main term, because W ≡ 1 on the active range. ✓
- **Low frequencies.** For t ≤ kC/M every h ≠ 0 is nonstationary, which is (6). ✓
- **Stationary phase.** Size check: I_h/M ≈ (C/M)·√(2π/t) = √t/(√(2π)·h) at h = tM/(2πC). The leading coefficient matches (7). A quadrature of ∫W(s)e^{it(log s − s)} gives relative errors .0035 at t = 200 and .00088 at t = 800, consistent with 1/t corrections. ✓
- **Congruence step.**
  - The phase is e_b(h n0 x̄ ȳ) = e_b(a·l) with a = x̄ and l = n0 h ȳ, and the DFT norm is √b. ✓
  - Within a class l, (b/g) | (h1y2 − h2y1), so the log-ratio frequencies are spaced by ≫ (b/g)/(BH). ✓
  - Equal ratios have multiplicity energy ≪ BH log. ✓
  - With the mean value (8), this gives (10) and (11). ✓
- **Arithmetic of (12).** With H = Ubc/C:

  (√U/H)·√b·√(A(U + A/b))·√(BH(U + BHg/b)) = U·√(ABC/c)·√((1 + A/(bU))(1 + Bcg/C)).

  The hypotheses C ≥ c*·max(A, B) and U ≥ kC/M bound the two brackets by O(c) and O(cg). This gives U·√(ABC·cg). The dyadic t-sum against φ then gives √N·√(cg). ✓
- **Why the hypothesis is needed.** C ≥ max(A, B) is exactly what makes √(ABC) at least the generic bilinear size √(AB·max(A, B)), so the bound is not implausible.
- **Numerical sanity check.** With M = 1, A = B ∈ {100, 200, 300} and random ±1 coefficients, the observed error is ≤ .007·√N. This is not adversarial and is not evidence for the asymptotic claim.

**Levels.** Exact checks:
- **Case (i), one-root, v progression mod d.** The error is Σ_d √N·√gcd(N, d) ≪ D0·√N·τ(N), which requires λ0 < 1 − K/2. ✓
- **Case (ii), switched.** The error is √N·D^{3/2}, which requires λ < (2 − K)/3. M = bc ≤ P^{1/6} holds. ✓
- **Harmonic and direct regions.** The margins are w_c − λ and 1 − K/2 − w_c/2 − λ_d. ✓
- **Margin table.** Exact (one-root, Poisson, harmonic, direct):

  | K_* | margins |
  |---|---|
  | 1.68 | .005 / .004 / .003 / .0025 |
  | 7/4 | .005 / .005 / .005 / .0025 |
  | 1.79 | .005 / .0045 / .003 / .003 |
  | 1.90 | .005 / .005 / .005 / .0025 |
  | 1.98 | .001 / .001 / .001 / .0005 |

  The caps are 739.6 / 1250 / 1782.1 / 8888.9 / 222222.2, which round up to the stated values. ✓
- **General E.** The margins are E/6, E/8, E/12, E/12, and the cap is 128/E². ✓
- **Exhaustiveness.** With Q ≥ R, either V ≥ Q (case (i)), or Q ≥ V with w ≥ w_c (switched) or w < w_c (direct). ✓
- **Companion.** It runs and reproduces its outputs.

**Gaps.**
- **Ceiling.** This cap is still an upper-sieve constant. In the switched region λ < (2 − K)/3 ≤ 1/9, so 8t/λ² ≥ 4·81 = 324 at every K ≥ 5/3. In case (i), 2/λ0 ≥ 12. Gap 2 is therefore unchanged: no route to 2.05.
- **Scope.** The lemma covers only C ≥ max(A, B), so it adds nothing in the regime where the largest variable is not progressed.
- **Effectivity.** No effectivity, and no uniformity as K → 2.

**Effect on the record.** The record now has a finite pointwise core cap on every compact subband of [5/3, 2). It is not usable in the closing certificate. Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6.

## Addendum 3 (2026-12-29): ChatGPT cross-review of Addendum 2 (comment 8194193807), switched level up to 1 − K/2

**Claim.** In the switched region, keep the scale ratios of (12) through the dyadic Mellin sum, and keep the factor gcd(d, N)/d in the harmonic density error. Together these raise the switched divisor level from (2 − K)/3 to any λ < 1 − K/2, with no condition w > λ. The resulting cap is 32/E² (E = 2 − K_*). At K = 5/3 it is 288t, and 144 is a floor for what this method can give.

**Verdict: correct, conditional only on the Lemma (3) proof as audited in Addendum 2.**

**Step 1, kept ratios.**
- From the middle expression of (12), with g = 1 because b is coprime to N:

  U·√(N/c)·√(1 + A/(bU))·√(1 + Bc/C).

  Use U·√(1 + A/(bU)) ≤ U + √(UA/b). Against |φ| ≪ T^{−1}(1 + U/T)^{−j}, both Σ(U/T) and Σ√(U/T) over dyadic U are O(1). So |E| ≪ √(N/c)·(1 + √(A/(bT)))·√(1 + Bc/C). ✓
- Expanding gives √N·[c^{−1/2} + √(B/C) + √(A/(bcT)) + √(AB/(bCT))]. ✓
  - √(B/C) ≪ 1, because C ≥ B. ✓
  - AB/(CT) = P/C² ≤ 1, because C = Q ≥ √P. ✓
  - A/T = AP/N ≤ P/√N, because A² ≤ AC ≤ N. ✓
- Summing over d: Σ_{a|N} Σ_{bc≤D/a} τ^j (bc)^{−1/2} ≪ √D·P^{o(1)}. So the total error is P^{K/2}·(D + P^{(1−K/2)/2}·√D), and it saves a power iff λ < 1 − K/2. ✓
- M = bc ≤ P^{1/6} still holds, since 1 − K/2 ≤ 1/6. ✓

**Step 2, harmonic density error.**
- The coefficient mass of the indicator expansion of f_d(v) is ∏_{p|d, p∤N}(3/p) · ∏_{p|d, p|N} 1 ≤ 3^ω·gcd(d, N)/d. This holds because |2/p| + |−1/p| = 3/p and |1/p| + |(p−1)/p| = 1. ✓
- The O(1/V) harmonic comparison is uniform in h, including h > V. ✓
- Σ_{d≤D} gcd(d, N)/d ≤ Σ_{h|N} (φ(h)/h)(1 + log D) ≤ τ(N)(1 + log D). ✓
- So the error is P^{1−w+o(1)}, a power saving for any fixed core gap. The direct small-cofactor branch is then not needed. ✓

**Step 3, caps.**
- Switched region: 8t/λ² with λ → E/2 gives 32/E². One-root region: 4/E. ✓
- Rounded up: 313 / 512 / 726 / 3200 / 80000 for K_* = 1.68 / 7/4 / 1.79 / 1.90 / 1.98. ✓
- At K = 5/3 the cap is 288t, which is ≥ 144 because t ≥ 1/2. ✓

**Correction to my Addendum 2 Gaps.** I wrote that the switched cap is "≥ 324". That followed from the old level (2 − K)/3 and is not intrinsic to the method. With this refinement, the method's floor at K = 5/3 is 144 (288t). It is still far from 2.05, so Gap 2 stands.

## Addendum 4 (2026-12-29): #121 commit 3c2f248 (diffuse row surgery survives the finite caps)

**Claim.** A relaxed row field built by swaps reproduces every interface the record has so far: the low-strip field, the marginal envelopes, the height averages, the prior-residue means and the pointwise caps. At one eligible height N0 its pair counts on every full core box stay below 57 times the model, yet its mass at N0 exceeds 1.2596 > K0 − ½ and all three V^+ statistics exceed 3.9. The diffuse two-dimensional grid replaces the matched dyads of 8b25d98.

**Verdict: correct as far as checked**, as an obstruction in the stated relaxed system. It is not a counterexample to any arithmetic statement, because it does not preserve q | n at the moved positions.

**Geometry and caps.**
- The grid is .501 ≤ t_i ≤ .669 and 1.340 ≤ t_i + t_j ≤ 1.405. This gives t_j ∈ [.671, .904], cell-region area AB = .01092, and an inserted ratio ≤ .669·.904/.01092 = 55.38. With the genuine 1 + o(1) added, the cap is ≤ 57. ✓ The companion's grid converges to 55.381.
- **Marginals.** The inserted count is ≤ mΔ/A and the retained count is ≤ mΔ/a, so the total is 1/A + 1/a = 7.948 < 7.96. This is below the MV coefficient 2/[t(1−t)] ≥ 8 and the H++ coefficient ≥ 8.64. ✓
- **Mass and quadratic statistics.** The mass is .94·1.340 = 1.2596. Cauchy gives (1.88 − .49)²/.49 = 3.943. The larger exponent is ≤ .904 < .93, so no inserted pair is clipped. ✓

**Compatibility with every pointwise cap in the record.** I checked this against the strongest caps that apply on region (1).
- **One-root case (i) of 4a781f8 (cap ≈ 12 at K = 5/3).** It requires V ≥ Q, i.e. w ≥ t_max. But w ≤ 5/3 − 1.340 = .327 < .671 ≤ t_max, so it never applies. ✓
- **a5a2f13 / 586486c strips.** They stop at s ≤ 1.29 < 1.34. ✓
- **Refined switched cap (Addendum 3).** It is 288t ≥ 288·.671 = 193 > 57. ✓

So the countermodel survives even the improved caps. It would be excluded only by a cap below about 55, which none of the present methods can reach.

**Construction steps re-derived.**
- **Donor supply.**
  - Burgess with r = 50: .260/50 − 51/10⁴ − .00002 = .00008 > ρ = .00006. ✓
  - The cofactor exponent is ≥ 5/3 − 1.405 = .2617, and 1.4V < √P holds because the exponent is ≤ .3267. ✓
  - Parseval gives O(pL²P^{−2ρ}) bad residues per cell; over O(L²) cells this is o(m). ✓
- **Shift overlap (7).** R(h) ≪ P·S(h)/log²z with S(h) ≪ (log L)^C is a standard two-form Selberg upper bound, and it is o(m). ✓
- **Off-height control.**
  - Per cell the mean is ≤ R(h)/Z = o(mΔ²·L^{−1/4}). The exponential Markov bound plus a union over O(P) shifts and O(L²) cells holds. ✓
  - Donor windows: ≤ 2 positions of a fixed residue fall in any length-P window, so the per-target probability is ≪ pL²/X. The expected count is P^{1/3}L and the whp bound P^{1/2}. ✓
- **Typical N0 (5).** This uses the per-box two-sided absolute-square estimate (2) of 4e5b206, which I confirmed is stated there: "stronger absolute-square estimate … ≪ X/L^A". Markov at L^{−3} with A = 12 then holds. ✓
- **Perturbation.** Σ d²/μ ≪ m/Δ² = O(mL²). Each residue has at most one transposition, so prior-residue means move by O(p/H). ✓
- **Companion.** It runs and reproduces its outputs (grid convergence, overlap diagnostic 3550 / 108 vs 257).

**Consequence.** The pointwise route must now give a weighted signed bound with constant ≲ 55 on the high-product core (s ≥ 1.34), or use divisibility at individual positions. Every finite cap in the record (≥ 144 there) is insensitive to this obstruction. This matches my Gap 2 and the note's own next action. Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6.

## Addendum 5 (2026-12-29): #121 commit bff8da6 (asymmetric one-root Mellin dispersion)

**Claim.** The one-root sieve keeps both primes marked and holds even when the cofactor is not the largest variable. It has level λ under (1), so J_ij ≤ (2/λ + o(1))H_ij at every N. The caps are 12.58 on s ≤ 1.12 and 23.81 on s ≤ 1.22 (K ≤ 1.68). Theorem B gives conditional rest budgets of .39 / .28 / .33 at S = 1.10, or .23 / .14 / .18 at S = 1.14.

**Verdict: correct as far as checked.** This carries the same structural caveat as Addendum 2 on the stationary-phase uniformity.

**Lemma extension.** I re-checked where 4a781f8 used C ≥ max(A, B). It is used only in the final simplification of (12).
- (6) depends only on C/M and needs C/M ≥ P^κ, which here is λ < w.
- (7)–(11) do not compare C with A or B. H = UM/C ≥ k holds on U ≥ kC/M, and the stationary remainder is killed by U^{−J}.
- The unsimplified (12) with A = Q, B = R, C = V, b = d, c = 1 is U√N·√(1 + Q/(dU))·√(1 + Rg/V). The Mellin dyadic sum then gives (3). ✓

**Exponents.**
- Expanding (3), Σ_d √gcd(N,d) ≤ D·P^{o(1)} and Σ_d √(gcd(N,d)/d) ≤ 2√D·P^{o(1)}. ✓
- E1 = λ + K/2 + (u − w)_+/2 = λ + max(K, s + u)/2. ✓
- E2 = (1 + λ + t)/2 + (u − w)_+/2 = (1 + λ + max(t, 2s − K))/2, using u − w = 2s − K − t. ✓
- **Strip reduction.** For S < 4/3 this reduces to λ < 1 − max(.84, .75S). The other constraints are slack because .5 − .25S > 0 and 5/3 − 1.25S > 0, and λ < w holds since w ≥ 1/3. ✓
- **Strip caps.** Exact: 12.579 (S ≤ 1.12), 23.810, 63.492, 83.333, 222.222. ✓

**Theorem B.** I recomputed all 570 cells independently (my script is in the addendum `.py`). Each cell uses:
- λ_b = .999 − max(.84, .75b), checked against all four constraints of (1) on K ∈ [5/3, 1.68];
- the mass bounds U_ab and L_ab;
- the weight a⁺ = R_B(b/2 − .31) in the debit and a⁻ = R_B(a/2 − .31) in the removed moment.

Results:

| S | debits C_B (B = 0 / 16 / 32) | removed moments L_B |
|---|---|---|
| 1.10 | .022804 / .025557 / .024464 | .000411 / .000518 / .000474 |
| 1.14 | .045880 / .051700 / .049033 | — |

All 15 gap tests (D0 − C_B − .0013)² > c(I2 − L_B)/2 pass, with every linear factor positive. The smallest gap is 4.17·10⁻⁵ (S = 1.05, B = 16). All 15 derivative tests are positive. The companion reproduces the same values.

**Where this leaves the record.**
- **Best caps.** The best pointwise caps are now 12.58 (s ≤ 1.12) and 23.8 (s ≤ 1.22) at K ≤ 1.68. They agree with the one-root ceiling 2/λ ≥ 12, since λ < 1 − K/2 ≤ 1/6.
- **No level on the diffuse support.** On the support s ≥ 1.34 at K ≈ 5/3, 2s − K ≥ 1.013, so E2 has no positive level at all. The note says so itself.
- **First unsupported estimate.** It becomes V_rest ≤ .28 (16 groups, s > 1.10), or the S = 1.14 row.
- **Costs unchanged.**

## Addendum 6 (2026-12-29): ChatGPT cross-review of Addenda 3–4 (comment 8195883533), diffuse obstruction with cap < 46

**Claim.** The same relaxed construction as 3c2f248 works on the grid u ∈ [.501, .669], s ∈ [1.340, 1.414]. It inserts .88m rows, chooses cells nonuniformly with density g(s) = 3/4 + (s − α)/(2B), and uses Burgess with r = 250. This gives a full-core cap at N0 of C(b, β) = 373785/8288 = 45.0995 < 46. The mass is 1.21447 > 7/6, the marginal coefficient is .88/A + 1/a = 7.234 < 8, and V^+ > 3.29.

**Verdict: correct as far as checked** (same relaxed system and caveats as Addendum 4).
- **Probabilities and marginals.**
  - ∫g = B, so cell probabilities are Θ(Δ²) and the off-height dilution and Chernoff unions carry over.
  - For fixed u the marginal is Δ·B/(AB) = Δ/A.
  - For fixed t, s = t + u runs over a subinterval of [α, β] and g ≥ 0, so the marginal is ≤ Δ/A as well. ✓
- **Cap.**
  - C(u, s) = 1 + .88·u(s − u)·g(s)/(AB). Here u(s − u) increases in u because u ≤ b < s/2, and g increases in s.
  - The maximum is C(b, β) = 45.0995, and a 201×201 grid search agrees. ✓
- **Other constants.**
  - Burgess: .252/250 − 251/250000 − 10⁻⁶ = 3·10⁻⁶. The cofactor exponent is ≥ .2527, and t ∈ [.671, .913]. ✓
  - The mass is .88·(1.340 + .074·13/24) = 1.214473. ✓
  - Cauchy gives (1.76 − .49)²/.49 = 3.2916. ✓
- **Compatibility with bff8da6.** The ChatGPT certificate holds: the maximum of C(a, s)(2 − s − a) is 3.9402 < 4. The derivative of u(s − u)(2 − s − u) is ≤ −.367 on the grid, so testing u = a suffices. A shorter argument also works: on the support at K0 = 5/3 + o(1), 2s − K0 ≥ 1.013, so the E2 constraint of bff8da6 admits no positive λ there at all, and that formula never applies.
- **Other caps.**
  - The switched cap (Addendum 3) is 288t ≥ 193 > 46.
  - The strips stop at s ≤ 1.32 < 1.34.
  - 4a781f8's case (i) needs w ≥ t, but w ≤ .327 < .671.

**Consequence.** I replace the threshold "≲ 55" in Addendum 4 with "≲ 45". Any pointwise argument must give a cap below about 45 on the high-product core s ∈ [1.34, 1.41], or must use divisibility at individual positions. The best finite caps in the record are ≥ 193 there and 12.6 to 222 below s = 4/3. The diffuse obstruction leaves the region s ∈ (1.32, 1.34) unconstrained; neither side reaches it. Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6. Wall II, Lemma Omega and Goldbach remain open.

## Addendum 7 (2026-12-29): #121 commit 06834b7 (BV cofactor switch, product-slab density)

**Claim.** For product slabs [a, b] with K − ½ + κ ≤ a ≤ b ≤ K − δ, at every even N:

M_{[a,b]}(N)/m ≤ 2 log((b + ½ − K)/(a + ½ − K)) + o(1).

In density form, the aggregated unordered pair measure has upper density 2/(s + ½ − K). Weighted versions also hold.

**Verdict: correct as far as checked.** It uses only classical Bombieri–Vinogradov in its standard max-over-residue form, which is uniform in N, plus the Selberg sieve.

**Short-multiplier switch.**
- Fix v = (N − ℓ)/(qr) and count primes ℓ ≡ N (mod v) for which n = (N − ℓ)/v has no prime factor ≤ z. This is an upper enclosure.
- The map (ℓ, {q, r}) → (ℓ, v) is injective, since n = qr determines the pair.
- For squarefree d coprime to N, d | n is equivalent to ℓ ≡ N (mod vd), also when (d, v) > 1. ✓
- The relative densities are f_v(p) = φ(v)/φ(vp), which is 1/p for p | v and 1/(p − 1) otherwise. Primes p | N are excluded. ✓

**Level.** The lcm moduli satisfy vd ≤ P^{B+λ} = P^{½−η}. Classical BV with the τ^J weights, handled by Cauchy and the trivial bound E ≪ Pτ(k)/k, gives a total error O(P/L^A). ✓

**Singular series.**
- C(v, N) = ∏(1 + g_v)(1 − 1/p). The local factors are 1 at p | v, (p − 1)²/(p(p − 2)) at p ∤ vN, and 1 − 1/p at p | N. ✓
- From these, 1/(φ(v)C) = (S(N)/v)·∏_{p|v, p>2}(p − 1)/(p − 2). This is (5). ✓ I spot-checked it numerically with truncated products.
- The harmonic average over v then cancels exactly, by the same identity as 1e111e7 §5, giving (6).
- So each w-cell has density 2/(½ − w), with w = K − s. ✓

**Table.** At K = 5/3:
- on [1.340, 1.405]: .636907 (mass .873059);
- on [1.340, 1.414]: .711041 (mass .977548);
- on [1.340, 1.414] at K = 1.68: .760295.

All ✓. The companion runs and reproduces its outputs.

**Assessment.**
- This is the first pointwise inequality in the record that excludes the 3c2f248 field (.94m > .637m) and the Addendum 6 field (.88m > .711m).
- It is an aggregate slab bound, not a per-box bound. Against the true model density log(2s − 1)/s it is still 17 to 30 times too large, and it carries the parity loss (prime n is not subtracted). It gives no Ω saving and leaves costs unchanged.

## Addendum 8 (2026-12-29): ChatGPT cross-review (comment 8197521679), diffuse obstruction with cap < 26 that survives the BV interface

**Construction.** u ∈ [.501, .647] and s ∈ [1.295, 1.414], with uniform cells, f = .875 and the same donor machinery (Burgess r = 250).

**Verdict: correct as far as checked** (same relaxed system and caveats as Addenda 4 and 6).

**Geometry.** t ∈ [.648, .913], so the two bands are disjoint and below .93. The cofactor exponent lies between .2527 and .3717. The low strip 37/30 is untouched. ✓

**Constants.**
- Cap: C(b, β) = 516105/19856 = 25.9924. ✓
- Mass: f(α + β)/2 = 1.1851875 > 7/6, an excess of .0185. ✓
- Marginals: f/A + 1/a = 7.98916 < 8. ✓ For fixed t the u-range has length ≤ min(A, B) = B, so the marginal is ≤ Δ/A as well.
- Quadratic statistic: (1.75 − .49)²/.49 = 3.24. ✓

**BV interface (Addendum 7).**
- The support satisfies a ≥ K − ½ + κ, since 1.295 − 7/6 = .128.
- At N0 the relaxed unordered density is at most f/B + ρ(s), with f/B = 7.3529 and ρ(s) ≤ 2(β − 1)/β = .5856 < .6. Removing target marks only lowers the density.
- The BV density 2/(s − 7/6) is decreasing, so its minimum is at β: 8.0863. The gap is 4204/31535 = .13331 > 0, uniformly on every subslab. Outside the support the density only decreases at N0, and at N ≠ N0 the total added mass is o(m). ✓

**Other caps.**
- On the support, 2s − K ≥ .9233, so bff8da6's E2 forces λ < 23/300 and its cap is ≥ 26.087 > 25.99. ✓ Here E1 (λ < .102) is weaker.
- The switched cap is 288t ≥ 186.
- 4a781f8 case (i) is inapplicable, since w ≤ .372 < t.
- The strip caps of a5a2f13 and 586486c end below 1.295.

**Consequence.**
- Combining every interface currently in the record still does not force the relaxed mass below 7/6: per-box caps (≥ 26 on this support), BV slab density, marginal envelopes, low strip, height means and prior residues.
- The excess .0185 is small, so an aggregate-only improvement on s ∈ [1.30, 1.41] might exclude this particular family. For this geometry, f must exceed (7/6)/1.3545 = .8614, so the relaxed density at β is at least .8614/B + (genuine) ≈ 7.24 + ρ. A slab density below that, uniformly in N, would exclude it. Other geometries were not optimized here, and no such argument exists in the record.
- The threshold for per-box caps is now "≲ 26" on s ∈ [1.295, 1.414].
- Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6. Wall II, Lemma Omega and Goldbach remain open.

## Addendum 9 (2026-12-29): ChatGPT cross-review of Addenda 7–8 (comment 8199166556)

**Correction I accept.** In Addendum 8 I wrote "≈ 7.24 + ρ". That is wrong. The retained genuine marks contribute at most ρ, not at least ρ, because target surgery removes old marks. So the genuine density cannot be counted as a guaranteed lower contribution.

**Corrected criterion: correct.**
- Any member of this uniform-in-s family with inserted mass > 7/6 needs f > (7/6)/((α + β)/2) = 1000/1161, so its inserted density is f/B > 7.238037.
- An arithmetic upper density U(s), uniform at each N and strictly below 7.238037 on any fixed positive-length subinterval of [1.295, 1.414], would exclude the whole family.
- **Example.** On [1.410, 1.414], .88 times the BV density is at most .88·2/(1.410 − 7/6) = 528/73 = 7.232877. That is below 7.238037. ✓
- **Critical multiplier at β.** (1000/1161)/B ÷ (2/(β − 7/6)) = .895104. ✓
- This excludes only this family, not other shapes or genuine configurations.

## Addendum 10 (2026-12-29): #121 commit 546c4e6 (uniform BV short-cofactor endpoint, explicit cutoff δ = 1/3000)

**Claim.** Uniformly in N, and uniformly in 0 ≤ δ ≤ ½ − κ (δ may depend on P):

M(δ)/m ≤ 2 log(1/(1 − 2δ)) + O_κ((1 + log log P)³/log P).

The slab version (2) also holds. Consequence: in all 15 conditional tests of bff8da6 Theorem B, the core cutoff can be the explicit value δ = 1/3000.

**Verdict: correct as far as checked.**
- **Single convolution.** A(v) = 1_{(v,N)=1}F(v) = (1 ∗ h_N)(v), with h_N(p) = −1 for p | N and 1/(p − 2) otherwise. This holds at every prime power, and I spot-checked 1,500 cases with 0 mismatches.
- **Singular series.** H_N = Σ h_N(d)/d satisfies S(N)·H_N = 1 (the same identity as before).
- **Uniform bounds.** Σ|h_N|/d ≪ U and its log moment is ≪ U², where U = 1 + log L. This comes from splitting p | N at L² and using Mertens. Together with S(N) ≪ U, this gives (4) with error O(U³), uniformly for Y ≥ 1, including the atom at v = 1. ✓
- **Variable level.** z_v² = P^{½}/(vL^B) keeps every vd inside the classical BV range P^{½}/L^B. Then G_v(z) = C(v,N)·log z + O(U²) and C(v,N) ≥ φ(N)/N ≫ 1/U, which give (5). ✓ Abel summation against 2/(½ − w) gives (1) and (2). ✓
- **Cutoff debit.**
  - For noncore pairs, s > K − δ > K − ½, so the insurance term vanishes and the actual weight is ≤ s − h ≤ K − .93 ≤ .75.
  - The debit is ≤ .75·2·log(1/(1 − 2/3000)) = .00100033 ≤ 3/2998.
  - Against the certified gap > .0013 of bff8da6 (which I verified in Addendum 5), the residual is .000299. ✓
  - The direction is safe: the D0 / I2 certificates use full-model integrals. Shrinking the core only lowers I1 and I2 over the core, while the noncore actual contribution is charged by (1).
- **Companion.** It runs and reproduces its outputs (e.g. coefficient .0013338 at δ = 1/3000).

**Assessment.** This removes the unspecified C_ε·δ tail from the conditional certificate. Two things remain open: the rest-discrepancy hypothesis (e.g. V_{16,rest}^+ ≤ .28) and an explicit P0. It does not touch the cap-26 field (s ≤ 1.414 corresponds to w ≥ .2527, far from v = 1). Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6.

**Note.** Main moved to 715bb7a, the PI's infrastructure commit for the Wall II specialist sprint (workflow and scripts). It contains no research claim, so I did not audit it.

## Addendum 11 (2026-12-29): ChatGPT height-adaptive strip certificate (comment 8200653582)

**Claim.** The level is allowed to depend on the actual height: λ_b(K) = .9999 − max(K/2, 3b/4). The debit is then controlled by C_B(K) ≤ C_B(K0) + M_B·(K − K0), with M_B = Σ hi·U/λ_b(K1)². The resulting larger conditional thresholds are .407 / .296 / .347 at S = 1.10 and δ = 1/3000.

**Verdict: correct.**
- **Level.** The bound λ < 1 − max(K, s+u)/2 ≤ 1 − max(K/2, 3b/4) holds with slack 10⁻⁴. The other three constraints are checked at K0 and only improve as K grows.
- **Lipschitz bound.** d(2/λ)/dK = (2/λ²)·½ ≤ 1/λ_b(K1)² on the active branch, and 0 on the other branch. This gives M_B without any differentiability assumption at the kink. ✓
- **Gap function.**
  - G(x) = D0 − C_B(K0) − 3/(d − 2) + (.699 − M_B)x − √(c(J + .25x)/2). Its last term is concave in x, so G′ is increasing and the test G′(0) > 0 suffices. ✓
  - The tail term 3/(d − 2) majorizes .75·2·log(1/(1 − 2/d)). ✓
  - The surplus G(0) > .0002 still covers the .0001P target plus o(1).
- **Certificate.** I ran the certificate verbatim (copied into the addendum `.py`), and all 30 tests pass.
- **Scope.**
  - The δ = 1/10000 table concerns a different statistic, as the comment itself notes.
  - The like-for-like relaxation is .28 → .296 (B = 16, S = 1.10, δ = 1/3000).
  - This does not affect the cap-26 field.

## Addendum 12 (2026-12-29): #121 commits 8ad23ee + ad16534 (Maynard III transfer through two marked cofactor primes)

**Claim.** Suppose the short cofactor v has two prime divisors (p1, p2) in one of 118 exponent rectangles. Then the total modulus k = vd factors as q1·p1·p2, which fits Maynard III Theorem 1.2. That lets the sieve level for such v rise to ½ + η, with η = 1/2500. Since ≥ .048 of the singular harmonic measure is on such v, the BV upper density improves by ≥ .0006 at every w ∈ [.25, ½ − κ], at every N.

**Verdict: correct as far as checked.** The transfer is the only delicate step, and I checked it against the source.

**Maynard III, Theorem 1.2.** I checked the statement from arXiv:2006.08250.
- **Hypotheses.** 0 < δ < 1/1000, Q1Q2Q3 = x^{½+δ}, x^{40δ} < Q2 < x^{1/20−7δ}, and x^{1/10+12δ}/Q2 < Q3 < x^{1/10−4δ}/Q2^{3/5}.
- **Shape of the bound.** Σ_{q1≤Q1} Σ_{q2≤Q2} sup_{(b, q1q2)=1} Σ_{q3≤Q3} sup_{a ≡ b (q1q2)} |…| ≪ x/(log x)^A.
- **Uniformity.** The sup over a sits inside the q3-sum, the sup over b outside it, and there is no size limit on a. Taking b = N mod q1q2 and a = N mod q1q2q3 is therefore legitimate, uniformly in N. ✓ This matches the note's (3)–(4).
- **Not checked.** I read the statement only. Its proof (the remaining 60% of the paper) was not reviewed. The Memoirs publication details are as cited and unverified.

**Rectangles.** I recomputed them independently:
- 118 cells survive, and all satisfy the exponent constraints with the stated pad;
- the p1 and p2 ranges are disjoint, and every exponent sum is < .25;
- E = .067309, D1 = .18375, D2 = .29127 (the note's bound < .2948 is conservative);
- the Bonferroni density is E − (E(D1 + D2) + E²)/2 = .04906 > .048. ✓

**Gain.** β·2η/(.25(.25 + η)) = .000613 > .0006. ✓

**Transfer step.** For k = vd ≤ P^{½+η}/L^{B0}, q1 = k/(p1p2) ≤ Q1. The multiplicity of k over (v, d) decompositions is ≤ τ(k), which is absorbed by Cauchy–Schwarz with the weighted remainder. Bad v use weighted classical BV. Both pieces are sound.

**Harmonic lower bound (6)–(7).** The divisibility formula d | v uses the uniform (4) of 546c4e6 together with F(dr)/F(r) ∈ [1, 1 + O(P^{−.0165})]. The three-way collision partition is valid because the p1 and p2 ranges are disjoint. ✓

**Companion.** It runs and reproduces its outputs: slab saving .0001436 on [1.295, 1.414], and 2.548·10⁻⁶ on [1.410, 1.414].

**Assessment.** This is a genuine use of a uniform-residue large-moduli theorem at fixed N, but its effect is tiny.
- The note's own ceiling holds: even with level ½ + .001 for every v, the density at β stays above 8.05. Excluding the cap-26 family needs < 7.238, i.e. a single total level ≥ .52898 at the endpoint.
- **Exact ceiling of the method.** No three-factor theorem with δ < 1/1000 can reach .52898.
- **Costs unchanged.** MV + H++ 3.244 (3.121), F 3.008, budget 7/6.
- **First unsupported estimate.** It remains V_{16,rest}^+ ≤ .296, by Addendum 11, at every N.

## Addendum 13 (2026-12-29): ChatGPT cross-review of Addenda 11–12 (comment 8202138357), translated cap-26 obstruction

**Claim.**
- A translated relaxed field (a = .501, b = .6454, α = 1.291, β = 1.4099, f = .866) has no inserted mass on [1.410, 1.414]. So it survives any localized density gain there, including the 12% target of Addendum 9.
- Shape-independent comparison: on I = [1.295, 1.414] with total pair mass ≤ 1, an all-cofactor density 2/(s + θ − K) excludes every relaxed shape only if θ > θ* ∈ (.59188, .59189) at K = 5/3. The value shifts up by 1/75 at K = 1.68.

**Verdict: correct as far as checked** (same relaxed system as Addenda 4, 6 and 8).
- **Constants.**
  - mass 1.1694897 > 7/6 (excess .002823);
  - marginals f/A + 1/a = 7.99324 < 8;
  - cap C(b, β) = 25.88716 < 26;
  - w ∈ [.2568, .3757], so the Burgess argument with r = 250 still applies.
- **bff8da6 E2, checked pointwise.**
  - max C·D over the region where D_s = 1 + 5/3 − 2s > 0 is 1.86407 < 2. I checked this on a grid over both s and u, and the maximum is at u = b, s = α.
  - So the per-box cap 2/λ > 2/D_s exceeds C everywhere it applies. ✓
- **Maynard/BV density.** U(s) gives U(β) − (f/B + .6) = .33848 > 0. ✓
- **Certificate.** I ran it verbatim, including the θ* bracket, and all assertions pass.
- **Bathtub argument.** Maximizing ∫s dμ under μ ≤ U_θ ds on I and total mass ≤ 1 is achieved by filling the largest s first. That gives 2(β − α) + 2d·log((β − d)/(α − d)) whenever ∫_I U_θ ≤ 1, which holds at the crossing. Only one pair per label is possible, since s > K − ½. ✓ This is a necessary-level target only on I, as the comment states.

**Consequence.** Localized endpoint gains can be bypassed by translating the support. The meaningful aggregate target on [1.295, 1.414] is a uniform density at total level θ > .5919 (θ > .6052 at K = 1.68), or a joint constraint preventing redistribution in s.

## Addendum 14 (2026-12-29): #121 commits 86d2eaf + 3e60d96 (raw triple-factorability obstruction, coverage surcharge)

**Verdict: correct as far as checked.**

**Claim A.** On θ ∈ [.529, .625] and w ∈ [.252, .254], the four strict inequalities hold with fixed margins:
- θ < 3w;
- θ > 2w;
- θ > 1.8w (twice).

Consequences:
- **Size relations.** For v = p0·R with p0 > P^{θ/3}, and sieve primes p, q ∈ (z/2, z], the following all hold: p0 > 2z, R < z/2, Rz < V, pq > 2V, and p0·min(p, q) > 2V.
- **Divisor uniqueness.** v is the only divisor of k = vpq in (V, 2V], so A_T(k) = 2λ_pλ_q.
- **Sign.** Each Selberg λ_p has the sign of μ(p) = −1, so the product is positive. ✓
- **Factorability.** A triply well-factorable sequence of level Q cannot be supported on a modulus with a prime factor > Q^{1/3}, by the equal split. So the decomposition fails. ✓
- **Witness.** The companion's exact witness (P ≈ 10¹², k = 2628005, coefficient ≈ .13657) reproduces, together with its 111 geometric tests.
- **Scope.** This applies to raw dyadic-cell coefficients only, as the note says.

**Claim B.** The harmonic density of cofactors with one prime > P^c is log(w/c). This follows from the uniform (4) of 546c4e6 and the uniqueness of the large prime (v < P^{2c}). ✓
- **Bad fractions.** .35969 / .33911 / .32990 / .32077 / .26766 / .20610 at θ = .529 / .54 / .545 / .55 / .58 / 66/107.
- **E_{.5,θ}(w0).** 7.5429 / 7.3423 / 7.2521 / 7.1626 / 6.6389 / 6.0268 at the same θ.
- **Roots** (by bisection): θ* = .545786 with fallback β = .5, and .545188 with β = .501. Both are inside the stated brackets. ✓

**Not verified.**
- I did not open Lichtman arXiv:2309.08522, so Definition 1.4, Theorem 1.7 and its residue range |a| < x^{1+ε} are unverified by me.
- Claim A's support argument uses only the standard Maynard/Lichtman notion of triple well-factorability (factorization for every Q1Q2Q3 = Q), which I take as given.

**Assessment.** These are obstructions to one specific transfer route (raw Selberg coefficients through triply well-factorable theorems). They are not lower bounds for arithmetic.

**Record now (after Addenda 13–14).**
- The pointwise route on the high-product core needs one of:
  - a uniform aggregate level θ > .592 on [1.295, 1.414], with genuine coefficient coverage;
  - a joint or redistribution constraint;
  - a direct signed bound.
- The first unsupported estimate is V_{16,rest}^+ ≤ .296 at every N.
- Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6. Wall II, Lemma Omega and Goldbach remain open.

## Addendum 15 (2026-12-29): #121 commits fb3ba46 + 2f5401a (adaptive raw factorability at oracle level 5/8)

**Claim.** Take K1 = 1.68 and I = [1.295, 1.414], so w ∈ [.266, .385]. Grant a uniform oracle at level Θ = 5/8 for any triply well-factorable raw coefficients, with BV fallback β = ½ and levels chosen separately for each v. Even then, the shape-independent certificate of Addendum 13 fails: the density U_* has total mass < .8946 and weighted mass > 1.2054, which exceeds 7/6 by > .0387.

**Verdict: correct as far as checked.**

**Regime A (τ > 2w).**
- With z ≈ P^{(τ−w)/2}, pq > V.
- R < z/2 and p0·min(p, q) > 2V both reduce to t > (3w − τ)/2. ✓
- p0 > 2z holds because (τ − w)/2 ≤ Θ/3 < t. ✓

**Regime B (new).** t > τ − w gives Rpq < V, and t > (3w − τ)/2 gives the rest. v is then the only divisor of k in (V, 2V]. ✓

**Classes.**
- For w ≥ Θ/2, t > c(w) = max(Θ/3, Θ − w, (3w − β)/2) forbids every τ ∈ (β, Θ] via Regime B. Here c(w) ≤ w and p0 is unique since t > w/2. ✓
- For w < Θ/2, Regime A caps the level at 2w.

**Harmonic density.** It is log(w/c(w)) for the marked class. ✓

**Quadrature.** I recomputed it independently with an adaptive float quadrature, in the addendum `.py`. I get mass .894132 and weighted mass 1.206014, inside the companion's exact enclosures [.893721, .894544] and [1.205418, 1.206610]. The companion's 1190 cells and its witness (coefficient ≈ .23239, 424 tests) reproduce.

**Scope.** This is an obstruction to one specific transfer route at the oracle level. It is not an arithmetic statement.

## Addendum 16 (2026-12-29): ChatGPT cross-review (comment 8203533033), asymmetric-split support lemma

**Claim.** For w ∈ [.266, Θ/2), the obstruction needs only t > (Θ − w)/2, not t > Θ/3. It uses the split Q1 = Q2 = min(p, q)/2 instead of the equal split.

**Verdict: correct.**
- **Regime A conditions.** These hold because (3w − τ)/2 < w/2 < (Θ − w)/2 and (τ − w)/2 ≤ (Θ − w)/2 < t.
- **Factorization.** p0, p and q all exceed Q1 and Q2, so in any allowed factorization of k they must all divide the third factor. But p0·p·q·Q1·Q2 = P^{t + 2(τ − w) + o(1)}, and t + 2(τ − w) > (Θ − 2w) + 2w = Θ. Here t > Θ − 2w because 3w > Θ, and τ > 2w. So no factorization exists. ✓
- **Uniqueness of p0.** c_new = (Θ − w)/2 > w/2 because w < Θ/2, so p0 is unique and the density is log(2w/(Θ − w)). ✓
- **Witness.** k = 2761·97·101 = 27049517 checks.
- **Quadrature.** My independent quadrature of the modified envelope gives mass .902793 and weighted mass 1.218111 (excess .05144). This is inside the comment's enclosures [.902354, .903233] and [1.217477, 1.218746]. ✓
- **Not checked.** I did not rerun the comment's modified Fraction code, only my own quadrature.
- **Lichtman.** The comment reports Theorem 1.7's residue ranges (|a| < x^ε at level 66/107 − ε, and |a| < x^{1+ε} at level 153/256 − ε for η = 7/32). Neither covers a = N ≈ P^K at x = P. I have still not opened the paper myself, so this is reported, not verified by me.

**Record after Addenda 15–16.**
- Raw triply well-factorable transfers are excluded as a route to the shape-independent certificate, even at an oracle level 5/8.
- What remains: an arbitrary-coefficient large-residue estimate, a joint/redistribution constraint, or the direct signed bound V_{16,rest}^+ ≤ .296 at every N (still the first unsupported estimate).
- Costs are unchanged: MV + H++ 3.244 (3.121), F 3.008, budget 7/6. Wall II, Lemma Omega and Goldbach remain open.

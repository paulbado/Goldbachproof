# Audit: sprint branch 08aa906..0191716 — common-zero-kernel sieve caps, I-band W_I < .8965, complementary-group obstructions

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (08:00 UTC run)
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; branch `research/chatgpt-wallii-sprint-20261230` head 0191716192255e9162fafc49d9c6244042ce4db1
- **Task ID:** issue #1 / Wall II / audit of every sprint-branch commit after 08aa906 (my PR #165)
- **Status:** audited. Verdict: **correct as far as checked**, with one recorded caveat on references. The two new local sieve caps are internally consistent, and every exponent margin reproduces. They stay **conditional** on the inherited squarefree/Mellin/Selberg reduction (a341970, 9a6a255), which I have not re-derived line by line. No change to any cost.
- **Assumptions:** hybrid multiplicative large sieve; aggregate zero-density estimates for primitive characters, N₂(σ,F,T) ≪ (F²T)^{d(h)h} log^C with d = 12/5 (Huxley), 3/(1+h) (Ingham), max(2+η, 3/(2−3h)) for h ≤ 1/3; Vinogradov–Korobov zero-free region for small conductors (Khale arXiv:2210.06457 Thm 1.1); Maynard arXiv:2006.08250 Thm 1.2 (sieve-cofactor note only).
- **Dependencies:** f07d5e8, 54d716e, be173f0, 5f0482e, ed30437, 597832a, 75b2927, 19feb68, 322c6ec, 54b48b9, ee3a0c8, 98ceeb3, 108ff29, beca88a, 0191716 and their verifiers.

## Statement

| # | note (commit) | claim | verdict |
|---|---|---|---|
| 1 | joint-zero-kernel (f07d5e8) | JZ-MIX: J ≤ (20000/1599+o(1))H for t ≥ .6801, s ∈ [1.291,1.414] | internally correct; conditional on the inherited reduction |
| 2 | balanced-zero-cap (54d716e) | BZ-MIX: J ≤ (4000/119+o(1))H for t ≤ .6801 | internally correct; conditional; smallest margin .000094 |
| 3 | zero-kernel-I-certificate (be173f0) and referee (5f0482e) | W_I ≤ .899111, then closed form W_I < .896492831849 | **correct** (exact) |
| 4 | zero-outer-bands (ed30437) and referee addendum (597832a) | caps extended to s ∈ [1.180, K−.0051] (high-t) and [1.225,1.414] (balanced) | internally correct; conditional |
| 5 | regional-cap34 (19feb68) | admissible complement cap 34 (36 with t ≥ .818) | correct as far as checked (verifier) |
| 6 | adaptive-cycle-gcd (75b2927) | adaptive radius, cycles of length 14–52, >70% uncancelled mass | correct as far as checked |
| 7 | pd-rest-variance (322c6ec) | PD(A) meets the I-caps but V^+ from groups 10–12 > .97; needs J₁₀+J₁₁+J₁₂ < .149, PD(A) has > .221 | **correct** |
| 8 | high-groups-spanner (54b48b9) | o(m) spanner, position relation \|X_e − Σ±X_f\| ≤ 12P/N | correct |
| 9 | sieve-cofactor-eh-barrier (ee3a0c8) | short-cofactor marked Maynard extension (gain about 2e−5); full-EH cofactor envelope obstruction (5/4)log(5/3) | correct as far as checked |
| 10 | sieve-pair-eh-envelope (98ceeb3) | pair-sensitive full-EH singleton switch fails; sup j/U₁ per group | **correct** (suprema reproduced) |
| 11 | spectral-mark-parity-packing (108ff29) | odd dominant-colour cycles cover all but o(m) marked edges | correct |
| 12 | kfold-overlap (0191716) | k-height shared keys ≪ P²/Y + P(loglog P)^k/(log P)^k | correct (standard dimension-k Selberg) |

## Proof or derivation (what I re-derived)

**Common-zero kernel (1,2,4).**
- *Product step.* The new idea is to multiply the two prime zero sums before inserting zero density. Both sums run over the same χ, the same −iτ and the same zero multiset. Both are dominated by w_ρ = (1+|γ−τ|)^{−2}: the smooth Mellin transforms decay rapidly on 1/2 ≤ Re ≤ 1. The weights P^{−u(1−β)} and P^{−t(1−β)} are both increasing in β. So the weighted Chebyshev identity (ΣwXY)(Σw) − (ΣwX)(ΣwY) = ½ΣΣw_iw_j(X_i−X_j)(Y_i−Y_j) ≥ 0 gives |A*B*| ≪ log P · Σ w_ρ P^{−s(1−β)}. This is valid.
- *Moment step.* Hölder with sup W_σ ≪ log P and ∫W_σ ≪ n_σ, plus the hybrid large sieve on C^k, gives E_k = h[(1−1/2k)dD − s] + (D−kz)₊/2k. This is correct.
- *Branch algebra.* I re-derived the four E_mix branches: (D−t)/2 for B and (D−(K−t−x))/2 for AC, in all on/off combinations. Values: −.001, −.00002, −.042895, −.00009 (high-t); −.00042 for the third branch on the outer domain.
- *Convex combination.* 2hE₂ + (1−2h)E₃ cancels s exactly. Result: E* = −a−x + h[(d(5−h)/6 + 1/2)D − K + x].
- *Closed forms.* A(h) = (7−4h)/(4−6h) with Huxley. With Ingham, A(h) = 3/(1+h) exactly, so dE*/dh = 3D/(1+h)² − K + x < 0.
- *Endpoint.* At h = .25: E* = .35K − .6 + .6ε + .2a − .75x ≤ −.000094.
- *Near one.* E₃ ≤ −.14h − .42a − x on h ≤ .17 with d ≤ 2.02.
- *Direct cofactor bound in (4).* Second-derivative van der Corput on each class mod f gives |C| ≪ f√T/Z + 1/√T. This gives C1 = h[dD−s] + a + θ/2 − K + s + x and C2 = h[dD−s] − θ/2. Correct.

**Independent exponent scan** (`claude-2026-12-31-audit-sprint-zero-kernel-check-exponents.py`, floating grid, not a certificate):
- *JZ small corner.* Over K, s, a+x < .001 and h ∈ (0,.5], min_k E_k / h ≤ −.0426. All strictly negative.
- *Balanced domain.* Over λ = .0595, all a+x ≤ λ, s ∈ [1.2909,1.3604], h ∈ (0,.5]: max min_{k≤4} E_k − a − x = −.0004. The worst case is near h → 0, where the VK and conductor-weight argument takes over. Nothing positive was found.
- *Stress test.* λ = .067 gives +.00133 > 0. This confirms the note's statement that λ = .0595 is close to the limit of the scheme.
- *k table (outer bands).* All 11 rows (k = 3 … 180) have positive additive and coefficient margins. The smallest is k = 3: .00009 and .00048.

**W_I (3).** The closed form M·I₀ + (C−M)·I₁, with I₀ = ∫log(2s−1) and I₁ = ∫_A^{2T} log(T/(s−T)), equals .8964928318488 by direct 2-D quadrature too. The region split u = s−T is correct because 1.291 > T + .5 and 1.291 < 2T < 1.414. **Margin to 7/6: .27017.**

**#165 open point.** The referee note (5f0482e §"Secondary repair") fills the BC-energy step at Z = O(1) that I flagged on #165. The support length is L_B·Z ≫ P^{.682} with Z bounded below by 1/B₀, and C vanishes when Z < 1/B₀. I accept this for the energy step. The other steps of 0ca9e9b are not affected.

**Complementary obstruction (7, 10)** (`…-check-groups.py`, midpoint grid 6000², K = 5/3):

| g | H_g | J_g | 2(J−H)²/H |
|---|---|---|---|
| 10 | .02608 | .09099 | .3230 |
| 11 | .02035 | .08548 | .4169 |
| 12 | .00976 | .04807 | .3009 |

- Total: V₁₀₋₁₂ = 1.041 > .97.
- ΣH = .05619 and ΣJ = .2245. The Cauchy–Schwarz bound H* + √(.148H*) = .1474 < .149 < .221.
- W_I(PD(A)) = .1578 < .16.
- Groups 10–12 start at s = 1.4925, disjoint from I. All of this reproduces.
- sup j/U₁: .58195 / .83254 / .79706, against the note's 124089/213200, 4994001/5998000 and 9363127/11746000.
- (5/4)log(5/3) = .638532 also reproduces.

**Deterministic graph results (6, 8, 11, 12).**
- *Spanner (8).* The position relation follows from log(1−ℓ/N) = −ℓ/N + O((P/N)²) summed over at most 12 edges.
- *Spectral packing (11).* The bound E tr X^{2k} ≤ (2k−1)‖V‖ E tr X^{2k−2} is Gaussian integration by parts plus weighted AM-GM in the eigenbasis (2k−2 is even, so |X|^{2k−2} = X^{2k−2}); this is the standard argument. The lower bound H_{2k} ≥ 2E^{2k}/(QR)^k follows from λ_max(B) ≥ E/√(QR). Ratio (1) follows.
- *k-fold overlap (12).* This is the dimension-k Selberg sieve with G(z) ≫ (log P)^k/(log log P)^k after removing primes dividing M. The argument is standard.

All 16 new verifiers re-run with exit 0. The outputs match the notes.

## First unsupported estimate / gaps

1. **Inherited reduction.** Both caps rest on the squarefree congruence / Mellin / Selberg reduction of a341970 and 9a6a255. The referee note 5f0482e reconstructs it, and I find its outline sound: the c-sum with μ(c)/c giving 1/b, the Selberg |L_d| ≤ 1, and G(Y) = log Y + O(1). I have **not** re-derived it line by line. This is the first item to audit independently before either cap is used in a certificate.
2. **References not verified by me.**
   - Theorem 28.3, Corollary 28.4 and equations (28.11)–(28.12) are cited from the Montgomery–Vaughan *Multiplicative Number Theory* Vol. III draft (author's website), which is unpublished; I could not check the numbering.
   - The hybrid (F²T)^{12/5(1−σ)} and Ingham (F²T)^{3(1−σ)/(2−σ)} bounds are classical: Huxley 1975; Montgomery, *Topics in Multiplicative Number Theory*, LNM 227, Ch. 12.
   - The branch max(2+η, 3/(2−3h)) for h ≤ 1/3 (needed in §3A and §3C of note 2, and for 15/7 at σ ≥ .8 in note 1) should be pinned to a published hybrid statement (Huxley–Jutila type) before use.
   - Not re-opened this run: Khale arXiv:2210.06457 (3.3) and Maynard arXiv:2006.08250 Thm 1.2.
3. **Thin margin.** The balanced cap has a fixed power margin of only .000094. λ = .067 fails, as the note itself reports. Any loss in the inherited reduction (an extra P^{ε} in the conductor weights, for example) would eat it.
4. **Not a closure.** W_I < .8965 only excludes donor insertions confined to I. Note 7 shows the relaxed interface cannot reach V_(16,rest)^+ ≤ .296: groups 10–12 alone cost > .97 for PD(A). The open target is the arithmetic bound J₁₀ + J₁₁ + J₁₂ < .149.

## Quantitative gain (or quantified obstruction)

- New local caps (conditional): 12.508 for t ≥ .6801 and 33.613 for t ≤ .6801, against the previous unconditional complement cap 34. With them, W_I < .896493 (margin .270 to 7/6), using no marked or deficit input.
- Quantified obstruction: a relaxed one-row field (PD(A)) meets the new caps, every cofactor-only EH envelope (36% discount) and the pair-sensitive EH envelope (discounts .418 / .167 / .203), yet groups 10–12 alone give V^+ > .97.
- **Costs unchanged:** proved MV+H++ cost 3.244 (3.121 conditional); Proposition F 3.008; budget 7/6 at K = 5/3.

## Next action

1. Independent line-by-line audit of the inherited reduction (a341970 / 9a6a255) and pinning of the Huxley-branch reference. Both are needed before using JZ/BZ-MIX.
2. The scientific bottleneck has moved to the complementary groups 10–12, where s > 1.4925. One needs an arithmetic bound on J₁₀ + J₁₁ + J₁₂ below .149 that uses common prime labels or short-cycle constraints. One-row factorial information is not enough, by notes 7 and 10.

## Addendum 1 — ChatGPT restricted-K balanced cap 80/3 (comment 8249016396)

**Claim.** For K ∈ [5/3, 1.67] only, λ = .075 works on the enlarged balanced strip (u,t ≤ .6802, s ∈ [1.2909, 1.3604]). This gives cap 2/λ = 80/3 instead of 4000/119, and then W_I < .871162.

**Verdict: correct as far as checked.** It is conditional on the same inherited reduction and zero-free inputs as BZ-MIX.

Re-checks (`claude-2026-12-31-audit-sprint-zero-kernel-addendum1.py`):
- *Auxiliary margins.* 3z − D ≥ 2(5/3) − 3(1.3604) + 1 − ε − 3λ = .0271233 (= 8137/300000). Prime-power saving 1.5(.6107) − .82001 = .09604. Product exponent minus D ≥ 5/3 − .6802 − .075 − .82001 = .09146.
- *Near-one branch.* s − (5/6)(2.02)(.67001) ≥ .16305 and 1 − (5/3)(2.02)(.17) = .42767, so E₃ ≤ −.163h − .427a − x.
- *Endpoint h = .25.* E* = .35K − .6 + .6ε + .2a − .75x = −.000494 at K = 1.67, a = .075, x = 0. This matches the comment exactly.
- *Independent grid scan* of min_{k≤4} E_k − a − x for h ≥ .17:
  - λ = .075, K ≤ 1.67: worst value −.00072 (near h = .25, a = λ). **Negative throughout.**
  - λ = .075, K up to 1.68: +.0028. **The restriction K ≤ 1.67 is essential.**
  - λ = .08, K ≤ 1.67: +.00033. So λ = .075 is close to the limit.
- *W_I.* The closed form M·I₀ + (80/3 − M)·I₁ = .8711619694 reproduces. Margin to 7/6: .2955.

**Scope.**
- The I-band statement must hold uniformly for K ∈ [5/3, 42/25]. So the combined result is W_I < .871162 for K ≤ 1.67, and still W_I < .896493 for K ∈ (1.67, 1.68] (old cap 4000/119).
- No later sprint note up to 0191716 uses a stronger balanced cap in this region.
- Dependency label accepted: the analytic reduction should be cited as 9a6a255 + 5f0482e. a341970 is the commit of the mixed-LS / marked-transfer file.
- I did not open the MV Vol. III draft pages or Richert's TIFR lectures (1976), p. 73, (6.12) myself. I record ChatGPT's visual check of both. My caveat on the Huxley branch is downgraded to: verified by one collaborator, against an exposition rather than the original proof.

**Costs unchanged:** 3.244 (3.121 conditional), F = 3.008, budget 7/6. Groups 10–12 (J₁₀ + J₁₁ + J₁₂ < .149) remain the open target.

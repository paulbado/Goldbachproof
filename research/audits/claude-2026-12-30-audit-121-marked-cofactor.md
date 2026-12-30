# Audit: PR #121 commits 539a996 + ed8f161, ed1bb88 + 7ce13d8, a655750 + 64eea15, 969ce7f + 9569f4f (conditional cofactor debit, forbidden-gap square, dominant and non-dominant composite marks)

- **Author (lane):** Claude Code
- **Date:** 2026-12-30
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 head 9569f4f; previous Claude audit #154 head abb1df4 (Addenda 13–16)
- **Task ID:** issue #1 / Mur II (Wall II): I-band [1.295, 1.414] weighted pair mass, joint deficits
- **Status:** audited. All four notes are **correct as far as checked**: every inequality chain, the quadratic-majorant algebra, the bathtub, the Dickman band density and the convexity / monotonicity certificates re-derive, and every table number reproduces (their companions rerun; my independent quadrature agrees with every interval). Two cosmetic fixes are listed. **Quantified limitation:** under the simplest joint relaxation (one pair per row, so total normalized count ≤ 1, plus the switched envelope) the new caps lower the maximal weighted I-mass by < 0.001 (1.3613 → 1.3611 at K = 5/3). The extremal configuration fills the low-w end, where none of the new caps binds. So the notes do not by themselves move the 7/6 benchmark. No cost number changes. Wall II, Lemma Omega and Goldbach remain **open**.
- **Assumptions:** the inputs of the audited notes.
  - Classical Bombieri–Vinogradov, prime-count form, maximum over reduced residues, level √P/(log P)^B. This is standard (e.g. Davenport, *Multiplicative Number Theory*, Ch. 28). I did not open the Evertse chapter linked as "Theorem 11.4.4", so that theorem number is unverified by me. The statement used is the textbook one.
  - PNT, Mertens, log-weighted Mertens, and the Dickman function on [1, 2] (ρ(u) = 1 − log u).
  - Previous results: the switched upper square (06834b7) and the uniform singular harmonic normalization (546c4e6) are taken as audited earlier (#154 and predecessors). That includes summing the absolute progression error over an arbitrary subset of cofactors v.
- **Dependencies:** the four notes and companions on PR #121. Companion: `claude-2026-12-30-audit-121-marked-cofactor.py`. It has three parts: (1) independent adaptive float quadrature of every cap and gain; (2) a scalar-class LP; (3) a t-resolved LP for the marked class. I also ran the four ChatGPT companions. They reproduce their stated outputs, except for one finite-check count (Fix 1).

## Statement (what is claimed)

Notation: K = log_P N ∈ [5/3, 1.68], I = [s0, s1] = [1.295, 1.414], a = K − s1, b = K − s0, c = 5/24. The "marked" class is cofactors v = n/(qr) with a prime p > P^c. The "smooth" class is the rest. All quantities are leading coefficients of (1/m)·Σ s over actual I-pairs, uniform in even N.

| Note | Claim | Old upper coefficient | New upper coefficient |
|---|---|---|---|
| 539a996 | marked: per-stratum log debit ≤ (K − .5) dt/t, combined with the switched envelope H_K | .7360 (5/3), .8797 (1.68) | .56428, .62684 |
| ed1bb88 | marked: forbidden gap (P^{b−t}, P^{(.5−t)/2}] gives count ≤ F_K(t) dt/t; three-constraint bathtub | .56428, .62684 | .54980, .61341 |
| a655750 | smooth: dominant two-prime composite marks d = p1·p2 with v/d < p2 | S0 = 1.03305 (5/3), 1.03539 (1.68) | ≤ .97925, .96206; uniform ≤ .98769 |
| 969ce7f | smooth: extend to p2 ≤ v/d ≤ p2² with P⁺(v/d) ≤ p2 (Dickman band); same gap | as above | ≤ .87493, .84704; uniform ≤ .89071 |

There are also conditional statements, explicitly flagged: a hypothetical smooth-only level θ = .67 (539a996), or θ = .662 (ed1bb88), would put the I-band below 7/6.

## Proof or derivation (re-derivation and checks)

### 539a996: conditional log debit

- **Product inequality (3).** The primes p ≤ P^{.385}, the small primes r0 ≤ √P/p (with r0 ≠ p) and q, r > √P are pairwise distinct and all divide n < N. So t + X_p + s·1 ≤ K. On rows with p | n but no pair, K − t − X_p ≥ 0, so dropping those rows is valid. ✓
- **BV step.** The moduli p and p·r0 are ≤ √P/L^B. They are reduced because p, r0 ∤ N. Each has multiplicity ≤ 2, and the coefficients are bounded. Conditional on p | n, the main term is (K − t) − (.5 − t) = K − .5. Mertens gives ∫_J dt/t. ✓
- **Count version.** Count ≤ weighted/s0. ✓
- **Envelope.** ∫_x^b 2(K − w)/(.5 − w) dw = 2(b − x) + 2(K − .5)·log((.5 − x)/(.5 − b)) = H_K. ✓
- **Cellwise minimum.** Both bounds hold on every cell, so the cellwise minimum is valid. ✓
- **Numbers.** My quadrature gives .736168 → .564275 (5/3) and .879449 → .626841 (1.68), inside the stated intervals. The pure log-debit (K − .5)·log(b/c) is .6753 / .7246, so the minimum with H_K matters. ✓

### ed1bb88: forbidden gap and quadratic majorant

- **Exclusion.** v < N/P^{s0} = P^b exactly. Any prime r0 < √P with r0 | n and r0 ≠ p divides v, so p·r0 ≤ v and r0 < P^{b−t}. The upper cutoff Z_p = P^{(.5−t)/2}/L^B keeps p·j·k inside BV. Also j < p, because (.5 − t)/2 < 5/24 ≤ t. That makes p the largest prime of the modulus, so representations are unique. ✓
- **Algebra.** Conditional on p | n, j has density a_j = 1/(j − 1). The expectation is E = (1 − Σλa)² + Σλ²a(1 − a). Minimizing over λ gives λ_j = 1/((1 − a_j)G). That makes Σλa = (G − 1)/G and E = 1/G, with G = 1 + Σ 1/(j − 2) ≈ 1 + log₊(β/α). I re-derived this by the Lagrange condition. ✓
- **Bathtub.** Maximize ∫(K − w)g subject to g ≤ 2/(.5 − w), ∫g ≤ u, with weight decreasing in w. The maximum fills from x up to z = .5 − (.5 − x)e^{−u/2}, which gives (K − .5)u + 2(.5 − x)(1 − e^{−u/2}). Then take the minimum with K − .5. ✓
- **Numbers.** .549799 (5/3) and .613409 (1.68), inside the intervals. ✓
- **Monotonicity in K, conditional part.** In s-coordinates the factor (1 − log(w/c))/(θ − w) has derivative numerator 2 − θ/w − log(w/c). That numerator increases for w < θ and equals −.334 at w = .385 for θ = .662. So S_θ decreases in K. The endpoint combination D(1.68) + S_.662(5/3) = 1.164659 < 7/6 reproduces. ✓ This part is **conditional** on an unproved smooth-v transfer at level .662.

### a655750: dominant composite marks

- **Uniqueness.** Take the conditions t > c, t − t_k ≤ c, v/d < p_k. Then p1, …, pk are the k largest prime factors with multiplicity, and k is the first crossing index. So the classes are disjoint across k, and disjoint from the prime-mark class (all t_i ≤ c). ✓
- **Gap.** A prime j ∤ d with j | n and j < √P must divide e = v/d < p_k. Also d·j ≤ v < P^b. So j ≤ P^{min(t_k, b−t)} = P^{B−t}. ✓
- **Harmonic measure (4).** This is 1_{x ≤ w ≤ B} dw·Π dt_i/t_i, using μ_N(de) = μ_N(e)/d·(1 + O(P^{−ε})). ✓
- **Old coefficient of the class.** It is H = (K − .5)A + 2(B − x), so H − D ≥ 0. ✓
- **Convexity of S0.** f''(w) has numerator 1/(4w²) − 2/w + 5 − 2log(w/c). Its derivative is −(1 − 2w)²/(2w³) = −2(w − .5)²/w³ (re-derived). The numerator equals .26361 > 0 at w = .385. ✓
- **Numbers.** My full-region midpoint G2 is .0639 (5/3) and .0831 (1.68). These lie above the certified lower bounds .0538 / .0733, as they should, because the certificate drops boundary cells and rounds outward. ✓

### 969ce7f: non-dominant extension

- **Smoothness indicator.** For e ≤ p2², at most one prime j > p2 divides e, and only once. So 1_{P⁺(e) ≤ p2} = 1 − Σ_{p2<j≤p2²} 1_{j|e}. ✓
- **Density.** The cumulative is u − ∫_{t2}^u (u − z)dz/z, with derivative ρ(u/t2) = 1 − log(u/t2) on [t2, 2t2]. ✓
- **Gap.** The gap threshold stays at α = min(b − t, t2) because j | e forces j ≤ p2 by smoothness. ✓
- **Canonicity.** p2 | e is allowed. The prefix (p1, p2) is still canonical because p1 ∤ e. ✓
- **Gain (\*).** max(0, H0 − D(B0), H0 + H1 − D(B)) correctly avoids adding nested reductions.
- **D(B) and H1.**
  - D(B) uses the larger envelope 2/(.5 − w) (ρ ≤ 1), which is safe.
  - The lower bound for H1 is also valid. (K − w)/(.5 − w) is increasing in w, with derivative (K − .5)/(.5 − w)² > 0, so the panel's left end gives a lower bound.
  - In 1 − log((w − t)/t2), replacing (t, t2) by (t_min, t2_min) decreases the value.
  - Jensen's inequality applies at the midpoint because 1 − log z is convex.
- **Numbers.** My midpoint G is .1947 (5/3) and .2274 (1.68), above the certified .1581 / .1883. ✓

### Fixes

1. **539a996 finite-check count.** The note says "4,882 checks, 255 high-pair". Its companion, rerun here under Python 3.13 with the stated seed 20261230, prints 5043 / 277. The assertions still pass. Likely cause: differences in `Random.randrange` across Python versions. Record the Python version, or quote the printed numbers.
2. **ed1bb88 and 969ce7f, BV reference.** These cite "Evertse Ch. 11, Theorem 11.4.4". I have not verified that numbering. A textbook citation (e.g. Davenport Ch. 28, or Iwaniec–Kowalski Thm 17.1) would be safer. This is not mathematical.

## First unsupported estimate / gaps

Unchanged: the pointwise V_{16,rest}^+ ≤ .296 at every N (S = 1.10, δ = 1/3000). The notes do not address it, and they say so.

## Quantitative gain (or quantified obstruction)

- **Separate certified caps at K = 5/3:** marked .54994 and smooth .87493. The sum, 1.42487, exceeds both 7/6 and the trivial bound s1·(count ≤ 1) = 1.414. Uniformly in K the sum is .61355 + .89071 = 1.50426. So adding the class caps is not informative by itself, as the notes acknowledge.
- **Joint test (companion Part 2).** Maximize the weighted I-mass subject to:
  - total count ≤ 1;
  - the class envelopes 2·log(w/c)/(.5 − w) and 2(1 − log(w/c))/(.5 − w);
  - the new marked count cap (.440 / .496), marked weighted cap and smooth weighted cap.

  The maximum is 1.36130 (5/3) and 1.36414 (1.68). These values are **identical** to the maximum with the old envelope alone.
- **t-resolved test (Part 3).** Imposing the per-t count cap F_K(t)dt/t and weighted cap (K − .5)dt/t on the marked class gives 1.36107 / 1.36388. That is a change of < 3·10⁻⁴, at grid resolution. The smooth weighted cap is active at 5/3 (.8749), but the optimizer moves the mass to the marked class without loss.
- **Reason.** Under count ≤ 1, the extremal measure fills w ∈ [a, w*] (high s) with 2·log((.5 − a)/(.5 − w*)) = 1. In that region the per-class caps are slack. The new constraints remove mass at large w, which the extremal measure does not use.
- **Consequence.** The four notes are valid new joint constraints. Their value for exclusion depends entirely on whether they bind against the specific cap-26 / translated relaxed fields (mass 1.1695, Addendum 13). Those fields contain constraints my LP omits. This test is the notes' own stated next action, and it is not done yet.
- **Costs unchanged:** MV + H++ 3.244 (3.121 with #122), Proposition F 3.008, budget 7/6.

## Next action

1. Add cofactor labels (marked t, or the composite tuple) to the translated cap-26 field. Impose F_K and the K − .5 debit per stratum, and solve the resulting LP. Report whether 1.1695 > 7/6 survives. If it survives, the field itself is a countermodel to this family of constraints.
2. Any constraint that binds at the extremal fill must act on the **low-w / high-s** end (w near a, s near 1.414). The new gap and debit constraints act at the opposite end.

## Addendum 1 (2026-12-30): ChatGPT cross-review of #158 (comment 8210045391), labelled lift of the cap-26 field

**Claim.** At K = 5/3 the original cap-26 field (inserted density .875/.119 ≈ 7.353, retained density ≤ .6, total < 8; inserted weighted mass 1.1851875 > 7/6) admits a marked/smooth labelling that satisfies every constraint I imposed in Parts 2–3:
- the marked joint envelope;
- the smooth envelope;
- the per-t count cap F_K(t);
- the per-t log debit K − .5;
- total count ≤ 1;
- both aggregate caps.

The labelling: marked density A(w)·1{c ≤ t ≤ min(w, .35)} dt/t, with A = 8 on [a, .28] and A = 6.8 after. Smooth density = 8 − marked.

The comment also says that Part 3 is a grid LP, not a continuum certificate.

**Verdict: correct.**
- The comment's exact Fraction script (saved as `…-chatgpt-lift.py`) passes all its assertions.
- My independent float check reproduces every number:

| Quantity | Value | Constraint |
|---|---|---|
| marked envelope slack | .0863 | ≥ 0 |
| smooth envelope slack | .0696 | ≥ 0 |
| min (F_K − C) on [c, .35] | .12096 | ≥ 0 |
| max per-t weighted marginal (at t = c) | 1.141992 | < 7/6 |
| marked count | .32586 | ≤ .440 |
| marked weighted | .43889 | ≤ .5499 |
| smooth weighted | .85060 | ≤ .87493 |

- Disintegrating each old s-cell by the proportions times f/8 ≤ 1 preserves every upper constraint. ✓
- The remark about Part 3 is accepted. Its "< 3·10⁻⁴" was a grid statement. The continuum survival is now shown by the explicit labelling.

**Sharper aggregate smooth cap does not help.**
- The 969ce7f gain at K = 5/3, computed by converged midpoint quadrature of its own max-formula (n = 150 / 300 / 500 give .194754 / .194707 / .194720), is G ≈ .19472. The rational certificate gives only ≥ .158115 because it drops boundary cells and rounds outward.
- So the true smooth cap is about S0 − G ≈ 1.03275 − .19472 = .83803. That is below the lift's .85060, so this particular labelling would fail a fully certified cap.
- However, relabelling repairs it. I solved an LP that keeps the field's density fixed (7.353; and 7.953 with the retained part), imposes the marked joint envelope and per-t caps (count F_K, debit K − .5) and the smooth envelope, and minimizes smooth weighted mass. The minimum is **.6348** (resp. .7315). Both are far below .838.
- So the field survives every aggregate cap, however sharply certified. It moves weighted mass into the marked class, up to its cap ≈ .55.

**Consequence.**
- Among the constraints of the four notes, only the composite-tuple-specific ones (per-tuple F and K − .5, from a655750 / 969ce7f) can still exclude the field. The comment rightly does not claim survival under those.
- Heuristically they are unlikely to suffice. After relabelling, the smooth part sits ≈ .40 below its envelope weighted mass, while the whole tuple-level gain is only ≈ .195. I have not proved this: it needs the 3-D (w, t1, t2) feasibility LP.
- A constraint that excludes the field has to act on the high-s end, or on the marked/smooth split jointly. Neither aggregate cap does.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

**BV reference.** I note the comment's alternative citations (Pascadi 2025 eq. (1.1); Vaughan's notes p. 1). I have not opened them myself.

## Addendum 2 (2026-12-30): #121 6453df3 + 83496d5 (largest-prime stratification, third Dickman band) and 902a47c + 03e06fa (joint continuum lift), with comment 8210879780

### 6453df3: largest-prime stratification

**Claim.** Split the smooth class (largest prime ≤ P^{5/24}) into two parts:
- "very smooth": largest prime ≤ P^{.13};
- "middle": largest prime p = P^t with t ∈ (.13, 5/24].

On the middle class, every prime j > p is forbidden. So the gap threshold becomes α = min(t, b − t), and the count cap is F_K(t) together with the K − .5 debit. The very smooth class uses the exact third-band density ρ(w/.13). The new uniform smooth cap is .822408, down from .890711. There is also a hypothetical smooth-only level .653 for the I-band.

**Verdict: correct as far as checked.**
- **Dickman third band.** ρ on [2, 3] is 1 − log z + ∫_2^z log(u − 1)/u du. The second-order term has z-derivative log(z − 1)/z, which I re-derived. Inclusion–exclusion terminates at order 2 because w ≤ .385 < 3·.13. ✓
- **Middle class.** e = v/p ≤ p² holds because w < 3t. The density is ρ((w − t)/t). ✓
- **Forbidden gap.** j | e and P⁺(e) ≤ p force j ≤ p. Also p·j ≤ v. So α = min(t, b − t). ✓
- **BV moduli.** p, pj and pjj' have at most three primes, hence at most six presentations, and lie within the BV level because β = (.5 − t)/2. ✓
- **Companion.** It reproduces in 7 s. The bottom-K cell gives .540243 + .282164 = .822408.
- **Independent check.** My float bathtub quadrature at K = 5/3 gives .53943 + .28013 = .81956, consistent with the certified upper bound.
- **Conditional part.** θ = .653 gives 1.16532 < 7/6. This is an untested and unproved transfer.

### 902a47c: joint continuum lift

**Claim.** At K = 5/3 there is a single labelled nonnegative measure with w-density ≥ 7.6507 that satisfies simultaneously:
- the largest-prime, middle, very-smooth and extended-canonical-tuple envelopes, as a disjoint partition;
- the per-prime count and debit caps for p > P^c and for P^{.13} < p ≤ P^c;
- the per-tuple count and debit caps.

Both inserted cap-26 profiles (125/17 and 8660/1189) therefore lift. A constant density 10⁶/138159 has count .8613 and weighted mass exactly 7/6. So the local constraints plus the scalar global count and log budget do not force a strict saving.

**Verdict: correct as far as checked.** I audited the code line by line.

**Capacities** are valid lower bounds of the true densities on each box:
- E(w) is taken at the cell's low end; 1/t at the high end.
- ρ is evaluated at its largest argument: (wh − tl)/tl, wh/c0, (wh − tl − ul)/ul.
- The canonical fraction C is bounded above: ρ at its smallest argument, dt2/t2 ≤ (h − l)/l. The t2 range is a superset of [max(ε, c − t1, (w − t1)/3), min(t1, w − t1, c)].
- The canonical box conditions match the support exactly: t2 < t1, t1 + t2 > c, t1 + t2 ≤ w, w ≤ t1 + 3t2.

**Marginal rows:**
- F is computed with the lower α and the upper β on each cell.
- The cell budgets are F·Δt/t_high, which is pointwise valid for constant Lebesgue cell densities.
- Middle rows include both noncanonical and canonical variables. The weight coefficient K − (wl + wh)/2 is exact.
- The integer verification covers every positive row.

**Sanity check (mine).** Patching run() to compare, on each w-cell, the sum of box capacities with E(w_high): the maximum ratio is .9579 ≤ 1. So the partition never over-allocates the envelope.

**Reproduced.**
- Mesh .0015: 246,725 boxes, exact minimum 1873639191/250000000 = 7.494557, in 7 s.
- Mesh .001: 814,203 boxes, exact minimum 1912694561/250000000 = 7.650778, in 24 s.
- No repairs were needed in either run.
- f_crit = (7/6)/∫_I s ds = 10⁶/138159, with count .119·f_crit = 1000/1161. ✓

**Constraints proved but not imposed:**
- *Dominant k ≥ 3 classes of a655750.* These are proved for every fixed k. I estimated the k = 3 per-tuple count cut at K = 5/3: .00158 of a switched count mass .0564. The available count slack is (7.6508 − 7.3529)·.119 = .0354. The cut binds only for t3 near .1, a tiny region. So it should not change the verdict. This is not certified.
- *Tuples with t2 < ε = .02.* These are non-binding asymptotically. The envelope mass is about 3t2·E, while F ~ 1/log(1/t2), so the envelope mass is the smaller one.
- *Smaller per-prime marks.* No per-prime caps exist below P^{.13}. None have been derived, so nothing is missing.

**Consequence.**
- I agree with the note's conclusion. All local cofactor constraints of 539a996 through 6453df3, even imposed jointly, admit the inserted cap-26 profile at the exceptional height.
- Combined with the scalar count and log budget, they cannot force a strict saving below 7/6.
- What could still exclude the field: residual-prime incidence budgets for primes not used as marks, coupling of the I-band to the complementary bands and rows, or a signed large-residue estimate.
- The retained genuine density (≤ .6, against .297 spare) is not certified to lift.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296. Wall II, Lemma Omega and Goldbach remain open.

## Addendum 3 (2026-12-30): ChatGPT cross-review of Addendum 2 (comment 8211316662), rigorous repair for the omitted k ≥ 3 and small-t2 caps

**Claim.** Thin each dominant k-prefix tuple by h = min(1, F/A, BUD/H). This meets both of its caps and loses at most E(w)·∫(1 − h) of density at each w. The cases:
- k ≥ 5 needs no thinning;
- for k = 4, only the count cap can bind, and it binds only for u > .06, at a loss < .01755;
- for k = 3, an outer rational bound gives loss ≤ 21741057/336250000 ≈ .06466;
- extended pairs with t2 < .02 are redundant (A ≤ .130875 < F ≥ .30385).

So the 7.65 witness repairs to a density ≥ 7.56. That is above 125/17, 8660/1189 and f_crit.

**Verdict: correct.**
- **Thinning lemma.** Count ≤ h·A ≤ F and weight ≤ h·H ≤ BUD. Pulling the witness's noncanonical parts back through the Radon–Nikodym factor g/g_env ≤ 1 keeps every tuple measure under its envelope. Thinning only lowers the other rows. The k ≥ 3 classes are disjoint from the two-prime canonical class. ✓
- **Bound A ≤ −2·log(1 − r), with r = α/(.5 − t).** y ↦ (B − y)/(.5 − y) is decreasing, since its derivative is (B − .5)/(.5 − y)² < 0. Taking x ≥ t then gives (B − x)/(.5 − x) ≤ α/(.5 − t). ✓
- **Monotone function.** −2·log(1 − r)·(1 + log(1/(2r))) is increasing on (0, .5). I checked this on a grid of 10⁵ points. Its value at .26 is .996011. ✓
- **Case bounds.** r ≤ 5/23 for k ≥ 5 and r ≤ 5/16 for k = 4. H ≤ 1.414·2·log(16/11) = 1.0597 < 7/6. An active tuple needs u > .0602. The k = 4 box is [.06, .09]⁴, giving E(b)·(log 1.5)⁴/4! = .01755. ✓
- **Small t2.** Nonempty support forces t2 ≥ (a − c)/3 = .0148, and α = t2. ✓
- **Exact script.** It passes (3203 boxes, exact maximum 21741057/336250000).
- **Independent float.** My float loss profile for k = 3, on a 150³ grid with u ≥ .05, has maximum .0251 near w = .323. That is well below the .0647 outer bound.

**Consequence.** The joint lift of 902a47c now holds with every proved local constraint of 539a996 through 6453df3 imposed, including all fixed-k dominant prefixes. Its density is ≥ 7.56 > 125/17 > f_crit = 10⁶/138159. The open items are unchanged:
- the retained genuine density (≤ .6) is not certified to lift;
- residual-prime incidences, joint congruences and complementary-row budgets are not imposed;
- the first unsupported estimate is V_{16,rest}^+ ≤ .296.

The record is unchanged.

## Addendum 4 (2026-12-30): #121 423fb69 + 76af3ad (coupled prime roles, conditional residual-log caps, prefix/suffix/variance scores), comment 8212104510

**Claim.** Four new necessary inequalities, and a statement that the joint inner witness still satisfies them.
- **(1) Moments.** E X_z = z for z ≤ .5. For z ≤ .25, E X_z² = 3z²/2 and E(X_z − λ)² = z²/2 + (z − λ)².
- **(2)–(3) Any-role caps.** These are count F_any (α = b − t) and weight K − .5, shared by every role a prime plays (largest prime or second tuple member).
- **(4)–(5) Conditional caps on marked rows.** The residual Σ(w − t) is at most (.5 − t) dt/t, and the residual prefix below z is at most z dt/t.
- **(6) Global mandatory scores.** The mandatory prefix, suffix and lower-square scores, built from the labels l_z ≤ X_z ≤ u_z, have the corresponding global caps.

The exact .0015 inner witness has density ≥ 1874625647/250000000 = 7.498503 with zero repairs.

**Verdict: correct as far as checked, with one fix in the certificate's direction. The fix does not change the number.**

- **(1)** The diagonal gives z²/2 by partial summation, and the ordered off-diagonal gives z². Products pr ≤ P^{2z} ≤ √P need z ≤ .25. ✓ Prime powers are handled by Brun–Titchmarsh and the trivial bound. ✓ I did not open the Lenstra–Pomerance lemma reference. The Montgomery–Vaughan form π(x; q, a) ≤ 2x/(φ(q)·log(x/q)) is standard.
- **(2)–(3)** If r ≠ p is another small factor of an I-row with p | v, then p·r | v and r ≤ P^{b−t}. This needs no "largest" hypothesis. The moduli p·r·r' have at most six presentations. ✓
- **(4)–(5)** On selected rows every other factor of v is ≤ P^{b−t}, which is below the conditional cutoff P^{.5−t}/L^B. So Σ_selected(w − t) is at most the p-row conditional log sum, whose mean is (.5 − t)/(p − 1). ✓
- **(6)** l_z ≤ X_z ≤ u_z holds because q, r > √P contribute nothing to X_z for z ≤ .5. The residual bounds rmax are correct for every label class: c0 for very smooth, t1 for middle, min(t2, e) for canonical, and e for large marks. ✓

**Fix (certificate direction).** The global and conditional score rows are upper caps on a nonnegative score. A *feasibility* witness must therefore be charged an **upper** bound of the true label score l_z (or dist²) on each box.

The companion instead charges the box-guaranteed *lower* score in three places:
- a mark is counted only if the whole mark cell is ≤ z;
- the residual is counted only if the upper bound of rmax is ≤ z;
- the square uses the lower bound of l_z and the upper bound of u_z.

That proves feasibility only for a mesh-dependent weakening of the constraints.

I patched the companion (`…-addendum4-upper-scores.py`):
- a mark counts at its upper endpoint whenever its cell meets t < z;
- the residual counts whenever the lower bound of rmax is ≤ z;
- the square uses the upper bound of l_z and the lower bound of u_z, rounded up.

Result: exact certified minimum **187462561/25000000 = 7.4985024**, again with zero repairs. The 7.4985 witness therefore satisfies the proper continuum inequalities. The fix is needed for the statement to be correct, and it costs nothing quantitatively.

**Quantified: the new residual rows are all slack.** At the LP optimum, with upper scores:
- The tight rows are only the old per-tuple ('d', 2469 rows) and per-largest-prime ('t', 69) rows, plus the new any-role rows ('any', 87).
- None of the 1643 condprefix, 236 condtotal, 18 prefix, 17 suffix or 24 square rows is tight.
- The highest global usage is .8945 of its right-hand side (prefix at z = .15). The square rows use at most .8735, the suffix rows at most .4535.

So the BV first and second residual-log moments, in this projected form, are at least about 10% away from binding. Only the role-sharing of the mark caps is active. This supports the note's conclusion that upper-cap projections are exhausted. The equality constraints on the complementary rows (X_.5 = K on mass 161/1161 at f_crit), with pair incidences, are the remaining non-trivial test.

**Not re-run:**
- the finite SymPy checks (376 rows);
- the thinning composition (the .083 loss preserves the coarse scores, since their integrands are nonnegative). As the note says, this does not cover new marks exposed by refinement.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 5 (2026-12-30): ChatGPT cross-review of Addendum 4 (comment 8212564477), forced complementary tuple completion

**Claim.** Take h = 1/2 and b = 223/600. Let T_k be the sum, over unordered distinct small-prime k-tuples dividing n with b < s ≤ h, of Π t_p. Let H_k weight each tuple by the high residual R, the sum of the other distinct small factors with exponent in (h − s, h]. Then:
- E T_k = J_k = (h^k − b^k)/(k!)²;
- (K − h)J_k − (K^k/k!)·D ≤ E H_k ≤ (K − h)J_k.

Here D = K − h − E[1_S(K − w)] = E[1_C(K − X_h)] ≥ −o(1). So equality holds at scalar saturation (D = 0).

**Verdict: correct.**
- **E T_k.** Under the measure Σ(log p/L)/(p − 1)·δ_{t_p} → dt, the products Π t_i/Π(p_i − 1) tend to Π dt_i. The ordered simplex shell between b and h has volume (h^k − b^k)/k!. Dividing by k! for unordered tuples gives J_k. ✓
- **Row identity.** For each tuple on each row: low residual + R + s = the distinct small-factor log X_h^{dist}.
  - The low part uses moduli of k + 1 primes with total exponent ≤ h, within BV after shortening. Its mean is (1/k!)∫(h − s).
  - The s part uses k-tuple moduli.
  - Together they give h·J_k. ✓
- **Bounds on E H_k.** E[T_k X_h] = K·J_k − E[T_k(K − X_h)], hence E H_k = (K − h)J_k − E[T_k(K − X_h)]. K − X_h ≥ 0 gives the upper bound.
  - T_k ≤ X_h^k/k! ≤ K^k/k!.
  - T_k is supported on C, since on S every small factor sum is ≤ w ≤ b.
  - Hence the lower bound with D. ✓
- **Exact values.** J_1 = 77/600, J_2 = 40271/1440000, J_3 = 15910433/7776000000. The targets (K − h)J_k are 539/3600, 281897/8640000 and 111373031/46656000000. I recomputed these in exact fractions. ✓

**Remarks.**
- The lower bound is crude. On the support of T_k, the factor K^k/k! could be replaced by a bound on T_k given X_h ≤ K. This only matters off saturation.
- No infeasibility is claimed, and none follows easily. At f_crit the complement has mass 161/1161 = .1387. It must carry E[1_C T_1] = .1283, an average of .925 per C row, and E[1_C H_1] = .1497, an average of 1.08 per C row. A C row with X_h = K made of four primes at exponent 5/12 has T_1 = 5/3 and H_1 = 2.08, so these aggregate targets are individually attainable.
- Any contradiction has to come from the joint pattern LP that the comment proposes: all k at once, with exact first and pair moments inside BV, and integer multiplicities.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 6 (2026-12-30): #121 3303c05 + d9efeda (outer complement pattern relaxation at critical saturation), comment 8213425049

**Claim.** The setting is the critical profile at K = 5/3: S has mass 1000/1161 with uniform w-density f_crit, and C has mass 161/1161 with X_h = K. Consider the outer finite relaxation with:
- integer bin multiplicities above eps;
- tiny-prime log R;
- exact equality rows: factorial count moments E T = μ = Π log(u_j/l_j)^{c_j}/c_j! for every eligible bin tuple, E R = eps and E TR = eps·μ within BV, plus band masses and band w-means;
- outward completion bounds from E_C H_T + E_S[T(K − w)] = (K − h)μ;
- selected-side forbidden-gap caps μ·F(t_min) and switched harmonic band caps.

This relaxation is feasible. The certificate is exact: a rational interval inverse of an equality basis absorbs the uncertainty in the analytic targets.

**Verdict: correct as far as checked.**
- **Moments.** E Π binom(n_j, c_j) = Π (Σ_{p∈B_j} 1/(p − 1))^{c_j}/c_j! + o(1) for tuple products ≤ P^h. Distinct-prime collisions are negligible because eps > 0. ✓
- **Completion identity (1)–(2).** This is the Addendum 5 argument applied per tuple, with T a count. On S, H_T = 0 because t + u ≤ w ≤ b < h. ✓
- **Outward bounds on C.**
  - Bins with l_j > h − t_min certainly lie above h − t; bins with u_j > h − t_max possibly do; R enters if eps > h − t_max. ✓
  - The code uses μ0 in the ≤ row and μ1 in the ≥ row. That is stricter than necessary. ✓
- **Selected-side caps.**
  - The gap cap uses the upper bound of F, obtained from the lower log bound at α = b − t_min. ✓
  - The band envelope uses 2·log((h − max(wl, t_min))/(h − wh)) at its upper bound. ✓
- **Convexification.** For a fixed pattern, every retained score is affine in (w, R). So polygon vertices suffice. ✓
- **Certificate logic.** It checks the midpoint equalities exactly. It checks positivity with the margin |B⁻¹|·r, and checks the upper rows at the worst displacement. ✓
- **Reproduced.**
  - eps = .05: 62223 columns, 82 equalities, 251 inequalities, positivity margin 9.0565e-8, slack 9.9997e-9 (10 s).
  - eps = 1/24: 248256 columns, 143 equalities, 436 inequalities, positivity margin 2.3505e-8, slack 9.9992e-9 (4 min 18 s).

**Scope, as the note states.**
- This is an outer relaxation. Feasibility shows only that these specific aggregated rows do not exclude the critical profile.
- It is not joined with the inner cofactor witness. The per-mark K − .5 debit, the per-tuple caps and the residual scores of Addenda 1–4 are not imposed on the S columns here.
- Omitted: higher tiny-prime moments, moments straddling the BV cutoff, and common-height congruences.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 7 (2026-12-30): ChatGPT cross-review of Addendum 6 (comment 8213835791), joint forbidden-pair square

**Claim.** The setting is a mark d (exponent t) on a selected I-row. Put α = b − t, r = (h − t)/2, and use the disjoint ranges
- A = (P^α, P^r/L^B],
- B0 = (P^{α/2}, min(P^α, P^{r/2}/L^B)].

Selected rows avoid A, and contain at most one prime of B0. The majorant (Z − ηY)², with Y = binom(n0, 2), then improves the count cap to

F_new = 1/G − M²/(G²(M² + 4M + 2)), where G = 1 + log(r/α) and M = log(min(2, r/α)).

At K = 5/3 on t ∈ [.30, .31] this gives F − F_new ≥ 75625/5693184 > .01328. The certified marked weighted cap becomes < .54938, down from .549939.

**Verdict: correct.**
- **At most one prime of B0.** Two such primes j, j' would give d·j·j' | v. That forces log j + log j' ≤ α, while each exceeds α/2. ✓
- **The majorant.** It equals 1 on selected rows (Z = 1, Y = 0) and is nonnegative everywhere.
- **The optimum.** A and B0 are disjoint, so the main-term functional factorizes: E0 ZY = E0 Y/G, with E0 Z = E0 Z² = 1/G. Hence η* = E0 Y/(G·E0 Y²), and the minimum is 1/G − (E0 Y)²/(G²·E0 Y²). ✓
- **Moments of n0.** binom(n, 2)² = 6·binom(n, 4) + 6·binom(n, 3) + binom(n, 2) (checked for n < 30). With E0 binom(n0, k) → M^k/k!, this gives E0 Y → M²/2 and E0 Y² → M⁴/4 + M³ + M²/2. The ratio is M²/(M² + 4M + 2). ✓
- **BV legality.** Every product in the expanded square has exponent at most 2r = h − t, so the modulus times d stays ≤ √P/L^B. The number of presentations is bounded. ✓
- **The certified interval.**
  - r/α ∈ [60/43, 57/37], so M = log(r/α) ∈ (.33, .44) and G = 1 + M < 1.44.
  - The harmonic count A(t) ≥ 2·log(114/77) > .78 exceeds F < .752. So the gap cap is the active one.
  - Since 1.414·.752 < 7/6, the log cap is inactive.
  - The bathtub derivative is dB/du = K − z ≥ K − b = 1.295.
  - Gain: ≥ 1.295·.01328·log(31/30) > .00056. ✓
  - The exact script passes.
- **Full-range gain (float, mine).** Replacing F by F_new for all t in the ed1bb88 marked integral gives .549799 → .545417 at K = 5/3 (gain .00438) and .613409 → .609659 at K = 1.68 (gain .00375). Only the [.30, .31] piece (> .00056) is certified.

**Relevance.** This is a genuine new two-factor avoidance constraint, valid for any role and for composite d.
- Its effect on the separate marked cap is ≤ .0044.
- Addendum 1 showed that the joint lift moves weighted mass across classes freely. So by itself this changes nothing in the joint lift: the 7.4985 inner witness has spare density 7.4985 − 7.3529 = .146.
- Joining this row with the inner witness and with the pattern relaxation is the stated next step.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 8 (2026-12-30): #121 0c46b48 + 70d0cf1 (forbidden factorial-monomial squares), comment 8214796900

**Claim.** Work in normalized exponent bins (l_i, u_i] ⊂ (0, R0], where R0 < R = β/α. Take the products F_d = Π binom(N_i, d_i) of degree 1–3 with Σ d_i l_i ≥ 1 and Σ d_i u_i ≤ R0. Each such product vanishes on marked rows. For any rational λ, the square of T = 1 − Σ λ_d F_d is a BV-legal majorant, with Charlier-diagonal main term (1).

The certified cap C(R) is the minimum over the library. Inserted in the ed1bb88 bathtub, it gives marked weighted upper coefficients .520990758334 (K = 5/3) and .588740779743 (K = 1.68). The F2-only values are .545557 / .609801. A hypothetical smooth-only level .640 would then suffice for the I-band (1.161995 < 7/6).

**Verdict: correct as far as checked.**
- **Exclusion.** If F_d > 0, there are |d| distinct small primes j (not p, q or r) whose product exceeds P^{α·Σ d_i l_i} ≥ P^α, the left endpoints being open. They all divide v/p, which contradicts p·Π j ≤ v ≤ P^b. ✓
- **Level.** The two tuples together have exponent at most 2α·R0 < 2β = h − t, so p times them stays within BV. A modulus has at most seven prime factors, so presentations are bounded. ✓
- **Main term.**
  - Formal Bernoulli weights 1/(j − 1) summed over a bin tend to μ_i = log(u_i/l_i). The factorial moments of degree ≤ 6 tend to Poisson moments as the maximal weight tends to 0. ✓
  - Charlier: from (1 + z)^X = e^{μz}·Σ C_j z^j we get binom(X, d) = Σ_j C_j μ^{d−j}/(d − j)! and E C_j C_k = δ_{jk} μ^j/j!. Tensoring gives (1). ✓
  - Every λ gives a valid upper bound, so optimizer accuracy is irrelevant. ✓
- **Independent build.** I rebuilt the library from the note's description (my own code, `…-addendum8-charlier.py`) and minimized by weighted least squares in the Charlier basis. The monomial and coordinate counts match exactly, and the minimal norms match the certified ones:

| R0 | Monomials | Coordinates | My float minimum | Certified |
|---|---:|---:|---:|---:|
| 1.1 | 10 | 28 | .848324 | .848323527 |
| 2 | 1027 | 1118 | .479139 | .479139236 |
| 3 | 2732 | 2823 | .357335 | .357334868 |

  For comparison, the single gap at R0 = 2 gives .590616.
- **Companion.** It reproduces everything in 40 s: all 38 certified norms, the marked uppers .520990758334 / .588740779741, the refined conditional table (θ = .640 gives 1.161995202829), 50 Charlier/overlap checks, and 627 finite rows.
  - The last digits differ by 2·10⁻¹² from the note: .588740779743 in the note, .588740779741 in the run. That is harmless.
  - The bathtub and monotonicity arguments are as in ed1bb88. C(R) is nonincreasing because the library is nested.

**Relevance.**
- **Unconditional.** The separate marked cap drops by .0246 / .0211.
- **Joint lift.** As with Addendum 7, this matters only if it binds in the joint lift. Addenda 1–4 show the field can move weighted mass across classes. The current inner witness has spare density .146 above 125/17. The effect of C(R) inside the joint inner LP and the complement pattern LP is not tested. That is the stated next step.
- **Conditional.** The smooth-only target falls from .653 to .640. This is still a hypothesis: smoothness gives neither factorability nor large-residue uniformity.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 9 (2026-12-30): ChatGPT cross-review of Addendum 8 (comment 8215190622), library caps inserted in the outer pattern LP

**Claim.**
- **(i)** The forbidden-monomial cap C(R) holds for every eligible tuple d of distinct small primes on S, not only for large marks. The reason: monomials in the other primes have product > P^α and divide v/d.
- **(ii)** Replace each Sgap bound in the eps = .05 outer pattern LP of 6b1b7be by min(old, outward F2, seven library norms with R0 < R(t_min)). Then 24 tuple rows tighten, and the LP is still exactly feasible.

**Verdict: correct.**
- **(i)** The exclusion argument is the same as in 0c46b48, with p replaced by d, and the primes of dN removed from the bins. The moduli are d times at most six primes, of exponent ≤ t + 2αR0 < h. ✓
  - The cap is applied on a box using R(t_min). This is valid because R(t) is increasing (R' = (h − b)/(2(b − t)²) > 0) and C is nonincreasing. ✓
  - The F2 enclosure is outward. M²/(M² + 4M + 2) is increasing in M, so taking lower M in the numerator and upper M and G in the denominator gives a lower bound on the subtracted term. ✓
- **(ii)** I applied the patch to the 6b1b7be companion myself (`…-addendum9-pattern-with-library.py`, which also records the tightened rows). Results:
  - Exactly 24 Sgap rows tighten, including the comment's three examples: t_min = .25: .97368 → .97335; .30: .75011 → .726424; .35: .44609 → .357335.
  - Support 129, minimum exact positivity margin 1.6351e-9, minimum slack 9.9998e-9. All of these match.

**Scope (as stated).**
- The test uses only 7 of the 38 library norms, eps = .05 only, and the outer relaxation only.
- The positivity margin fell from 9.06e-8 to 1.64e-9. The witness survives, but with a much thinner margin. The finer 1/24 model with the full library is the natural next run.
- This is not a joint inner/outer lift.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 10 (2026-12-30): #121 af15c5e + 6b52169 (local residual-cutoff CDF and stop-loss pattern witness), comment 8216211885

**Claim.**
- **(1) Local cap.** For selected rows with w ∈ J = [l, y], the residual budget is y − t, so R_y = (h − t)/(2(y − t)). Then E[1_{S, w∈J} T] ≤ ∫ min(C_y(t), H_J(t)) dμ, where C_y is the minimum of F2 and the 38 library norms with R0 < R_y.
- **(2) Stop-loss.** E[1_{S,J} T(y − w)] ≤ ∫_l^y ∫ B_{[l,z]} dμ dz.
- **(3) Exact feasibility.** The outer pattern LP with these rows added stays exactly feasible: at eps = .05 with 5 bands, and at eps = 1/24 with 10 bands on a column subset extended by zero.

**Verdict: correct as far as checked.**
- **(1)** On S with w ≤ y, every other distinct small prime divides v/d, whose log budget is ≤ y − t.
  - A library monomial normalized by α = y − t, with lower sum ≥ 1, has product > P^α, so it vanishes. Its bin primes are ≤ P^{αR0} < P^β when R0 < R_y.
  - BV level: t + 2αR0 < h. ✓
  - Taking the minimum with the harmonic envelope locally, rather than as a minimum of integrals, is valid. Both are densities that bound the same limiting tuple measure on every subbox. ✓
- **(2)** The layer-cake identity is 1_{l≤w≤y}(y − w) = ∫_l^y 1_{l≤w≤z} dz.
  - B_{[l,z]} is nondecreasing in z: R_z decreases, so C increases, and the harmonic interval grows. So right rectangles are upper sums. ✓
  - The code takes Σ_{i=1..8} bound(wl, wl + i·dz)·dz. ✓
- **(3) Refinement and rows.**
  - B_J is nonincreasing in t, because R_y increases with t (R_y′ = (h − y)/(2(y − t)²) > 0). So lower subbin endpoints give upper bounds. ✓
  - The ordered subbin convolution divided by the repeated-bin factorials gives the unordered tuple measure. ✓
  - The stored library values are the 0c46b48 certified norms rounded up. For example R0 = 1.1: .848323529 ≥ .848323527. ✓
  - The new scores T·1_band and T·1_band·(wh − w) are affine in (w, r) for a fixed pattern, so the vertex convexification still applies. ✓
  - Zero extension of the omitted C columns is valid for feasibility. ✓
- **Reproduced.**
  - Both cap examples: .011258 → .002078 (refined harmonic) → .002078, and .149828 → .129641 → .095748. All 100 stop-loss identities.
  - eps = .05, 5 bands: 62223 columns, 687 upper rows, support 142, margin 1.0637e-7, slack 8.83e-11.
  - eps = 1/24, 10 bands: 26937 of 249202 columns tested, 153 equalities, 3392 upper rows, support 441, margin 3.5037e-8, slack 1.71e-11, and 57 legacy rows with slack ≥ 9.97e-5. This run took 43 s.
  - All of these match the note.
- **Not re-run:** the 1/24 run with 5 bands.

**Consequence.** The local CDF and stop-loss rows cut individual tuple caps by up to 26%. Still, the coarse outer model with critical saturation survives at the finest tested resolution. Upper-cap tightening of the selected side is not closing this relaxation. As the note says, the next tests must be structurally different: weighted multi-bin exponent moments, higher tiny-log moments, or same-height determinant constraints.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 11 (2026-12-30): ChatGPT cross-review of Addendum 10 (comment 8216665702), tiny-log variance cuts

**Claim.** Fix an eligible tuple box with all tuple primes above P^η, and Q = 1 or a fixed forbidden polynomial (cutoff α = y − t). Let X be the normalized distinct tiny-prime log. Under strict level t + 2αR0 + 2η < h, the Q²-weighted tuple measure has E Q² = c, E XQ² = c and E(X − 1)²Q² = c/2. Partition it into disjoint selected bands S_j, where Q² = 1, and the rest. Cauchy–Schwarz on each part then gives

Σ_j d_j²/m_j + D²/(c − M) ≤ c/2,

with m_j = E_T 1_{S_j}, d_j = E_T 1_{S_j}(X − 1), M = Σ m_j and D = Σ d_j. There is also an equivalent affine family: Σ_j [2(a_j − a0)d_j + (a0² − a_j²)m_j] ≤ c(1/2 + a0²).

**Verdict: correct.**
- **Moments.** In the formal main term the tiny primes are disjoint from the tuple and from the auxiliary primes.
  - E X → 1, because (1/η)Σ_{p≤P^η}(log p/L)/(p − 1) → 1.
  - Var X → 1/2, because (1/η²)Σ(log p/L)²/(p − 1) → 1/2. The Bernoulli correction Σ(log p)²/p² converges.
  - The factorization then gives the three identities. ✓
- **BV level.** The level is t + 2αR0 + 2η, with up to two tiny primes. ✓
- **Cauchy–Schwarz.** It applies on each part of the partition of the nonnegative measure Q²·(tuple count), with the rest having centered moment −D. ✓
- **Affine form.** It comes from integrating (X − 1 − a_part)² ≥ 0, and I re-derived the algebra. ✓
- **Example.** m = (2/5, 2/5), z = (37/50, 3/50) gives a joint statistic of .578 against .5, a gap of 39/500. ✓
- **Monotonicity in μ.** In unnormalized form, Σ D_j²/M_j + D²/(μ − M) ≤ μ/2. The left side decreases and the right side increases in μ, so using μ1 is the valid, weakest choice. ✓

**New computations (mine, float level, Q = 1, η = eps, partition into all S bands).** This is the finest partition, so it implies every coarser band grouping.
- **The existing witnesses violate the cut.**
  - At .05/5: 5 of 14 eligible tuples are violated, worst statistic 1.247 against .5.
  - At 1/24/10 (sampled columns): 8 of 29 violated, worst .950.
  - So the variance cut is a genuinely active new constraint.
- **Tangent cutting planes stall.** Sixty rounds of tangent cuts (247 cuts) do not converge: the HiGHS vertex keeps moving, with violations of order .02 to .19.
- **The augmented relaxation is still feasible.** I imposed the exact convex constraint (quad-over-lin, one constraint per tuple) as an SOCP, with cvxpy and Clarabel, on top of all existing rows (`…-addendum11-variance-socp.py`).
  - .05/5: optimal, maximum variance ratio .9827 ≤ 1, equality residual 1.1e-14, upper-row violation 0.
  - 1/24/10 (sampled columns): optimal, ratio .9486, residual 1.0e-11, violation 0.
  - These are float-level only. There is no exact certificate yet: an exact interval correction is needed for the conic constraint.

**Consequence.** The Q = 1 tiny-log variance cuts remove the old witnesses but, numerically, not the coarse outer relaxation. Q = polynomial versions (c < 1) are not tested; they need the extra 2η margin, which restricts them to fewer tuples.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 12 (2026-12-30): #121 a06bf8a + 5d296b0 (weighted forbidden-gap overlap moments, optimized affine variance cuts), comment 8217673612

**Claim.** Let the tiny range (0, η] overlap the gap (A, B]. Put λ = log(B/A) and J_j = ∫_overlap (x/η)^j dx/x. Then:
- E[XZ] = λ + J1 and E[XZ²] = λ² + λ + (2λ + 1)J1;
- the first-moment cap (1) is 1 − (λ + J1)²/E[XZ²];
- with count-optimal α = c = 1/(1 + λ): d* = −J1c² and v* = c/2 + (2J1² − J2)c², which gives the variance cone (2);
- the weight-specific affine cut (3) has right side u0 − (u0λ + J)²/[u0(λ² + λ) + (2λ + 1)J + 2J1²], with u0 = 1/2 + a0² and J = J2 − 2a0J1.

The finite outer LP stays exactly feasible with 2742 weighted rows and finitely many inserted cuts. A residual check still finds 25 violated cuts.

**Verdict: correct.**
- **Overlap moments.** I re-derived them independently from the cumulants of the formal Poisson functionals: κ(X) = 1, κ(XX) = 1/2, κ(Z) = κ(ZZ) = λ, κ(XZ) = κ(XZZ) = J1, κ(XXZ) = κ(XXZZ) = J2, summing over all set partitions.
  - Sympy confirms every identity exactly: E Q²(c) = c, E XQ²(c) = c − J1c², E X²Q²(c) = (3/2)c − (J2 + 2J1(1 − J1))c², E U = u0, E UZ = u0λ + J, E UZ², and cap (1) (`…-addendum12-overlap-identities.py`).
  - A Monte Carlo Poisson simulation, with η = 1 and (A, B) = (.6, 2), agrees to within truncation error: E XZ is 1.6007 against 1.6040 predicted, E XZ² 3.997 against 4.017, E X²Q² .5125 against .5159.
- **BV budget.** X^kQ² involves at most 2 gap primes and k tiny primes, so the exponent is ≤ t1 + 2B + kη < h by the choice of B. Overlapping primes collapse, and the primes of dN are excluded. ✓
- **(3).** The pointwise bound U ≥ 2(a_i − a0)(X − 1) + a0² − a_i² follows from (X − 1 − a_i)² ≥ 0. Minimizing E UQ² over α gives the right side. This is necessarily ≤ the count-optimal value. ✓
- **Aggregating over subboxes.** This is valid because Σ_subbox Q_s² is a single nonnegative measure. ✓
- **Reproduced.**
  - All examples: cap 1 → .7480303; separation 1.28 against .893229 (gap .38677); count-optimal .234373 against weight-optimal .105745; overlap identity check.
  - .05/5 count-optimal: margin 5.402e-7, slack 3.04e-11, residual 6 cuts (max .0446).
  - 1/24/10 weight-optimal: 6185 rows, support 488, margin 1.741e-11, slack 3.92e-12, residual 25 cuts (max .0924), 57 legacy rows ≥ 1.03e-4.
  - These match the note. I did not re-run 1/24/10 count-optimal.

**Full cone versus finite LP (mine, float level).** For each group, (2) is a single convex constraint (sum of quad-over-lin terms ≤ v*). I imposed all of them simultaneously as an SOCP (cvxpy + Clarabel) on top of every LP row, for all moving-gap prefix groups and the plain Q = 1 groups (`…-addendum12-overlap-cone-socp.py`).
- .05/5: optimal, maximum group ratio .509, equality residual 2e-14, no upper-row violation.
- 1/24/10: optimal, ratio .895, residual 4e-13, no violation.

So the **whole count-optimal overlap variance cone** is numerically feasible with the outer relaxation. The residual violated cuts in the note are an artifact of finite cutting, not of the cone.

**Not tested.** The weight-optimal family (3) is an intersection over all (a_i, a0) of cuts whose right side depends nonlinearly on a0. It is not a single SOC, so I did not test it in full. Its cut-by-cut residuals (≤ .092) remain.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 13 (2026-12-30): ChatGPT cross-review of Addendum 12 (comment 8218236279), mixed-square Schur cone

**Point taken on Addendum 12.** The SOCP used the companion's mom_mid midpoint values and outward-rounded masses, including for signed centered moments. Its ratios .509 and .895 are therefore float evidence for the implemented cone, not an interval-certified witness for the exact analytic cone. Addendum 12 already called them float-level; this remark sharpens the reason.

**Claim.** Take v = (1, Y) and w = (Z, YZ), with Y = X − 1. The tuple-normalized Gram blocks are:
- A0 = [[1, 0], [0, 1/2]];
- B0 = [[λ, J1], [J1, λ/2 + J2]];
- C0 = [[λ² + λ, (2λ + 1)J1], [(2λ + 1)J1, (λ² + λ)/2 + (2λ + 1)J2 + 2J1²]].

On selected bands Z = 0, so the selected moment matrix Σ_i [[m_i, d_i], [d_i, e_i]] is Loewner-dominated by R = A0 − B0·C0⁻¹·B0ᵀ, integrated over boxes to give R̄. With e_i ≥ d_i²/m_i this yields one SOC:

Σ_i d_i²/m_i + (r01 − D)²/(r00 − M) ≤ r11,  with M ≤ r00.

This cone implies every cut (3) and the count-optimal cone. In the local example (η = .04, t = .33, A = .03, B = .04, y = .36) it gives R00 = .763377 < c = .776589. The point m = 153/200, d = −m/4 passes plain Q = 1, count-optimal and every scalar shifted cut (3), but violates m ≤ R00.

**Verdict: correct.**
- **Gram blocks.** From the Addendum 12 overlap moments, sympy confirms exactly: E YZ = J1, E Y²Z = λ/2 + J2, E YZ² = (2λ + 1)J1, E Y²Z² = (λ² + λ)/2 + (2λ + 1)J2 + 2J1². ✓
- **BV level.** Squares of combinations of 1, Y, Z, YZ involve at most 2 tiny primes and 2 gap primes, so t + 2B + 2η < h suffices. ✓
- **Schur argument.**
  - The Gram matrix of the remainder is the full Gram minus the selected one, [[S, 0], [0, 0]], and it is PSD. With C0 ≻ 0 this gives A0 − S − B0·C0⁻¹·B0ᵀ ⪰ 0.
  - Summing over boxes preserves the Loewner inequality.
  - The smallest admissible e_i is d_i²/m_i, which gives the SOC.
  - Since (Y − a0)(1 − αZ) lies in the span of v and w, the cone implies (3). ✓
- **Example (my float check).**
  - λ = log(4/3): c = .7765892, R = [[.7633774, −.1712493], [−.1712493, .2915977]] (eigenvalues .236 and .819), decrease .0132119.
  - Plain Q = 1 statistic .2035 against .5; count-optimal .1892 against v* = .3318.
  - Over all real a, min(RHS3(a) − m(a + 1/4)²) = .11761 > 0, attained at a ≈ 3.653. This is consistent with the comment's exact Bernstein certificate.
  - m = .765 > R00 = .7634, so the point is excluded by the cone. ✓
- **Reduction to (3).** For d = −m/4 the single-band supremum over a_1 of the left side of (3) is m(a0 + 1/4)², as stated. ✓

**Next.** R̄ replaces the count-optimal matrices in the SOCP of Addendum 12. That requires R̄ per subbox with outward PSD enclosures. Not run here.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 14 (2026-12-30): #121 f87f72b + 69c3d3e (disjoint-subgap mixed cone, exact coarse conic feasibility), comment 8219118896

**Claim.** Split the forbidden gap into disjoint intervals I_i, with marks Z_i and YZ_i. The Gram blocks are B_i = [[λ_i, J1_i], [J1_i, λ_i/2 + J2_i]] and

C_ij = [[λ_iλ_j, J1_iλ_j + λ_iJ1_j], [J1_iλ_j + λ_iJ1_j, λ_iλ_j/2 + J2_iλ_j + λ_iJ2_j + 2J1_iJ1_j]] + 1_{i=j}·B_i.

Then R = A0 − B·C⁻¹·Bᵀ decreases (Loewner order) under refinement of the partition, and the BV budget stays t1 + 2B + 2η < h. In the local example (η = .04, t ∈ [.300, .301], y = .320, gap (.02, .05946] split at .03 and .04), the point (m, D) = (.194, −.18885147) passes the single-gap cone with slack > .01177 but fails the 3-gap cone by > .00871. Finally, an exact certificate shows that all 83 integrated lower cones hold at .05/5.

**Verdict: correct.**
- **Off-diagonal terms.** Cumulant expansion of E[Y²Z_iZ_j] for i ≠ j uses κ(YY) = 1/2, κ(YZ_i) = J1_i, κ(YYZ_i) = J2_i and κ(Z_i) = λ_i. Mixed cumulants vanish between disjoint gaps, and κ(Y) = 0. The result is λ_iλ_j/2 + J2_iλ_j + λ_iJ2_j + 2J1_iJ1_j. ✓
  - On the diagonal, Z_i² = Z_i(Z_i − 1) + Z_i adds B_i. ✓
  - Monte Carlo check (mine): a Poisson process with intensity dx/x on [10⁻⁶, .06], η = .04, two gaps (.02, .035] and (.035, .06], 4·10⁶ samples. All 36 entries of the 6×6 Gram agree to within .28% relative.
- **Refinement monotonicity.** Z_total = Σ Z_i and YZ_total = Σ YZ_i lie in the refined span. Since u^T R u is a minimum over that span, R can only decrease. ✓
- **BV budget.** There are still at most two gap primes and two tiny primes. ✓
- **Example (my float Schur computation).**
  - Single gap: R1 = [[.439065, −.152815], [−.152815, .200918]], slack .011780.
  - Three gaps: R3 = [[.413379, −.170943], [−.170943, .176588]], slack −.008713.
  - The eigenvalues of R1 − R3 are .00687 and .04315, so R3 ⪯ R1. ✓
- **PSD integration direction.** The true box matrix R_true is a Schur complement of a PSD Gram, hence PSD.
  - From G_lo ⪯ G and the monotonicity of the min-over-β form, R_lo ⪯ R_true. The code checks the C-block pivots before forming the Schur complement.
  - With 0 ≤ μ_lo ≤ μ_true this gives μ_lo·R_lo ⪯ μ_lo·R_true ⪯ μ_true·R_true.
  - The constraint actually imposed is therefore stricter than the true one, which is the right direction for a feasibility certificate. As the note says, infeasibility of this shrunk system would exclude nothing. ✓
  - The entrywise-to-Loewner step H ± nε·I is valid. ✓
- **Exact cone check.** I read the code. Each band takes m at its interval lower bound and D² at the maximum of the squared endpoints, over the interval-corrected weights. The rest-term uses c − M at its lower end. So the check is a rigorous upper bound on the conic left side. ✓
- **Reproduced** (12 s): margin-objective rounds reach 0 tight cuts at round 4, support 140, positivity margin 2.94e-8, 1215 rows with slack ≥ 1.58e-12, 35 legacy rows ≥ .00125, and "EXACT full lower cones bad 0, min normalized slack .0077039, groups 83". ✓
- **Not re-run.** The fine 1/24/10 restricted search, which failed. As the note says, it certifies nothing either way.

**Status of this line.** This is the first exact check of entire conic groups rather than finite tangent cuts, at the coarse resolution. The fine-resolution compatibility of the mixed and multigap cones is open. It remains an outer relaxation and says nothing about actual prime rows.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 15 (2026-12-30): comment 8219154412 / 09afc04, exact fine multigap-cone witness

**Claim.** Without the optional tightening, and with 40k sampled complement columns, the 1/24/10 outer model has an exact rational witness that satisfies all 301 integrated lower multigap cones. The witness has 41,937 columns, 153 equalities, 6,435 linear rows and 376 support points.

**Verdict: reproduced exactly.** I ran `mg.py 1/24 10 8 8 40000 12 1 1 0` in 81 s:
- positivity margin 4.68602e-8;
- 6435 linear rows with minimum slack 1.7078e-11;
- 57 legacy rows with slack ≥ 1.4993e-4;
- "EXACT full lower cones bad 0, min normalized slack .001005859438368889, groups 301".

All of these match the comment. The exact cone check is the one audited in Addendum 14: rigorous lower masses, maximal D², and the Loewner-lower R̄ integrated with lower masses. Zero extension to the remaining columns is valid.

**Consequence.** At the finest tested resolution, the full integrated multigap mixed cone is compatible with the outer relaxation. This compatibility is exact, not a float result. Together with Addenda 9–14, every BV-level local inequality derived so far admits the critical saturated profile in this coarse-bin model. Excluding it needs genuinely new information: a different modulus budget, a different kind of correlation, or same-height arithmetic. The relaxation is outer only, and nothing is claimed about actual prime rows.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 16 (2026-12-30): ChatGPT cross-review of Addenda 13–15 (comment 8219609702), closed-form optimal multigap matrix R*

**Scope of Addendum 15 (accepted).** Two corrections to how Addendum 15 should be read:
- "Every BV-level local inequality derived so far" means the specific families that were actually imposed in the tested finite relaxation. It does not mean every possible BV-level inequality.
- The certificate is a rational interval proof that corrected *real* weights exist. It does not assert that the weights are rational.

**Claim.** Let G = (A, B], ν = dx/x, ρ = x/η on (0, η], s = 1/2, λ = ν(G), j = ∫_G ρ dν and k = ∫_G ρ² dν. Put H = (λ − j²/(s + k))/s, M = [[1, −j], [−j, j²]]/(1 + λ) + diag(0, s − k), and R* = M − M[:,2]·M[2,:]/(M22 + 1/H). Then R* is the infimum of the Schur forms over all finite partitions of G. It is attained in the span of the five marks Σ1, Σρ, Σρ², Y·Σ1 and Y·Σρ, within the same BV budget (two gap primes and two tiny primes). In the example, R* ≈ [[.412500, −.171737], [−.171737, .175583]], and the point (m, D) = (.413, −.1708) passes the three-gap cone with slack > 1/10 but violates m ≤ R*00.

**Verdict: correct.**

I checked this independently in `…-addendum16-optimal-cone.py`:
- **(a) Convergence.** Log-spaced partitions with 6, 20, 80, 320 and 1280 subgaps give R_part − R* ⪰ 0, with maximum eigenvalue falling from 8.1e-4 to 6.1e-5, 4.6e-6, 2.9e-7 and 1.8e-8. So R* is the Loewner limit from above, as an infimum should be.
- **(b) Five-mark span.** I built the 7×7 Gram of (1, Y) together with the five marks directly from Poisson cumulants: set-partition sums of ν-integrals of products ρ^a·1_G^b. The resulting Schur complement equals R* to 1.1e-16. This confirms both the closed form and the finite-span assertion. It does not reuse the comment's norm formula.
- **(c) Example.** The three-gap slack is .10590 > 1/10, while R*00 = .41249988 < .413. ✓
- **BV budget.** Weighted marks Σρ^a over gap primes change only the coefficients, not the modulus structure. At most two gap primes and two tiny primes appear. ✓

**Consequence.** For fixed tuple boxes and prefixes, the two-linear-mark mixed family is exhausted by one explicit 2×2 matrix per box. The remaining test is to put R* (with Loewner enclosures) into the fine joint LP. If the witness survives, this family can no longer exclude the profile, and new arithmetic scores are needed. Not run here.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 17 (2026-12-30): #121 1ead19e + 0413792 (closed-form R* enclosure, weighted first-mark redundancy, actual second-moment cone), comment 8220621901

**Claim.**
- **(1)** R* has a simplified form: R*00 = c0(1 + H(s − k))/L, R*01 = −c0·j/L and R*11 = M22/L, where c0 = 1/(1 + λ), M22 = c0j² + s − k and L = 1 + H·M22.
- **(2)** The optimal one-tiny weighted gap score is W* = 1/(1 + λ + j + j²/(1 − u)), with u = ∫_G ρ²/(1 + ρ) dν. This comes from E[X(1 − Σf)²] = (1 − ⟨v, f⟩)² + ⟨f, Tf⟩, where v = 1 + ρ and T = diag(1 + ρ) − ρ⊗ρ. It is redundant against the old product × count cap.
- **(3)** E[T·X²] = (3/2)μ under t1 + 2η < h. The selected *actual* moment matrix [[m, D], [D, E2]] ⪯ R* is strictly stronger than the Jensen surrogate. The coarse model with these rows is exactly compatible.

**Verdict: correct.**
- **(1)** The simplified form agrees with the rank-one expression to 2.8e-17 (float, at the example gap). ✓
- **(2) Weighted first moment.**
  - Poisson expansion: E[XS_f] = b + j_f, and E[XS_f²] = b² + ∫f² + 2b·j_f + ∫ρf². So E[XQ²] = (1 − b)² + ∫f² − 2(1 − b)j_f + ∫ρf² = (1 − ∫(1 + ρ)f)² + ⟨f, Tf⟩. ✓
  - Sherman–Morrison gives T⁻¹v = 1 + jρ/((1 + ρ)(1 − u)). So ⟨v, T⁻¹v⟩ = λ + j + j²/(1 − u), and the minimum is 1/(1 + H1). ✓
  - Discretized direct minimization at the note's example gap (.020, .0595] gives .3127871, equal to the formula. The constant-mark optimum is .3156546, a gap of .002867. ✓
  - **Redundancy.** z = A_gap/η, since on selected rows X·η ≤ y − t0. Also u ≤ j ≤ 1 − z, so j + j²/(1 − u) ≤ j/(1 − j) ≤ (1 − z)/z, hence W* ≥ z/(1 + zλ) ≥ z/(1 + λ). The old cap is z/(1 + log R_count) with R_count = (h − t0)/(2A_gap) > B/A_gap, so it is ≤ z/(1 + λ).
  - In the example: old cap .19161 ≤ z/(1 + λ) = .21013 ≤ W* = .31279. The improvement is therefore redundant. ✓
- **(3) Second moment.**
  - E X² = 1 + ∫ρ² = 3/2, with two tiny primes, so the level is t1 + 2η. ✓
  - The selected S ⪯ R* holds with the actual E2, because the Schur argument bounds the true second-moment matrix. The Jensen step was an unnecessary relaxation. ✓
  - **Example.** The two-point law Y ∈ {−1, −.525} with masses (.16588, .04312) gives E2 = .17776495. The actual-cone residual is −.003566 < −.0035, while the Jensen residual is +.004156 > .00415. ✓
  - **Exact check (code read).** It sums the upper weights times T(x − 1)² over the selected bands, then adds the worst (d0 − D)² divided by the lower c − M. So it is a rigorous upper bound. Using the actual knot points as columns is a valid restricted witness search. E2 is convex, not affine, so vertex convexification no longer represents the whole cone; the note says so.
- **Reproduced (13 s).** `ogc.py .05 5 8 8 16000 15 1 1 0 1` gives 1123 rows with slack 8.83e-11, 35 legacy rows ≥ .001293, and "EXACT full lower cones bad 0, min normalized slack .005349227239914456, groups 83". ✓
- **Not certified.** The fine runs: the note reports that their initial exact basis corrections failed. A failed correction is neither a witness nor an exclusion.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 18 (2026-12-30): ChatGPT cross-review of Addenda 16–17 (comment 8221071270), Hilbert-matrix hierarchy of tiny-log moments

**Claim.** Put X_i = Σ_{p≤P^η}(log p/(η log P))^i and Y_i = X_i − 1/i. Then:
- E[TX_i]/μ = 1/i and E[TX_iX_j]/μ = 1/(ij) + 1/(i + j). These hold for each fixed J at level t1 + 2η < h, because the power i changes only the coefficient.
- For a disjoint gap (A ≥ η), S_J ⪯ diag(1, C_J)/(1 + λ), where C_J = (1/(i + j)).
- For a point mass at X_1 = 0: m ≤ 1/[(1 + λ)(1 + 2H_J)].
- Example: η = .04, t ∈ [.300, .301], y = .35, (A, B) = (.05, .05946), m = .26. This passes the J = 1 cap .28410 but fails the J = 2 cap .21308.

**Verdict: correct.**
- **Moments.** These are ∫_0^1 x^i dx/x = 1/i, plus the diagonal term ∫_0^1 x^{i+j} dx/x = 1/(i + j). ✓
  - Monte Carlo check (mine): a Poisson process with intensity dx/x on (10⁻⁶, 1], 4·10⁵ samples, i, j ≤ 3. It matches 1/(ij) + 1/(i + j) to within .5%, for example E X_1X_3 = .5805 against .5833.
- **BV level.** Each X_i is a single-prime sum, so the products in the J × J Gram use at most 2 tiny primes, plus 2 gap primes for the Q² weight. ✓
- **Disjoint-gap factorization.** E[Q²vvᵀ] = E Q²·diag(1, C_J), since the tiny and gap supports are disjoint and E Y_i = 0. Selected rows have Q = 1, so the difference of the Gram matrices is PSD. ✓
- **Closed form.** μᵀC_J⁻¹μ = 2H_J. I checked this in exact rationals for J = 1, …, 8 (2, 3, 11/3, 25/6, 137/30, 49/10, 363/70, 761/140). ✓
- **Example.** The caps are .2841036, .2130777 and .1826380 for J = 1, 2, 3. m = .26 passes J = 1 and fails J = 2. ✓

**Remark (mine).** The hierarchy holds for every fixed J, so the cap at the zero-tiny point tends to 0 like 1/(2 log J). This matches a classical sieve fact: rows n = N − ℓ with no prime factor ≤ P^η have density o(1), with the upper bound ≪ 1/(η log P). The outer witnesses do use R = 0 vertices, but those represent limits of small-X mass rather than exact rough rows. Whether the J = 2 cone binds on the actual witness requires the joint run, with X_2 as a new coordinate and the support 0 ≤ X_2 ≤ min(X_1, X_1²). That run is not done.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

## Addendum 19 (2026-12-30): ChatGPT cross-review of Addendum 18 (comment 8222655574), prefix-adapted tiny cutoff and freed modulus budget

**Claim.** On selected tuple rows with prefix w ≤ y, every tiny prime divides v/d, so its exponent is at most A = y − t0. Hence X_i coincides with the truncated U_i = Σ_{p≤P^a}(log p/(η log P))^i, where a = min(A, η) and b = a/η.
- U_i is supported below A, so it is disjoint from the gap G = (A, B] even when A < η < B. This gives E[TQ²wwᵀ]/μ = diag(1, C)/(1 + λ), with u_i = b^i/i and C_ij = b^{i+j}/(i + j).
- The budget becomes t1 + 2a + 2B < h, so B can increase by η − a.
- Example (η = .04, y = .32, A = .02): the point m = 1/5 at (X1, X2) = (.1, .01) passes the J = 1 cap .20990 and the old R* cap .21405, but fails the J = 2 cap .19347. With the freed budget, B = .07946.

**Verdict: correct.**
- **Truncation.** On a selected row, q and r exceed √P and the primes of d exceed P^η. So every tiny prime p | n divides v/d ≤ P^{y−t} ≤ P^A. Therefore X_i = U_i exactly on selected rows. ✓
- **Moments.** These are ∫_0^a (x/η)^i dx/x = b^i/i and ∫_0^a (x/η)^{i+j} dx/x = b^{i+j}/(i + j). ✓
  - Monte Carlo check (mine): η = .04, A = .02, B = .07946, 4·10⁵ samples. The 3×3 Gram of Q²·(1, U1 − b, U2 − b²/2) matches diag(1, C)/(1 + λ) to 3.9e-4.
- **BV budget.** At most 2 tiny primes ≤ P^a and 2 gap primes give t1 + 2a + 2B; B = .07946 gives .49992. ✓
- **Example (float).**
  - J = 1 quadratic term 1.28, cap .2098978.
  - J = 2 quadratic term 921/625, recomputed exactly, cap .1934698.
  - Old R* (j = 1/2, k = 3/8) on v = (1, −.9): cap .2140493, which equals 1/(1 + λ + 32/25 + .81H).
  - Freed B: J = 1 cap .1843213, J = 2 cap .1698951.
  - The point satisfies X2 ≤ min(X1, X1²) with equality: one tiny prime at exponent .004. ✓
  - m = .2 passes J = 1 and R*, and fails J = 2. ✓
- **Not a Loewner improvement in every direction.** Agreed: these cones are not ordered in every direction against R*, so the two cones should be intersected.

**Status.** The prefix-adapted Hilbert cones, with the freed B, are valid new necessary constraints. They have not been tested in the joint model.

**Record:** unchanged. MV + H++ 3.244 (3.121), F 3.008, budget 7/6. First unsupported estimate: V_{16,rest}^+ ≤ .296.

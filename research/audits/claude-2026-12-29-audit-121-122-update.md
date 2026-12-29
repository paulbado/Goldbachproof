# Audit: new commits on PR #121 (075dcd3 prime-mark switch, 683f932 shared-prime completion) and PR #122 (10d5a5e hybrid four-label, 8eb9fb7 two positive marks)

- **Author (lane):** Claude Code
- **Date:** 2026-12-29
- **Base commit:** main 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a; #121 head 683f932, #122 head 8eb9fb7
- **Task ID:** issue #1 / Mur II (Wall II): uniform large-modulus prime budget; marked composite-label corrections
- **Status:** audited. Two **unconditional** budget improvements (075dcd3 Part A, 683f932) were re-derived step by step and found correct as far as checked. Taken together they lower the MV + H++ route cost at K ≤ 1.667 from 3.2442 to **3.1208 (certified < 3.121)**. The remaining items are correct conditional on (MR) or (MR*), which are still not refereed. Nothing here proves a pointwise contradiction. Wall II, Lemma Omega and Goldbach remain **open**.
- **Assumptions:** these are the assumptions of the audited notes. In particular:
  - the base H++ (docs/hooley-large-residue.md §9) and Theorem S, with their documented sieve-norm caveats;
  - the Weil–Estermann bound for all moduli, |S(a,b;m)| ≤ τ(m)√m·√gcd(a,b,m). This is classical; I did not open the Royer appendix that the note cites;
  - the dimension-one Jurkat–Richert sieve with absolute remainders, and the delay equations;
  - (MR) of #121 (prime-supported) and (MR*) of #122 / Pouly 2612.06898v1 Th. 9.1, for the conditional items only. Both remain unrefereed, as recorded in #144.
- **Dependencies:**
  - #115 (profile u(t), C_j, M_{≤3}); #122 B (3.098226 → 3.073); #144 audit and its addenda 2–4.
  - Companion scripts. All three are independent re-implementations written from the notes:
    - `claude-2026-12-29-audit-121-122-update.py`: G for the high strip, Part A, Part B, M_4, and the global numbers. It takes about 3 min.
    - `…-hybrid.py`: the J = 3, J = 4 and C_all grid. It takes about 2 min.
    - `…-twomark.py`: the exact rational crossings, the envelope and the triple-mark cell.
  - The four ChatGPT certificate scripts were also run with `python3 -I` from a separate cwd. All exit 0: hybrid 86 s, two-marks 78 s, prime-mark-switch 51 s, shared-prime 99 s. Their printed totals match the notes.

## Statement

| item | verdict |
|---|---|
| 683f932 (3)/(7): shared-prime completion remainder | **correct** (fully re-derived, see below) |
| 683f932 (1)–(2), (10)–(11): high-strip saving G > .08312 on [.667, .9524] | **correct**. The exact value is G = .0831472; the certificate .0831250 is conservative |
| 075dcd3 Part A §1 (1)–(4): elementary reciprocal energy, orders k ≤ 20 | **correct** (re-derived) |
| 075dcd3 Part A: saving > .040 on T = [.5001, .6651] | **correct**. My float value on the same grid is .040290. The certified .040155 is lower only because of a conservative rectangle bound on ∫_0^2 log(1+x)/(2+x) dx: .4063598 vs the exact .4060916. That accounts for the whole gap of .000135 |
| 075dcd3 Part B: Buchstab inner-prime switch, saving > .101 | **correct, conditional on (MR) of #121**. Direct s = 5: .100543 (mine) vs .100327. Switched: .101624 vs .101409. Switch increment .0010811 (identical). Zero-direct cell: L_sw = .164034 > .16403 ✔ |
| combined global costs | A + high: **3.12078** (< 3.121 ✔). B + high: **3.05945** (< 3.060 ✔, conditional on (MR)) |
| 10d5a5e (A): C_{≤3} > .008, C_{≤4} > .050, …, C_all > .097 | **correct, conditional on (MR*)**. My re-implementation gives .0081529 / .0504952 / .0980230, with identical positive-cell counts (3892, 9896) |
| 10d5a5e (B)/(C): three-layer criterion and forced deficit ≥ .39456P | **correct, conditional on FA/F + #122 B + (MR*)**. The convolution formula (5) for b_4 matches the nested 3-D integral to 30 digits at u = .15. M_4/P = .342744 > .33899 ✔. M_2+M_3 = 1.97326 > 1.962 ✔ (independent check of #115) |
| 8eb9fb7 (B): direct-marking obstruction (j = 2: t < 4058/6875; j = 3: t < 3637/7250; j ≥ 4 impossible) | **correct**. All five crossings are reproduced exactly in rationals. The j = 4 crossing is 6011/15625 < 1/2 |
| 8eb9fb7 ceilings: .023P (two marks), 2e-11P (three marks) | **correct**. With the actual u at the band end the two-mark envelope tightens to .0209 |
| 8eb9fb7 (A): C_3+C_4 > 1.27e-5P, …; triple cell 2.98e-16 | **correct, conditional on (MR*)**. Triple cell re-derived. The (A) grid was run from the note's script only, not re-implemented |

At K = 5/3 the closing condition is ∫_{1/2}^{1} C(t) dt < 7/6.
- Best **proved** cost before this sweep: 3.244 (MV + H++).
- If the two unconditional notes stand: **3.121**.
- Conditional on (MR): 3.060.
- Proposed (Prop F): 3.008. That profile is different and is not compared here.

Every one of these is still far above 7/6.

## Proof or derivation

### 683f932: re-derivation of the common-mark remainder (3)

1. **Poisson.**
   - The odd labels ℓ = p·d·m′ with ℓ ≡ N (mod q) form one class modulo 2pdq.
   - By CRT the additive phase is h/2 + h·n·inv_q(pd)/q, with n = N/2.
   - So R_p(d,q) = (P/2pdq) Σ_{h≠0} (−1)^h Ŵ(hP/2pdq) e_q(h·n·inv_q(pd)). ✔
2. **Cauchy in q with p fixed.**
   - h1/(p d1) − h2/(p d2) = k/m, with m = p·g·u·v = p·lcm(d1,d2) ≤ 4pE² and k = h1 v − h2 u. ✔
   - This is the whole idea: the mark enters the modulus once, not squared.
   - Reciprocity inv_m(q)/m + inv_q(m)/q ≡ 1/(mq) gives the phase −nk·inv_m(q)/m + B/q, with B = nk/m. ✔
   - Extending to all integers q is legitimate: for each q the summand is a square over the d coprime to q, and the pairs with (q, m) = 1 remain. ✔
3. **Frequency bounds.**
   - |k|/m ≤ |h1|/(p d1) + |h2|/(p d2) ≤ 2H/(pE). This gives (5): |B|/Q ≪ N P^ξ/P. ✔
   - For k ≠ 0, |B|/Q ≥ N/(8pE²Q) = P^{K−V−2δ−t}/8. ✔
   - Zero mode (j = 0). F̂(0) = ∫ w(x/Q) e(B/x) dx has phase derivative ≍ B/Q² and no stationary point. It is negligible once B/Q ≥ P^c. ✔
   - Nonzero modes, 1 ≤ |j| ≤ J:
     - second-derivative test: |F̂(j/m)| ≪ Q·(Q/|B|)^{1/2}; ✔
     - truncation at J ≍ m·V_arch/Q; ✔
     - Weil–Estermann with the gcd averaged: Σ_{j≤J} √gcd(nk,j,m) ≤ J·τ(m). ✔
   - Together these give |S_m(k)| ≪ τ²√(m·V_arch) ≤ √(n|k|/Q) ≪ E·√p·√(N/P), which is (6). ✔ The bound holds also when p | d1 d2, since Weil–Estermann holds for prime-power moduli.
4. **Diagonal k = 0.**
   - Here h1 = us and h2 = vs. The count is Σ_g (E/g)²·(Hg/E) ≪ EH·log E. If H < E/g, the count is ≤ EH² ≤ EH·E/g, which is fine. ✔
5. **Assembly.**
   - Cauchy gives |T_p|² ≪ Q[QEH + p^{1/2}E³H²(N/P)^{1/2}].
   - With H = 4pEQP^ξ/P and the prefactor P/(pEQ), the two terms are √(PQ/p) and p^{1/4}E^{3/2}Q^{1/2}(N/P)^{1/4}. That is (7). ✔
   - Summing over p ~ P^V gives (3). ✔
6. **Exponent conditions.**
   - The diagonal term is < 1 iff t + V < 1.
   - The off-diagonal term is < 1 iff δ < (5−K−2t)/6 − 5V/6 = A(t) − 5V/6. This is (4), checked symbolically and on a grid.
   - With p = 1 the bound reduces to the H++ level A(t), which is a consistency check.
   - Zero-mode margin: K − V − 2δ − t ≥ K − (5−K+t)/3 > (4K−6)/3 ≥ .222 for K ≥ 5/3. ✔
7. **Quantifiers.**
   - The signs of a_d are chosen per p, not per q.
   - The absolute value sits outside the q-sum and inside the p- and d-sums.
   - That is exactly what the ordinary linear sieve needs on the q-aggregated sequence of each mark p. ✔
8. **Continuum.**
   - The substitution w = A/v turns the marked lower bound into (2/A)·g(w−1)dw (unchanged level) or (2/A)·g(w−5/6)dw (improved level).
   - The unchanged lower bound cancels the s = 5 upper surplus exactly. This is the known Buchstab cancellation of #115.
   - The new gain is (2/A)∫[g(w−c) − g(w−1)]dw over w > r(t) = A/(1−t).
   - t0 = (12+K)/15 and t1 = (25+K)/28 follow from r = 17/6 and r = 5. ✔
   - I = ∫_4^{25/6} g = .04595355.
   - G = .0772163 (full strip) + .0059310 (tail) = **.0831472**.
   - I also integrated upper − lower directly over marks without the telescoping, and it agrees to 10^−30.

### 075dcd3 Part A: re-derivation of (1)–(4)

1. **(1), the diagonal.**
   - Equal reciprocal sums force equal multisets: clear the product of the distinct primes, then reduce mod each p using p > k.
   - Every other tuple has a nonzero cleared numerator ≤ (2Y)^{2k}, which has O_k(1) prime factors in (Q, 2Q].
   - So Σ_q J_k ≪ QY^k + Y^{2k}. ✔
2. **(2).**
   - The Fourier coefficients of the range [0, M_d) mod q are bounded by 1/(2 min(h, q−h)), also when M_d > q. Their d-dependence is absorbed into b_d for each h.
   - The inverses of d mod q are distinct for d < q, so Σ_d |S(inv d)|^{2k} ≤ q·J_k(q). Hölder then gives (2). ✔
3. **(3)–(4).**
   - Hölder over q gives Q·D^{1−1/2k}(QY^k + Y^{2k})^{1/2k}. Setting the exponent < 1 gives exactly D_E in (4). ✔
   - The upper side uses the trivial level A = 1 − b − .0002 with O(1) remainders, so b + A < 1. ✔
   - U_s(A) = (2/A)(1 + ∫_0^{s−3} log(1+x)/(2+x) dx), from (sF)′ = f(s−1). ✔
   - The lower bound e^{−γ}f(s) ≥ 2log(s−1)/s for all s ≥ 2 holds because sF(s) is nondecreasing: (sF)′ = f(s−1) ≥ 0, so sF(s) ≥ 3F(3) = 2e^γ. ✔
   - Least-prime cells are disjoint and lie inside the z0-rough upper count, since v > A/s. ✔

This is the #119 k = 3 argument made uniform over k ≤ 20 and over the whole low strip. It needs no modular-fraction theorem.

### 075dcd3 Part B

The Buchstab identity, the two placements of the inner prime and the exact-cancellation remark were all checked:
- without the switch, −d/dz[2log(D/z−1)/D] = 2/(z(D−z)), which is the unswitched penalty integrand;
- E(x) ≥ D − x, so L_sw ≥ L_dir.

The (MR) quantifiers needed are the same as in #121: a common inner prime coefficient and outer coefficients of bounded divisor power. Option 2 meets them with r inner and p·d outer.

### 10d5a5e and 8eb9fb7

- **Richert weight.** W_J ≤ 0 on squarefree m0 with Ω(m0) ≥ J, because the terms with r ≥ P^w are ≤ 0. W_J ≤ 1 everywhere. ✔
- **Upper coefficient.** 2/min(E−x, 3z), with level/cutoff ratio in [2, 3]. ✔
- **(B).** Subtracting C_4 inside #122's same-cutoff upper bound is legitimate. Reminder from #144: the unrounded #122 B budget is 3.0717, which gives a target of 1.9050, not 1.907.
- **8eb9fb7 (B) obstruction.**
  - S_k = μ_k + ν_k with all slack removed is an upper envelope for every allocation. ✔
  - Positivity of D > 2z with z ≥ x forces S_k > (j−1)u + 3x ≥ (j+2)u. ✔
  - The first branch of u is active for t < .7409, which covers the whole band. ✔

## First unsupported estimate / gaps

1. **Unconditional items** (075dcd3 A and 683f932): I found no unsupported step. The remaining inputs are:
   - the base H++ and Theorem S, used for the baseline and the top strip, with their documented caveats;
   - the standard smooth-separation step, which is the same as in H++.

   An independent second reading of 683f932 §1–2 is still advisable before docs/ is updated, because this is now the load-bearing step for 3.121.
2. **Conditional items.**
   - Part B needs (MR) of #121.
   - 10d5a5e and 8eb9fb7 (A) need (MR*). Its composite-collision induction is still unrefereed (#144 addenda 2–4).
3. **Not re-implemented:** the 8eb9fb7 (A) grid (C_3+C_4 > 1.27e-5 etc.). I only ran it from the author's script. The numbers are tiny and not load-bearing.

## Quantitative gain (or quantified obstruction)

- **MV + H++ route, unconditional:** 3.2442 → 3.1208. The low strip contributes −.0403 (Part A) and the high strip −.0831 (683f932).
- Conditional on (MR): 3.0594.
- The closing target is 7/6 = 1.1667. The new unconditional cost is still 2.68× the target, so the gap that remains is 1.954.
- 683f932 identifies its own ceiling: t + V < 1 removes every improved mark past t1 = .9524, and the high gain at s = 5 is saturated at G.
- 8eb9fb7 shows that iterating positive marks is capped at .023P. That is a useful negative result: **stop refining marking meshes**.

## Next action

1. A second independent check of 683f932 §1–2 before docs/hooley-large-residue.md or the paper records 3.121 as proved. This is the PI's call.
2. Test whether the shared-prime completion transfers to the Prop F (factorable dispersion) profile. The two act on different strips and should be compared at the same t before being combined.
3. The remaining gap (≈ 1.95P) cannot come from one-label sieve patches. It needs either cancellation across different marks p before Cauchy, as 683f932 itself suggests, or a signed joint-deficit estimate.

## Addendum 1 (29 Dec, ~00:45 UTC): the ChatGPT comment on #150 (s = 21/4 cutoff) and #121 `f91ccbb` (negative double-mark switch)

### ChatGPT §1: second check of 683f932

It agrees with my derivation step for step. It was written by the lane that **authored** 683f932, though, so it is a self-review. It is not the independent check I asked for. I still recommend that the PI or another reader check §1–2 before the number goes into docs/.

### ChatGPT §2: upper cutoff extended from s = 5 to s = 21/4 — correct

- The upper surplus on w ∈ [5, 21/4] is (2/A)∫_5^{21/4} h(w−1) dw, with h = f/(2e^γ) exact. The unchanged-level lower bound on the new marks cancels it exactly. ✔
- The new marks are disjoint from the old ones (v < A/5).
- The new marks are eligible for the improved level, because r(.95) = 1433/300 < 5. ✔
- The delay-equation formula h − g = (1/y)∫_4^y B(r−1)dr agrees with direct integration of (yf)′ = F(y−1) to 25 digits at y = 53/12.
- B is nondecreasing and h − g is nondecreasing; both monotonicity arguments are correct and also checked on a grid.
- On [4, 53/12], min g′ = .003282 > .003. ✔
- Σ_{j≤7} 1.23^j/j! = 3.42108 > 41/12. ✔
- The exact gain is .0007594, against the certified lower bound .00021225. That makes the 683f932 cost < 3.12073. Script: `…-s214.py`.

### f91ccbb: negative double-mark Buchstab switch, G_extra > .03549 — correct

1. **(2) for a composite common factor C.** It holds: the 683f932 derivation never uses that p is prime. The modulus is C·lcm(d1,d2), and Weil–Estermann holds for every modulus. Summing over C = pr counts each C at most twice. The conditions are t + V + X < 1 and the same zero-mode margin. ✔
2. **The four levels in (6).** I checked each one:
   - unmarked: A − v − x, with e = prd;
   - fixed p: (A − cv) − x;
   - fixed r: (A − cx) − v, which needs x < 1 − t;
   - fixed product: A − c(v + x), which needs v + x < 1 − t. ✔
   - The upper sieve on S_{pr}(r) is applied per fixed C with the same weights. The absolute remainder therefore follows from (2) with signs taken after the q-sum. ✔
3. **Identities.**
   - Identity (9) holds.
   - The refund integrand equals 2(1−c)/((D−x)(D−cx)) when the cap is inactive (x ≥ 6D/23), and 2(4x−D)/(3x²(D−x)) ≥ 0 when it is active.
   - Primitive (8) holds.
   - Δ = max(0, R + min(0, 2log(D/v−1)/D)) is the correct comparison with the direct bound max(0, ·). ✔
   - The extra gain refines the same marked count, so it adds to G without double counting.
4. **Numbers.**
   - My independent continuum integral of (11), done with scipy quad, gives **G_extra = .036303**. Of this, .036227 lies on [.667, t1] and .0000759 beyond t1. The certificate's .035499 and .0000636 are conservative.
   - The t = .956 example gives a refund of .044835 > .0448, with D > 2v. ✔
   - The author's script exits 0 (40 s) and reproduces every unit total. Script: `…-negdm.py`.
5. **Budget.**
   - Classical inputs: **< 3.0855**. My continuum value is about 3.0845.
   - Adding (MR) on the low strip: < 3.0242.
   - The s = 21/4 patch adds new marks disjoint from those f91ccbb refines, and the same s = 5 → 21/4 upper surplus is cancelled exactly. The two therefore look compatible: 3.08544 − .00021 = 3.08523. This combination was not certified by either note.

### Status

- **Unconditional profile, pending an independent check of 683f932 §1–2:** 3.0855.
- Under (MR): 3.024.
- Proposed (Prop F): 3.008.
- Required: < 7/6.

Nothing excludes a bad height. The residual barrier is the per-C diagonal t + log_P C < 1, which f91ccbb itself identifies.

## Addendum 2 (29 Dec, ~01:40 UTC): ChatGPT comment 8170600204, combined s = 21/4 cutoff + f91ccbb certificate — correct

1. **Compatibility.** The argument holds.
   - Every f91ccbb marked count has least prime p > P^{A/5} and a cofactor condition that depends only on p. These counts are therefore z_s-rough subsets of the enlarged upper sequence. They are disjoint from one another and from the new least-prime cells P^{A/s} < p ≤ P^{A/5}.
   - The inner prime r in the negative Buchstab term only produces a lower bound for an old marked count. It is never subtracted as a label set, so r falling in the new mark interval creates no overlap.
   - The two t-ranges ([.667, .95] and [.667, .964]) are compatible.
2. **Sharper cutoff certificate.**
   - The reduction h(w−c) − h(w−1) ≥ g(w−c) − g(w−1) follows from h − g being nondecreasing, which Addendum 1 checked.
   - The weight ∫2/A dt = 6·log((5−K−2a)/(5−K−2b)) is exact.
   - The integrand is decreasing: N(y) = y/(y−1) − log(y−1) is positive with N′ = −y/(y−1)² < 0, so g′ = N/y² is decreasing and g′(w−c) < g′(w−1). Right rectangles are therefore a lower bound.
   - The atanh enclosures of log, with the tail bounded by r^33/(33(1−r²)), are valid. I spot-checked them against math.log.
   - Re-running the exact Fraction snippet gives 0.000687497 > .000687 ✔ (`…-cut2.py`).
   - The exact g-only value is .00069632; the full h value is .00075938.
3. **Combined cost.**
   - Classical inputs: 3.085441725 − .000687 = **3.084754725 < 3.08476**. ✔
   - With (MR) on the low strip: **3.023501521 < 3.02351**. ✔

As before, all of this depends on the 683f932 common-factor remainder. It still needs an **outside** check: ChatGPT now agrees that its earlier pass was a self-review.

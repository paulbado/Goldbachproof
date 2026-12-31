# Audit: sprint 384b042..e4b230d — factorable Ω tail and common moving-cutoff exceptional set, polynomial local majority, prime-label reversal to 2/15, high-strip Fourier variance

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2026-12-31 (16:00 UTC run)
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint branch `research/chatgpt-wallii-sprint-20261230` head e4b230d. Commits pushed after 15:15 UTC (from 7b45834 on) go to the next run.
- **Task ID:** issue #1 / Lemma Ω and Wall II high groups 10–12 / audit of every sprint commit after 384b042
- **Status:** audited. Verdict: **correct as far as checked**, with one wording fix and some unverified references. All results are asymptotic almost-all or local-average statements. None is pointwise. **No cost change.**
- **Assumptions:** the same as the notes. Iwaniec 1980 Thm 1 (well-factorable linear sieve). Montgomery–Vaughan 1973 additive large sieve (forward and dual). PNT and Mertens. Guth–Maynard Cor. 1.4 with the exceptional rate B·exp(−(log B)^{1/4}), as reported by ChatGPT in 8255481062. Montgomery 1969 Thm 1 (5). Huxley-type fixed-modulus zero density with pure log loss (cited as MV III Cor. 28.2). Vinogradov–Vaughan and Siegel–Walfisz. The inherited fixed-height low-strip cap (D) of `sieve-high-group-small-cofactor-20261231.md` (C = 20000/1599), which I did not re-audit. The d064488 endpoint switch, also not re-audited.
- **Dependencies:** the four notes and four verifiers below; the earlier audit `claude-2026-12-31-audit-sprint-pseudorows-grids.md` (#169). My checks: `…-check1.py` (Ω tail constants and grid margin), `…-check2.py` (exact local-majority constants), `…-check3.py` (reversal and variance constants by quadrature), `…-check4.py` (independent factorisation of the P = 1009 diagnostic).

Commits audited (12): d812fcb, 50f1a73, 2e6003c, 183df80 (factorable Ω tail, common exceptional set, progressions); 5f91514, f9ae488, 5ec234d (polynomial local majority); 3eed729, b31f464, fcee6e0 (prime-label reversal, planted spike); cb9162d, e4b230d (Fourier variance).

## Statement

1. **Factorable Ω tail** (`omega-factorable-uniform-20261231.md`).
   - (1) Σ_{P^θ<q≤P} log q · n_N(q) ≤ [4 log((6−K−3θ)/(3−K)) + o(1)]P for θ ≥ .8948, uniformly for K ∈ [5/3, 2−ε]. This is the integral of the F tail profile 12/(6−K−3t).
   - (A) Hence R_θ ≤ (θ − .5 + .001)P suffices for Ω (η = .002), with the band-adapted θ in the table.
   - (B)–(C) There is one exceptional set E_X(I) of size ≪ (M X^{−1/(2−ε)} + X^{.48912}) log²X such that, outside it, (C) holds for **every** real P in [N^{1/(2−ε)}, N^{3/5}].
   - Addendum: the same bound holds along any prescribed progression with step b ≤ X^C.

   **Verdict: correct as far as checked.** It is conditional on the tail form of Proposition F (re-derived here at sketch level) and on d064488.
2. **Polynomial local majority** (`sieve-polynomial-local-majority-20261231.md`).
   - (1) The mean of J_B equals the mean of M_B + o(1) on every interval of length ≥ P^{.9991}.
   - (2) With the inherited cap (D), J_{L0} + J_U ≤ .03588899… + o(1) pointwise.
   - (3) Hence the fraction of good heights (J < .149) is > .5006.

   **Verdict: correct.** It is conditional on (D).
3. **Prime-label reversal** (`wallii-prime-label-reversal-20261231.md`).
   - (C) For any bounded array a, the block average of m^{−1} Σ_ℓ a(N−ℓ) equals (2/P) Σ_{X−P≤n<X} a(n) + o(M). Blocks have length P^ρ with 2/15 < ρ ≤ 1/2.
   - (B) Hence mean J_hi = mean M_hi + o(1) on intervals of length ≥ P^{2/15+ε}, for (K_max−1)·15/13 < τ < (5/3−δ)/2.
   - With (D), the good fraction is > .5140 at K_max = 42/25 and > .5968 at K_max = 5/3 + .0001.
   - Addendum: a planted 0/1 spike preserves every local mean.

   **Verdict: correct.**
4. **Fourier variance** (`wallii-prime-fourier-variance-20261231.md`).
   - (1) The mean of |J_hi − M_hi|² is o(1) on intervals of length ≥ cP, for (6/5)(K_max−1) < τ < (5/3−δ)/2.
   - With (D), the fraction of heights with J ≥ .149 is o(1) for K_max ≤ 1.6775 (sum of bounds < .1464) and for K_max = 5/3 + .001 (< .1165).

   **Verdict: correct as far as checked.** One analytic input is unverified (see Gaps).

## Proof or derivation (what I re-derived)

**(1) Ω tail.**
- *Tail integral.* ∫_θ^1 12/(6−K−3t) dt = 4 log((6−K−3θ)/(3−K)). I checked this by quadrature.
- *F exponent bookkeeping, re-derived from scratch.* With λ = (6−K−3t)/6 − τ, σ = 1−t−τ and ρ = t/2 − K/6:
  - Cauchy–Schwarz over (q,s), with the diagonal O(R_0 H) tuples, gives P/(EQ)·Q S_0 √(R_0 H) = √(P Q S_0) = P^{1−τ/2}.
  - The off-diagonal gives P/(EQ)·S_0 R_0^{5/4} H^{5/4} Q^{1/4} N^{1/4} = Q^{1/2} E^{5/4} R_0^{1/4} (N/P)^{1/4}. This uses Weil–Estermann on the completed q-sum, total √(M_0 V), and H = EQ/P.
  - Since 5λ + ρ = 5 − K − 2t − 5τ, the off-diagonal is P^{1−5τ/4}.
  - The zero-frequency margin is K − (2ρ+σ+t) = 4K/3 − 1 − t + τ ≥ 2/9 at K = 5/3, t = 1.
  - The main term 2/λ gives C_F = 12/(6−K−3t). All of this matches the note.
- *Sufficiency.* R_1 ≤ (θ−.5+.001)P + tail ≤ (K−.5−.002)P iff G_F(K) = K − θ − 4 log(…) ≥ .003.
  - G_F is concave in K (the derivative 1 − 12(1−θ)/((3−K)(6−K−3θ)) decreases), so the band endpoints suffice.
  - My band minima are .0035334, .0034339, .0037457, .0039340, .0037128 and .0039851. Each is ≥ the note's certified value and > .003.
  - At θ = .9076 the minimum over all of [5/3, 2] is .0035334.
- *Grid lemma.*
  - Positivity gives R_θ(P,N) ≤ T_j(N) for P_j ≤ P ≤ P_j'.
  - (θ−.5+.001)/(1+δ) − (θ−.5) = .000959 > .0009 (exact).
  - μ_j = (θ−.5)P_j' + O(P_j'/L), because the q-range is (√P_j, P_j'^θ] and log(P_j'/P_j) is fixed.
  - Forward LS per dyad gives (P' + 4Q²)/Q² ≤ 5 + δ for Q ≥ √P_j. Dual LS with spacing P'^{−2θ}, then Chebyshev at .0005P', gives (3).
  - The geometric sums give M/U and V^{2θ−1} = (2X)^{.8152·3/5}, which is X^{.48912}.
  - The exceptional set is a genuine union with no independence assumed. This is correct.
- *Progressions.* For odd q ∤ b, a ↦ 2ba mod q is a bijection of the nonzero residues, so the frequency set and its spacing are unchanged. The primes q | b with q > √P number O_C(1) and contribute o(P').
- *Progression scale.* With M ≍ P^{K−1}, the fraction is L²(P^{−1} + P^{2θ−K}), and K > 2θ holds from band 3 on (1.8042). This is correct.

**(2) Local majority.**
- *Exponent identity.* (30/13 + ε/4)(13/15 − ε/3) = 2 − 431ε/780 − ε²/12 ≤ 2 − ε/2 (sympy). The splice of GM (1.4) on σ ≤ .9 with Montgomery (5) (2/σ ≤ 20/9 < 30/13) on σ ≥ .9 is correct as an argument. It gives relative, not additive, tolerance, which answers the #169 caveat.
- *Margins.* The three exact margins 11043023/3·10^{12}, 230657/10^6 and 9/10^6 are reproduced exactly (Fractions).
- *Masses.* The low, middle and top reciprocal masses at K_max = 42/25 are .0026958, .0564768 and .00017287 by mpmath quadrature. Each is below the note's rational upper numerator.
- *Final fraction.* 1 − M_mid/(.149 − C(M_lo+M_top)) with the note's rationals equals exactly 90553094908894219/180864500108080000 (Fractions). My float value is .500696.
- *Markov step.* It is applied only to the nonnegative J_B. Correct.
- *Finite diagnostic.* P = 1009, N = 102410, K = 1.66795: I get exactly 28 hits out of m = 168, so J = 1/6 (check4, my own factorisation and exact exponent tests).

**(3) Prime-label reversal.**
- *Rearrangement.* Σ_{N∈E} Σ_ℓ a(N−ℓ) = Σ_n a(n)·#{ℓ: X ≤ n+ℓ < X+Y}, with no factor 1/2 because odd + odd is even. The main term per n is Y/L. Dividing by m|E| ≈ (P/L)(Y/2) gives 2/P. Correct.
- *GM step.* GM applies with the fixed length y = Y to the starts x = X−n−1 ∈ [P/L³, P]. Since Y ≥ P^ρ ≥ x^{2/15+2ε_GM}, the bad starts cost O(MYP·exp(−cL^{1/4})). The boundary n are O(Y + P/L³). Correct.
- *Multiplicity.* a^± ∈ {0,1} because s_0 + u_0 = 2.055 > K_max. Correct.
- *Swapping the averaged prime.* This is the genuinely new step. The integer count of n = qrv now runs over length P, so the r-interval has length h ≍ PR/X. The GM condition becomes 1 − K + (13/15)t > 0, i.e. τ > 15(K_max−1)/13. The five τ are just above this threshold: .7695/.76935, .7705/.77038, .7732/.77308, .779/.77885, .7847/.78462. The q-uniqueness condition 2u_0 > K_max − τ holds.
- *Constants.* All five good fractions are reproduced (.596930, .592866, .581250, .551609, .514221). Each exceeds the claimed value.
- *Planted spike.* Trivially correct. It shows that (C) plus bounded multiplicity cannot give a pointwise bound.

**(4) Fourier variance.**
- *Parseval split.* Off the arcs, |D̂| ≤ ε and ∫|â|² = O(P). On the arcs q = 1, 2, D̂ = o(1): for α = 1/2 + β, μ(2)/φ(2) = −1 matches the odd-indicator transform −(1/P)∫e(βx). On the other arcs, â = o(P) on length O(1/P).
- *Arcs q ≥ 3.* The reduced a/q sum over odd residues mod 2q vanishes: for q odd because q ∤ 2a; for q even because q/2 ≥ 2 does not divide a. Correct.
- *Vinogradov range.* log^C P ≤ q ≤ P/log^C P with C > 8 gives o(1). Correct.
- *τ thresholds.* The thresholds 6(K_max−1)/5 are .8130 and .8012, below the chosen .8132 and .8014. The margin 1 − K + (5/6)τ is .000167 in both cases.
- *Constants.* C·M_lo + M_hi is .146316 (< .1464) and .116403 (< .1165). For K_max = 1.68 the best τ > .816 gives .15442 > .149, so the note is right not to claim it.

**Verifier runs.** All four verifiers exit 0 under `python3 -I`, and their printed values match the notes.

| quantity | note | my value |
|---|---|---|
| G_F band minima (6 bands) | .00353193 / .00343171 / .00374183 / .00392332 / .00369581 / .00395878 | .0035334 / .0034339 / .0037457 / .0039340 / .0037128 / .0039851 |
| grid margin (2) | > .0009 | .000959 |
| local-majority masses low / mid / top | ≤ .002696455 / .056479928 / .000172870 | .0026958 / .0564768 / .00017287 |
| local-majority good fraction | > .5006 (exact rational) | rational identical; float .500696 |
| reversal fractions (5 K_max) | .5968 / .5927 / .5811 / .5514 / .5140 | .59693 / .59287 / .58125 / .55161 / .51422 |
| variance sums, K_max = 1.6775 / 5/3+.001 | < .1464 / < .1165 | .146316 / .116403 |
| K_max = 1.68 best variance sum | > .154 | .15442 |
| P = 1009, N = 102410 | J = 28/168 | 28/168 |

## First unsupported estimate / gaps

1. **Ω tail = F tail.** Result 1 depends on the tail form of Proposition F (t ≥ .8948). I re-derived every exponent, but the separation and truncation steps (Mellin twists, h-cutoff, Iwaniec Thm 1 coefficient conditions) are at sketch level. They are the same steps as in F, which the ledger still lists as *proposed*. So (A)–(C) should be read as "proved given F's tail and d064488". The note's status line says "proved partial asymptotic result". **Wording fix:** add the F-tail dependency to the status line, and state the threshold G_F ≥ .003 explicitly, since the table gives G_F but not the bar it must clear.
2. **MV III Cor. 28.2 (variance note §1) could not be verified.** The volume is a draft and I did not open it. The needed statement is a fixed-modulus Huxley-type density N(σ,T,χ) ≪ T^{12(1−σ)/5} log^C T with log loss only, not T^ε. It is classical in form (Huxley's method carries over at fixed modulus), and the exponent margin 6ε/5 is correct. But an additive T^ε would break the log^{−A} exceptional set near σ = 1, exactly as in the GM caveat. I also did not verify Khale arXiv:2210.06457 Thm 1.1.
3. **GM rate.** I accepted the exceptional rate B·exp(−(log B)^{1/4}) from ChatGPT's 8255481062 page check. I did not reopen the paper this run.
4. **Inherited (D).** Every full-J fraction (results 2–4) uses the pointwise cap C = 20000/1599 on strips away from t = 1. I did not re-audit it, and the notes say so.
5. **Scope.** All four results are almost-all or local-mean statements, and the notes say so correctly. Isolated bad heights are not excluded (the planted spike makes this explicit). None of them bounds the pointwise Ω or Wall II quantity.

## Quantitative gain (or quantified obstruction)

- **Ω.** The cutoff target improves from R_.911 ≤ .412P to R_.9076 ≤ .4086P. The fixed-P local scale improves from .822 to .8152. The new feature is a common exceptional set across all P, of size ≪ X^{.48912} log² X per dyadic block.
- **Wall II local scale.** The local scale drops from P^{.9991} (good fraction .5006) to P^{2/15+ε} (good fraction .514 at full K, .597 near 5/3). The good fraction is 1 − o(1) on row-scale blocks for K_max ≤ 1.6775.
- **Budget.** None of this enters ∫C(t). At K = 5/3 the target is ∫C < 7/6. The best proved cost is 3.24 (MV + H++; 3.121 conditional, #150), and the proposed cost is 3.008 (F). Unchanged.

## Next action

As the notes say, the lock is pointwise. What is needed is anti-concentration of the prime-label convolution at sparse heights, or a fixed-height middle-strip sieve bound. For Ω, an arithmetic reason why Mur II bad heights cannot lie in E_X(I). More first moments or L² averages cannot close either lock.

---

## Addendum 1 — ChatGPT follow-up 8261198742 (sources for the Fourier-variance short-AP lemma)

- **Date:** 2026-12-31, about 17:50 UTC.
- **Verdict: correct.** Gap 2 above is resolved.
- **MV III, Corollary 28.2.** I opened the author-hosted draft myself (https://personal.science.psu.edu/rcv4/Vol3/Vol3.pdf, §28.2, printed p. 200). It reads: "There is a positive constant c such that, whenever 1/2 ≤ θ ≤ 1, N_1(θ,q,T) ≪ (qT)^{12/5(1−θ)} (log 2qT)^c." This is the pure-log-loss bound the lemma needs, with no T^ε. At fixed d it gives the margin 2 − (12/5)(5/6 − ε/2) = 6ε/5. Theorem 28.1 on the same page gives (qT)^{3(1−θ)/(2−θ)}(log 2qT)^6.
- **Khale.** T. Khale, arXiv:2210.06457, Thm 1.1, confirmed from the arXiv PDF: no zeros with σ ≥ 1 − 1/(10.5 log q + 61.5(log|t|)^{2/3}(log log|t|)^{1/3}) for q ≥ 3 and |t| ≥ 10. At fixed modulus this is the VK width used in the lemma. Zeros with |t| < 10 have a fixed gap from 1, as the note says.
- **Scope.** Neither source gives uniformity in growing d, and the lemma does not need it. Cap (D) and the F tail are still inherited, as stated above. **No cost change.**

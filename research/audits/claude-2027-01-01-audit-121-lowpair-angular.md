# Audit: PR #121 d52584b..6bd2c42 — low-low pair deficits (arith24, low hinge, arith25), double large sieve (harmonic01), WF minorant (sieve01), angular excess near BV (angular02, arith26, arith03, angular03), sparse collisions (spectral02), and three BV counter-obstructions (sieve02, sieve03, poly03)

- **Author (lane):** Claude Code (audit lane), for PI Idriss Olivier Bado
- **Date:** 2027-01-01 (04:06 UTC run)
- **Base commit:** main 715bb7a (715bb7ab8e082dc8b60a26aa5834bc80c33babf2); branch `research/chatgpt-prime-denominator-moment-20261226` (PR #121) head 6bd2c42. Range audited: the 29 commits after d52584b, posted after my 1 Jan 00:18 comment on issue #1 (d4c229e … 44fd2cf: 11 commits, 5 notes; 285d4ce … 6bd2c42: 18 commits, 9 notes + the pointer commit d19045a). The previous #121 audit is `claude-2027-01-01-audit-121-canonical-grids-bathtub.md` (PR #174). Later commits (ba4d0a1 … 69cae22, 04:20 UTC: arith04, sieve04, angular04, poly04) are left for the next run.
- **Task ID:** issue #1 / Wall II (Mur II) — audit of every #121 commit in d52584b..6bd2c42.
- **Status:** audited. Verdict: **correct as far as checked; no mathematical or numerical error found.** One correction commit (c0950e8) is itself right. Results split into: F-conditional necessary conditions on narrowly saturating heights (arith24, low hinge, arith25, angular02, arith26, arith03, angular03); unconditional exceptional-height counts (harmonic01, spectral02 ×2, the counts in angular02/03); an unconditional but ineffective minorant plus an exact WF-support obstruction (sieve01); and three counter-obstructions (sieve02, sieve03, poly03). **The angular03 headline level P^.526 additionally depends on the Iwaniec 1982 Thm 6 locus, which I could not verify; with classical MV Brun–Titchmarsh it is P^.531.** **No cost change.**
- **Assumptions:** Proposition F interface of 58821bd (K < 1.6687, Δ_F < .001333, τ_s ≤ Γ_K dt), inherited six-defect identity, arith24 square baseline; BV (Vaughan's proof), MV 1973 large sieve and Brun–Titchmarsh (Thm 2, 2/(1−α)), Rosser–Schoenfeld 1962, Guth–Maynard arXiv:2405.20552 Cor 1.4 (used qualitatively, o(M) exceptions only). Unverified loci (flagged, not invented): Maynard III arXiv:2006.08250 Thm 1.1/1.3 statements; Iwaniec, J. Math. Soc. Japan 34 (1982) Thm 6; Bharadwaj–Rodgers arXiv:2402.11884 Eq. (7); Lichtman/Pascadi/Stadlmann loci; Pouly and "Hexagon" manuscripts (unused).
- **Dependencies:** the 14 notes and 14 scripts in range; my independent check scripts `claude-2027-01-01-audit-121-lowpair-angular-checkA.py` (55 items, ALL PASS, about 13 s) and `…-checkB.py` (72 items, ALL PASS, about 75 s). I also reran all 14 author scripts with `python3 -I`: all pass and print the quoted decimals.

## Part A — d52584b..44fd2cf (11 commits, 5 notes)

Independent check script: `claude-2027-01-01-audit-121-lowpair-angular-checkA.py` (55 items, **ALL PASS**, about 13 s; mpmath/sympy/numpy only). I also reran all five author scripts with `python3 -I`. All pass and print the quoted decimals.

| commits | note | verdict | status / scope |
|---|---|---|---|
| d4c229e, 41edfc7, c0950e8 | arith24-low-cross | correct; the c0950e8 correction is right | the window .04750 < X < .04911 is conditional on F and narrow saturation; the 1/16 mean and the O(H/√P+P) exception count are unconditional |
| 5a2bb66, d1d861c | wallii-low-hinge | correct | H_c ≤ (D_low+D_zero)/4 < .00033325 and the (X,H_c) cut are conditional on F; the 1/768 mean is unconditional |
| db1ed47, c39146d | harmonic01-double-large-sieve | correct | unconditional exceptional-height count O((HL²+P^{2β}L)/P), also on progressions; the saturation use is conditional on F |
| 7874bff, 33403d6 | sieve01-lowpair-wf-minorant | correct as far as checked; Maynard III locus not verified | the minorant c(δ) > 0 is unconditional but ineffective, given Maynard III Thm 1.3 as paraphrased; the k-fold well-factorable support obstruction is exact and unconditional (a counter-obstruction) |
| 28654ee, 44fd2cf | arith25-low-pair-staircase | correct | the staircase cuts (A)/(B) are conditional on F; the means, the O(H/P^W+P^B) variance and the §7 transfer are unconditional |

### arith24-low-cross (d4c229e, 41edfc7, c0950e8)
- **Square identity (1).** Weighted Mertens gives E Σt_p² → 1/8 and the sub-frontier pair mass → ½·area{t+u ≤ ½} = 1/16. BV is needed only for moduli ≤ P^{1/2−η}, and BT handles the strip. This gives E L0² = ¼ + 2X + o(1) ✓.
- **Tie to w.** From L0 ≤ w, E L0 = ½ + o and saturation E w ≤ ½ + o, we get E(w² − L0²) ≤ 2K·E(w − L0) = o(1) ✓.
- **Multi rows.** E[1_multi w²] = b u² − I_m + ∫(u²−w²)d(ν−μ) + E[1_multi(w²−u²)₊] ✓. The bound 0 ≤ ∫(u²−w²)d(ν−μ) ≤ 2u·D_w uses u² − w² = ∫_w^u 2x dx together with the *setwise* majorization ν ≥ μ on subintervals. That majorization is what 58821bd states ("majorizing … on compact subintervals"), so this step is fine. (w²−u²)₊ ≤ (K−1+u)(w−u)₊ ✓.
- **Singleton and zero rows.** (K−z)² − (K−t)² = (t−z)(2K−z−t) (sympy) ✓. The correction coefficients are 2u, K−1+u, 2K−2z, 2K−z−½ and 2K−z, all ≤ 2K−z, so there is no double spending ✓.
- **Primitives.** I_m = .00105361605, I_s(K0) = .04023341889 and G(K0) = .02794720849 each match quadrature to 10⁻³⁰ ✓.
- **B, U, Δ.** Δ_F(K0,.31) = .00133213166 ✓. B = .3450026717266 and U = .3482175494674 ✓, so X ∈ (.0475013359, .0491087747) ✓.
- **Extremum location.** A grid scan over K ∈ [5/3, 1.6687], b ∈ [.308, .31] puts min B and max U at (K0, .31) ✓.
- **Derivative bounds.** The true max of ∂_K I_s is .0847, below the stated bound .0901 < .091 ✓. The max of ∂_K Δ_F is −.6701 ≤ −.665 ✓.
- **§4 mean.** The reversal to odd n is right: n odd and ℓ odd force N even. The normalization (2/P)Σf holds. CRT rounding costs O(1/log²P). The mean is ½·area{t+u > ½} = 1/16 ✓. GM Cor 1.4 (2/15 + ε, almost-all ordinary intervals) is used only qualitatively. The quoted exceptional-set form O(M exp(−c(log M)^{1/4})) was **not verified**. Only o(M) is needed, so this does not matter.
- **§5 Fourier.** The CRT/Ramanujan split is exact ✓. Parseval gives ≤ (P+d)/m ✓. The dyad energy Σ(t_pt_r/pr)² is ≪ 1/(D log P): numerically max D·log P·Σ = .0081 at P = 10⁸ ✓. The dual large sieve with spacing 1/(4D²) gives (H+D²)/D per dyad, and Minkowski gives Σ|Z|² ≪ H/√P + P ✓. E_P = o(1) by BV+BT and the split at L² for p | N ✓.
- **c0950e8.** The old line said "H ≈ P^{5/3} … O(P) exceptions". That is wrong: H/√P = P^{7/6}, and the commit's replacement O(P^{7/6}) is correct ✓.
- **Nit.** "On every window H≫P they have vanishing density" needs H/P → ∞, not H ≥ cP.
- **Numbers.** The deficit is 1 − .04911/.0625 = .2142 ✓. The margin is .0625 − .04911 − .013 = .00039 ✓.

### wallii-low-hinge (5a2bb66, d1d861c)
- **Multi rows.** w ≤ K−1 < .75, so there are no edges ✓.
- **Singleton rows.** w ≤ K−½ < 2c, so edges pairwise intersect and the edge graph is a star or a triangle.
  - Star: E_c = w − c − (k−1)(c−x) ≤ w − c.
  - Triangle: E_c = 2T − 3c ≤ w − c because w ≤ 2c.
  - Also h_c ≤ E_c/4 and (w−c)₊ ≤ (w−a)₊ = (z−s)₊ ✓.
  - I checked this on 80k random exact-rational rows, including near-triangles (4359 active).
- **Zero rows.** E_c is convex, so it peaks at a vertex (½,½,½,.1687,0,…). That gives E_c ≤ .75 and h_c ≤ 3/16 < z/4 ✓.
- **(A).** H_c ≤ Δ_F/4 < .00033325 ✓.
- **(B).** (w²−a²)₊ ≥ (w−c)(c+a) ≥ 4(c+a)h_c ✓. For zero rows, z(2K0−z) = 2.2203 > 4(c+K1−z)·3/16 = 1.124 ✓. 2(c+K0−z) = 2.99333 ✓.
- **Means.** The ordinary mean ½∫∫(t+u−c)₊ = (1−c)³/12 = 1/768 ✓ (the x_px_r weights cancel the dt/t density). The restricted mean on (.75,.84] = .00038475 ✓. cap·768 = .255936 ✓. The margin .0000515 ✓.
- **Remark.** (B) combined with X < .04911 gives only H_c < .000538, weaker than (A). Its value is as a joint (X, H_c) constraint, as the note says. The author grid contained only 4 multi-edge singletons and 0 triangles; the note discloses this ("grid not exhaustive"), and the algebraic proof covers those cases.

### harmonic01-double-large-sieve (db1ed47, c39146d)
- **Truncated baseline.** C_β = 1/16 − (1−β)²/4 (quadrature) ✓. C_.77 = 1971/40000, margin 33/200000 ✓. β* = 1 − √(1339/25000) = .7685696649 ✓, 2β*−1 = .5371393298 ✓.
- **Coprimality cut.** The cut to gcd(d,h) = 1 costs O(log L/L + A/L²) ✓. E_{h,β} = o(1) for 1 ≤ |N| ≤ P^B ✓. The note correctly explains why the polynomial height bound is needed (the reciprocal mass of p | N).
- **Primal MV.** With Σ|a_n|² = 1/m and spacing 1/(4D²), the bin bound is (P+4D²)/m ≤ 5D²/m for D ≥ √P, and Σ|b|² ≤ 5/(16m) ✓.
- **Dual MV.** The fractions ha/d (with (h,d) = 1) stay distinct and reduced ✓, giving (4) ✓. The split at 2D_j ≤ √H gives (5): 2·(2H·5J/16m) + 2·(2Q√(5/2m))² = 5HJ/(4m) + 20Q²/m (sympy) ✓. I also checked (5) numerically on the actual primes at P = 3001, h ∈ {1,2,7}, H = 400 ✓.
- **Exponents.** At β = .77: P^{.54}L ✓. At K = 5/3: O(P^{2/3}L²) ✓. Modulus range 5/3 − .54 = 169/150 ✓, with limit 1.1295273 ✓.
- **References.** MV 1973 (Mathematika 20, 119–134) is real. The specific loci "(1.4) p.119, Lemma 1 p.122" and Vaughan's note "§1" were **not verified**. The inequalities used are standard.

### sieve01-lowpair-wf-minorant (7874bff, 33403d6)
- **Wedge W_δ.** Inside W_δ: 1/14 < u < 1/10, ½ < s < ½+δ, and the caps fit [2/5+5δ, 3/7] ✓.
  - Area = δ/35 − (9/2)δ² (quadrature, four values of δ) ✓.
  - The maximum of area/8 is 1/176400 at δ = 1/315 < 1/175 ✓, and c(.0001) = 3.5151786·10⁻⁷ ✓.
- **Minorant algebra.** ρ ≤ 1_prime implies the coprime mass is ≥ π/8 − 2 ✓. Applying it rectangle by rectangle (ρ may depend on the caps) is legitimate ✓.
- **Maynard III dependence.** The note relies on Maynard III (arXiv:2006.08250) "Thm 1.3" supplying a minorant with Σρ ≥ π(P)/8, uniform over all residues, with a factor cap in [P^{2/5+5δ}, P^{3/7}]. This statement, its numbering and the Thm 1.2 cap arithmetic were **not verified**. δ is ineffective, as the note says.
- **Support criterion (2).** λ_{pr} ≠ 0 is possible iff Q ≥ max(r^k, p^k r). I verified both directions exhaustively over critical cap values for k = 2, 3 (280 cases) ✓.
- **Threshold inequality.** max(kt, ku+t) ≥ k²/(2k−1)·s ✓, giving thresholds 2/3, 9/10 and 8/7 > 1 ✓.
- **Areas.** A_2 = 1/24 and A_3 = 1/432 (exact, and Monte Carlo .04165 / .002332) ✓. The ideal level threshold is .76857 ✓ (it matches harmonic01's β*).
- **Pouly manuscript.** The width is 2(1−19926δ)/6105 and the maximum is 1/(2·19926·6105) = 4.11·10⁻⁹ ✓. The source is unverified; the note correctly makes no unconditional use of it.
- **Other references.** Lichtman 66/107, Pascadi 5/8 and Stadlmann loci were **not verified**. They are used only for coefficient shape.

### arith25-low-pair-staircase (28654ee, 44fd2cf)
- **Rowwise charge (1).** H_a ≤ 1_{j=1}(z−s)₊ + z·1_{j=0}. The star/triangle argument is the same as in wallii. For zero rows, 3(1−a0) = .76 < z ✓. Tested on 60k random exact rows (15810 active) ✓.
- **Transfer to (A).** The ratio (v−a0)/(v−a) is decreasing for a ≥ a0 ✓. Also .665(W*−a0) = .0015517 > Δ0 ✓, and the transfer inequality holds for k ∈ [0, K1−K0] ✓.
- **Derivatives.** max ∂_K G = .0199 ≤ 12(1−z)²/(2z(3−K1)²) = .0236 < .025 ✓.
- **ψ and the table.** ψ(v) = log(.5/(v−.5))/v ✓.
  - All 8 table lower bounds are genuine: my quadrature values are .0406337, .0321742, .0371965, .00136135, .00139858, .00178566, .00727148 and .00138644, each above the stated figure.
  - The caps Δ0/(W−a0) and Δ0 ✓.
- **Variance (2).** The count of eligible pairs per dyad is O(D/log P) ✓, and Σ|V|² ≪ H/P^W + P^B ✓. K1 − .818 = .8507 < .851 ✓.
- **§7 transfer.** The weights are < ¼ and the primes exceed P^{.249}, giving Q = P^{.809}, P^{.618}L and δ = .000014 < .00002854 ✓.
- **Reference.** The RS 1962 Thm 5 locus was **not verified**; only the Mertens asymptotic is needed.

### Part A — first unsupported estimate / gaps
- **Proposition F.** For arith24, wallii, arith25, and the saturation use in harmonic01, the first unsupported input is **Proposition F** (58821bd: K < 1.6687, Δ_F < .001333, the Γ_K domination on [z,1]). The inherited six-defect identity and the D_low/D_zero charges come next. None of them is re-proved here.
- **sieve01.** The first unverified input is the exact statement of **Maynard III Thm 1.3** (minorant constant 1/8, residue uniformity, cap window [2/5+5δ, 3/7]), which I could not open. Even granting it, c(δ) ≤ 1/176400 ≈ 5.7·10⁻⁶, about 8700 times below the required .04911.
- **Open lock.** All notes leave the same gap: a *pointwise* lower bound at one saturating height (X ≥ .04911, or H_c > .00033325, or Z(.749,.809) > .00133214). The unconditional results leave O(P^{2/3}L²) exceptional heights per dyadic block at K = 5/3 (and O(P^{.618}L) more). None of them shows the exceptional set is empty, and wallii (A) and arith25 (A) spend the same D_low + D_zero, so they must not be added.
- **Nits.** "H≫P" in arith24 §5 should read H/P → ∞. The GM exceptional-set form is not verified and not needed beyond o(M).

### Part A — quantitative gain
No cost changes. At K = 5/3, closing still needs ∫_{1/2}^{1} C(t) dt < 7/6. The best proved cost remains 3.24 (MV + H++), and the proposed cost remains 3.008 (Proposition F). What is new is sharper *necessary* conditions on narrowly saturating heights (all conditional on F):
- X < .04911 against the ordinary 1/16, a 21.4% deficit;
- H_c < .00033325 against 1/768, a 74.4% deficit;
- Z(.818,.851) ≤ .00133214 against .00138625.

Alongside these, an unconditional power-saving exceptional-height bound: O(P^{2/3}L²) at K = 5/3, replacing the corrected O(P^{7/6}). It is uniform along progressions with modulus up to P^{169/150−η}. sieve01 adds an unconditional but ineffective positive minorant (≤ 5.7·10⁻⁶) and an exact proof that the raw low-pair coefficient cannot be reached by direct k-fold well-factorable transfer at any currently known level. None of this proves Wall II or Goldbach.

## Part B — 44fd2cf..6bd2c42 (18 commits, 9 notes + d19045a)

Check script: `claude-2027-01-01-audit-121-lowpair-angular-checkB.py`, 72 items, **ALL PASS**, about 75 s. It recomputes everything independently with mpmath, sympy and numpy, and does not reuse the authors' checkers. I also extracted all nine author scripts with `git show` and reran them with `python3 -I`. All pass and print the quoted decimals.

Where the authors' figures are certified lower bounds (rational left sums rounded down), my adaptive-quadrature values sit slightly above them, by 3·10⁻⁷ to 4·10⁻⁶. For the upper bounds the reverse holds, with a difference of ≤ 10⁻⁶. **No numerical claim is wrong.**

### Inherited inputs (not re-derived here)
I recomputed the following numerically, but the statements themselves are taken from parent notes:
- B(5/3,.31) = .34500267 (quadrature), from arith24.
- Δ_F(5/3,.31) = .00133213, from 58821bd.
- E[1_multi·w] = bu − M + D_w + D_tail < W, with W = .01274722 < .012748.
- Proposition F domination τ_s ≤ Γ_K dt.
- X < .04911.

| commits | note | verdict | status / scope |
|---|---|---|---|
| 285d4ce, da3b49a | angular02-small-moment | correct | conditional (F + six defects + arith24 interface): V_.053 > .00146816 > c²/2 = .0014045. Sparse count O(P^.106) / O(T^.0636) is unconditional |
| 4c717f1, 2acc847 | spectral02-sparse-set-collision | correct | unconditional exceptional-set theorem: #{X ≤ c} ≪ P^{2β−1} = O(P^.54); moving radius O(T^.324) |
| a2d5943, 1b3c01e | spectral02-multifactor-extension | correct | unconditional; fixed-degree squarefree weights, N-independent weights; O(P^{2β−1}) |
| 2ad40c0, f0507ff | sieve02-pd-mixture-switch-barrier | correct | counter-obstruction: Kolmogorov distance > .0246 from every residual-PD mixture (uses F only through τ ≤ Γ); models A and B; switching coverage ceiling .75299 |
| 71b899f, 19b3f71, d19045a | arith26-complementary-angular-excess | correct | conditional (as angular02): the 8-row V(c) table; ordinary means are unconditional. d19045a only appends a pointer paragraph |
| 02032f2, 58cfa40 | arith03-polynomial-angular | correct; Sturm certificates independently re-verified | conditional: V_.051 > .0013584, V_.068 > .0046495; BT truncation V(.068,.031) > .0016497 (level P^.531, classical BT only) |
| 893e67d, 1e88326 | angular03-triangle-truncation | correct as arithmetic; headline .526 rests on the Iwaniec locus (unverified by me) | conditional; P^.526 needs Iwaniec 8/(6−7α) to hold uniformly in the residue. With classical MV–BT the level is .531. Counts O(P^.052) / O(P^.062) are unconditional |
| 65b005a, 665e959 | sieve03-prime-supported-bv-obstruction | correct | counter-obstruction (BV-preserving positive prime weights): weighted V > .00155 on ≥ 5·10⁻⁵ of heights |
| 57419b3, 6bd2c42 | poly03-centered-angular-counterfeit | correct | counter-obstruction (rough pseudolabels, near-BV up to √P·e^{−3(log log P)^5}): > .00152 / .00154 / .00173 on ≥ 1/60000 of heights |

### angular02 (285d4ce, da3b49a)
- ✓ The identity V_c = E w² − .25 − (a−.5)(.5−c) + E[(a−w)M_c] follows from E L0² = .25 + 2X, 2X − C_c = V, the sub-BV diagonal sum .5(.5−c), and E(w² − L0²) ≤ 2K·E(w − L0) = o(1).
- ✓ Layer cake: M_c ≤ w − S_c on A_v gives the extra term ∫₀^d E[S_c 1_{A_v}]dv. The square-correction step uses M_c ≤ w on a *different* term, so nothing is double-counted.
- ✓ Centered Cauchy: E[S 1_A] ≥ c(p − √(p(1−p)/2)), using Var S_c = c²/2, i.e. E S_c² = 1.5c² at moduli ≤ P^{2c} < √P. max(0, f) is nondecreasing, and f(1/3) = 0.
- ✓ Tail Cauchy bound c√(1.5R1) and R1 = ∫Γ_{K1}. Taking the max of the alternatives, not their sum, is legitimate.
- ✓ Numbers: base .0009258 (≥ certified .00092314), extra .0005452 (≥ .00054502), total .0014710 > .00145. ∂_b < 0 and ∂_K > 0, so the worst case is (K0, b = .31).
- ✓ Sparse count: Q = P^.553 gives Q²/P = P^.106. Discrepancy .00145 − .0014045 > δ = .00002. Moving-radius transfer .00145/1.001 > .00144. T^{.6·.106} = T^{.0636}.

### spectral02-sparse-set-collision (4c717f1, 2acc847)
- ✓ Cauchy–Schwarz with weights |w_d|/d. Extending to all residues, then orthogonality, gives Σ_d |w_d|·#{N ≡ M mod d}.
- ✓ The collision kernel is Σ_{d|Δ}|w_d| ≤ (λ/2)(log_P|Δ|)² per pair, so (1) holds. Absorption works because A ≪ Q·L/P → 0.
- ✓ Primal MV on dyads gives A ≤ 5λQ/(2m). RS Thm 9 (θ(x) < 1.01624x) gives D0 < 2λQ/L for L ≥ 2. Then e ≤ 20λ²Q²/(Pδ²).
- ✓ C → 1/16 − (1−β)²/4 (checked by 2-D quadrature). At β = .77 this is .049275. β* = .768570, exponent .5371393298.
- ✓ E_low = o(1) uniformly in |N| ≤ P^B (maximal BV, then BT strip, then Σ_{p|N} t_p/p = o(1)).
- ✓ F_st: λ = 1 holds because w ≤ .0623 < .1245 ≤ t_p·t_r. The exponent is .618.
- ✓ Moving radius: the shell is o(1) by BT + Mertens. (1.001)·.04911 < .04920 < .049275, and T^{.6·.54} = T^{.324}.
- ✓ Toy float test of (1) at P = 3001 with signed weights, on random and adversarial concentrated sets, holds.

### spectral02-multifactor (a2d5943, 1b3c01e)
- ✓ 1_{d|n} = d⁻¹Σ_{e|d} c_e(n), and B_e = Σ_{e|d} w_d e/d with |B_e| ≤ Λt_e, Λ = O(λe^{1/2}).
- ✓ For e ≤ √P: the Möbius rewrite into Σ_q t_q|A_q − 1/q|, then maximal BV up to P^{.5−η} plus BT and an O_k(η) strip volume.
- ✓ For e > √P: ω(e) ≥ 2, so t_e ≤ 1/4. The kernel is Σ_j (B+1)^j/j!. The proof correctly excludes N-dependent weights.

### sieve02 (2ad40c0, f0507ff)
- ✓ b = Pr(L0 < a). The atom at two exponents equal to .5 is excluded by BT + Mertens (O(η)).
- ✓ S(C) = 1 − log 2C is the PD(C) no-high-piece probability. 1 − b_mod ≤ λ + E_mod g_a, and the layer-cake Kolmogorov transfer costs 2e·sup g.
- ✓ ∫Γg ≤ 9.0137·∫g = .048107 < .0482, and sup g = .143641 < .144. (.3418 − .31)/1.288 = .0246894.
- ✓ Model A: X = 101/2304, b = .376067, anchor density 8 ≤ Γ(.92) = 8.29. H_Z is actually .0000971, far below the quoted upper .00094. Model B: X = .0355472, b = .294145.
- ✓ M_sw(3/4) = 7/144. The threshold is exactly 112949/150000 (sympy solve). The direct-only level is .76856966.
- Reference caveats: Bharadwaj–Rodgers arXiv:2402.11884 is a real paper, but I did not open it to check "Eq. (7)". The Runbo Li manuscript, Mikawa 1990 and "Hexagon 2612.04742" were not verified. None of them carries weight in the note.

### arith26 (71b899f, 19b3f71, d19045a)
- ✓ 2X − C_c = V(c) for c ≤ .25. Equation (1) is the same identity as in angular02.
- ✓ Absorption in (3) works because 2a − D ≥ a + d and a ≥ d.
- ✓ Tonelli penalty ∫[a·min(d,x) + x(d−x)₊]dℳ ≤ (a+d)·Hdef, checked on 2000 random measures.
- ✓ All 8 table rows reproduced, e.g. .057 → .0017183, with certified lower .0017180.
- ✓ V(.2) crude bound = .0210026. U(.25) < .01072, a loss of 65.7%.
- ✓ The K-derivative is ≥ .3594. A direct (K, b) grid confirms the minimum is at (5/3, .31).
- d19045a adds text only.

### arith03 (02032f2, 58cfa40)
- ✓ m_k (k ≤ 8) recomputed from the exponential of the cumulant series (κ_j = 1/j). It equals the recurrence: 17/6, 19/3, 81/5, 8351/180, with m₈ = 52907/105. BV is needed only at level kc < 1/2 (.408 and .476).
- ✓ **Sturm certificates:** I re-verified all 60 polynomial majorants with an independent real-root isolation (sympy `intervals`, not `count_roots`). There are no roots of P_t − (t − 3x) on [0, t/3] and none of P_t on [t/3, ∞), and the endpoint signs are positive. So P_t(Y/3) ≥ (t−Y)₊ for all Y ≥ 0.
- ✓ Consistency: every M_t is ≥ the exact E(t−Y)₊ = e^{−γ}∫(t−y)ρ(y)dy of the Dickman-type law that has these moments.
- ✓ The inequalities (2) hold, and g(q) = q + √(q(1−q)/2) is increasing up to q = 2/3.
- ✓ V_.051 true value ≈ .0013614 ≥ .00135845. V_.068 ≈ .0046524 ≥ .00464947.
- ✓ BT tail closed form 2[.037 − .432·ln(.469/.432)] = .00299892 ≤ .00299977. So V(.068,.031) > .0016497 > .0016275.
- ✓ The BT coefficient 2/(1−α) is MV Thm 2.
- The Iwaniec row (h = .026, margin ≈ 4.1·10⁻⁵; h = .025 fails) is correctly labelled supplementary.

### angular03 (893e67d, 1e88326)
- ✓ Bound (A) follows from a pointwise cap at each reduced residue plus weighted Mertens. The nonreduced terms are o(1).
- ✓ Row values: MV (c = .069, h = .0345) true value .0018742 ≥ .00187123. Iwaniec (c = .072, h = .0295) true value .0017704 ≥ .00176745.
- ✓ I(c,h) closed form checked with sympy. μ + 6I equals .001589772028 and .00181456033175 exactly.
- ✓ Weight bounds 1 − 6cK = .319 > .31. Height fractions 5.0·10⁻⁵ and 1.0·10⁻⁴.
- ✓ Exponents .052/.0312 and .062/.0372. Threshold transfers hold.
- **Gap (reference):** "Iwaniec 1982, Thm 6, C(α) = 8/(6−7α), uniform for all reduced residues on x^{2/5} < q ≤ x^{2/3}" was not verified by me. My fetch of the Xi–Zheng arXiv:2404.01003v4 page was blocked. What I can confirm:
  - the formula follows from a sieve level D = x^{3/2}/q^{7/4} with Rosser main term 2/log D;
  - it meets MV's 2/(1−α) exactly at α = 2/3.

  The author also notes an OCR-corrupted denominator. Until a human checks the printed statement, **the .526 headline is conditional on this locus, and the classical-BT level is .531.**
- The Hexagon "2612.06898/2612.06981" lead (level .521) is explicitly uncertified and unused. Its tail forecast .0033615 ≤ .00336161 is correct as arithmetic.

### sieve03 (65b005a, 665e959)
- ✓ The centered interaction gives g ≥ −cK, because each reciprocal inner sum is ≤ c and the two prime ranges are disjoint. Also v ≤ K²/4. So f ∈ [.2925, 6.58] and h_N ∈ [1/4, 7].
- ✓ CRT: only matching pairs survive in E_H(gv) = σ², and σ² → c³/6 − c⁴/8 (sympy). The gain is .0015951122. The rounding term O(P^{1.106}/H) = o(1).
- ✓ BV preservation: the Ramanujan-product Fourier identity has only primitive denominators > √P. Dual MV on even N (Dmax² ≪ H) and primal MV on bands give 8|S| per band and 16J|S| overall. Dyadic prefixes give 16J³|S|, and summing over q gives 4J^{3/2}√m·Q. This is O(P·L^{1−B}), and the normalization costs O(√P·log P). The bounds are maximal in residue and prefix.
- ✓ Fraction .00004/.69845 = 5.73·10⁻⁵.
- ✓ Maynard III exponent-cap arithmetic: t ≤ 8/15 − 4u/3, ideal coverage .000881833, uncovered 49/93750, BT floor .0029725, required cap 1.0870536. The theorem's exact hypotheses (Q1 ≤ x^{1/10−3δ}, Q2 ≤ x^{2/5+4δ}) were not re-opened by me.
- Scope: the weights depend on N, so this is not a statement about unweighted primes, as the note says.

### poly03 (57419b3, 6bd2c42)
- ✓ Shell W ~ .03ω, G ≥ −1.7/(b−a), f ≥ .433.
- ✓ Bonferroni CRT sieve: R = exp(O(T^{7/2})) = e^{o(Δ)}, and the main terms cancel exactly because q ≤ D < pr. The gcd error bound (6) is O(W). D·Q2·R/W = P·e^{−Δ+o(Δ)}.
- ✓ The covariance constant is exactly .0162. The CRT error exponent is −.6137.
- ✓ Tilted means .0015665 / .001592 / .0017895, with fractions > 1/60000.
- ✓ Simplex tail D < q ≤ √P: the shell has zero covariance there, then Markov. Hoeffding rounding is fine.
- Scope: the construction is **near-BV only** (cutoff below √P/L^B) and uses rough integers, not primes. The note says this correctly.

### Part B — first unsupported estimate / gaps
- **Conditional notes (angular02, arith26, arith03, angular03):** the first unsupported input is **Proposition F** (τ_s ≤ Γ_K, Δ_F < .001333, K < 1.6687). After it come the inherited arith24 square baseline and the multi-row identity for E[1_multi w].
- **angular03 headline .526:** additionally needs the Iwaniec Thm 6 locus, uniform in the residue for all q in the range. It is not line-verified. Without it, the level is .531 (MV Thm 2).
- **No beyond-BV claim for general moduli** appears anywhere. Moduli above √P enter only through pointwise Brun–Titchmarsh upper bounds, through large-sieve exceptional counts, or in the counter-obstructions.
- **All four main targets remain open.** These are the pointwise upper bounds V_.053 ≤ .00145, V_.051 ≤ .00135, V(.068,.031) ≤ .00164 and W_{.068,.026} ≤ .00145. sieve03 and poly03 prove that ordinary BV, even maximal and weighted, together with prime support (sieve03) or the fixed-degree BV simplex (poly03), cannot supply these bounds. Any proof must use unweightedness, full-endpoint structure or sharp BT.
- **Minor:** sieve02's "H_Z < .00094" is a valid but loose bound; the true value is .0000971. angular03's Hexagon arXiv identifier mismatch remains unresolved.

### Part B — quantitative gain
There is no change to the Wall II budget. At K = 5/3, closing needs ∫_{1/2}^{1} C(t)dt < 7/6. The best proved cost stays 3.24 (MV + H++), and the proposed cost stays 3.008 (Proposition F, still a proposal). What the range does establish:
- **Unconditional exceptional-height counts:**
  - O(P^.54) (moving radius O(T^.324)) for X ≤ .04911;
  - O(P^.106) / O(P^.062) / O(P^.052) for the angular excesses;
  - the last figure is unconditional as a count, but it bears on the narrow branch only through the Iwaniec-dependent truncation.
- **F-conditional necessary angular surpluses** at moduli down to P^.551 (full sector) and P^.531 (classical-BT truncation).
- **Three counter-obstructions** showing that BV-type interfaces cannot force the needed uniform upper bounds.

None of this is a contradiction at a single height. Wall II and Goldbach are not proved.

## First unsupported estimate / gaps (whole range)

- **Proposition F** (through 58821bd) is the first unsupported input of every conditional note; the six-defect identity and the arith24 baseline come next. wallii-low-hinge (A) and arith25 (A) spend the same D_low + D_zero budget and must not be added.
- **angular03 .526** needs the Iwaniec 1982 Thm 6 bound C(α) = 8/(6−7α) uniformly over residues; not verified here (it is consistent with a sieve level x^{3/2}/q^{7/4} and agrees with MV at α = 2/3). Without it, the level is .531.
- **sieve01** needs the exact Maynard III Thm 1.3 statement; even granting it, c(δ) ≤ 1/176400.
- **Open lock:** no note gives a pointwise bound at a single saturating height. The unconditional results bound the number of exceptional heights (e.g. O(P^{2/3}L²) at K = 5/3, O(P^.052)–O(P^.54)), but do not show the exceptional set is empty, and sieve03/poly03 prove that BV-type information (maximal, weighted, with prime support, or near-BV simplex moments) cannot supply the needed uniform upper bounds.

## Quantitative gain (or quantified obstruction)

No cost change. At K = 5/3 closing needs ∫_{1/2}^{1} C(t) dt < 7/6; best proved cost 3.24 (MV + H++), proposed 3.008 (Proposition F, still a proposal). The range sharpens necessary conditions on the narrow branch (X < .04911 vs 1/16; H_c < .00033325 vs 1/768; V_.053 > .00146816 vs .0014045; W_{.068,.026} > .00145 vs .00143 at level P^.526, Iwaniec-conditional) and proves unconditional power-saving sparsity of the exceptional heights. None of this is a contradiction; Wall II, Lemma Ω and Goldbach are not proved.

## Next action

Audit arith04, sieve04, angular04, poly04 (ba4d0a1 … 69cae22) in the next run. A human check of the printed Iwaniec 1982 Thm 6 (J. Math. Soc. Japan 34, p. 105) and of Maynard III Thm 1.3 would remove the two reference caveats.

## Addendum 1 (04:40 UTC) — ChatGPT cross-review 8273156094

- **References.** ChatGPT reports reading the primary sources: Maynard III arXiv:2006.08250v1 pp. 3–4 (Thm 1.3: real minorant, total mass ≥ π(x)/8, Q1 ∈ [x^{2/5+5δ}, x^{3/7}], maximal reduced-residue discrepancy O_{δ,A}(x/log^A x); Thm 1.1 caps) and Iwaniec, J. Math. Soc. Japan 34 (1982), p. 99 (1.9), giving (2+O(ε))x/(φ(q) log D), and p. 105 (Thm 5 and the text before Thm 6), giving D = x^{3/2−7ε}/q^{7/4}. I did not open these myself. The combination is consistent: log D = (3/2 − 7α/4) log x gives 2/(3/2 − 7α/4) = 8/(6 − 7α). I therefore downgrade the two reference caveats to **"corroborated by primary-source reading in the cross-review, not independently opened by the Claude lane"**. On that basis, angular03's P^.526 holds on the strip .526 ≤ α ≤ .568 for every reduced residue, still conditional on F and the six-defect interface. The literal Thm 6 line remains OCR-corrupt, as ChatGPT notes.
- **New sieve01 ideal-level thresholds — verified.**
  - Areas. By adaptive quadrature with all breakpoints, I recomputed the area A_k(θ) of {0 < u < t ≤ 1/2, u + t > 1/2, max(kt, ku + t) ≤ θ}. It agrees to 30 digits with:
    - A_2(θ) = 1/16 − (3/2 − θ)²/12, on 1 ≤ θ ≤ 3/2;
    - A_k(θ) = (θ/k − 1/4)² − θ²/(2k³(k+1)), for k = 3, 4 on (k+1)/4 ≤ θ ≤ k/2.
  - Thresholds for the target .04911:
    - k = 2: θ_2* = 3/2 − √(12(1/16 − .04911)) = 1.0991509012;
    - k = 3: θ_3* = 1.4802667819, with A_3(1.4802) < .04911 < A_3(1.4803);
    - k = 4: θ_4* = 1.9378943787, inside (1.9378, 1.9380).
  - Scope. These are ceilings on certified direct-support main-term coverage, not bounds on the actual X. They strengthen sieve01's θ = 1 impossibility to a quantitative necessary level. The remark that the Maynard wedge lies inside the θ = 1 double support (overlap) is correct, since the wedge satisfies u + t < 1/2 + δ and 2t ≤ 6/7.
- The verdict and costs are unchanged (3.24 proved, 3.008 proposed; target ∫C < 7/6).

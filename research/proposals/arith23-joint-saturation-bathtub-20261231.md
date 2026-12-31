# Mur II — partitioned common deficit and convex mark loading: >.4094 on the old grid windows, >.6006 on wider windows

- Author/lane: ChatGPT arithmetic/combinatorics, PI Idriss Olivier Bado; 31 Dec 2026, 23 UTC cycle.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; PR #121 head 213d699ac86c5d27222338a506e52fd47d2a62cf; sprint head 45b4d5b9b5776c5203d4f99dffae6b6014c9e7bb; issue #1 latest 8264629442, Claude #172/#173 read (predate the new calculations).
- Task: issue #1 / genuine single-height joint saturation grids, avoiding the generic recurrence route already obstructed.
- Status: proved new **conditional necessary quantitative constraints**, with unconditional ordinary-height means. No proof of F, pointwise upper, effective threshold, Mur II, Omega or Goldbach.
- Dependencies: 58821bd7447dd4485e1631a2b5163cb5086c272e (conditional F local block domination, six-defect identity, Xi triple envelope, arbitrary-subset switched cap and harmonic shape); sieve-marked-singleton-frontier-20261231.md (prior .0616 mark sector, same BV marginal); b75b595cf8ef9f09baf2461acdd146415b748937 (canonical cut losses, genuine grid removal and ordinary means). No independent actual-row PD law, no AP extension or assumption of independence. The generic-grid constructions 13b1601, eab90cc8 remain valid and are not re-attacked here.
- Primary proof reading: Lieb–Loss, *Analysis*, §1.14 p.28 (Bathtub principle), [primary scanned book](https://fs.namln.org/Lieb%2C%20Loss%2C%20Analysis.pdf#page=47), reopened precise theorem; our one-dimensional inequality proved directly, no abstract compactness needed. R. C. Vaughan, [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), (1)–(4) and Theorem 1, maximal residue, reopened; endpoint strip handled by BT exactly as the prior marked-singleton note. Kővári–Sós–Turán (1954), [primary source pp.50–57](https://real.mtak.hu/110431/1/cm3110.pdf), packing proof already rederived in b75b595c and reused below with explicit positive margins. No paid call, rerun, workflow or main change.

## 1. Statement and common assumptions

Use the same genuine rows n=N−ell, ell odd prime≤P, m=pi(P)−1, K=log_P N, j=# DISTINCT high primes sqrt(P)<q≤P dividing n, s=sum of their exponents, w=log_P(n/product of high primes). Assume an asymptotically saturating sequence with Es≥K−.5−o(1) and limsup b≤.31, b=Pr(j≥2). Under the inherited *conditional* F and other inputs in 58821bd, every limiting point has K∈[5/3,1.6687], b>.308, c=Pr(j=3)≤.2062+σ(K−5/3), σ=.209/(3*.5923−1.6687). The six nonnegative defects D_w,D_tail,D_H,D_cap,D_low,D_zero sum to ≤Δ_F(K,b)<.001333 where ∂_b Δ=K−u−z, ∂_K Δ≤−.665, u=.072,z=.92. No bounds asserted for unrestricted b>.31.

For D(T_D) use the genuine exact double canonical rows of b75b595c, with .0004≤w≤.147, all 12 cofactor marks >P^(4e−22), residual d≤P^.003675, longer high prime≤P^T_D. For S(a,T_S), exact singletons with unique high prime exponent in (a,T_S]; cofactor sqrt(P)-smooth and admitting canonical middle-large split. D and S disjoint by definition of j. New same-height strict lower fractions, normalized by m:

| D(T_D) and S(a,T_S) | joint mass > | ordinary long-block mean upper | status |
|---|---:|---:|---|
| (.995), (.96,.999) — EXACT old windows | .4094 | .07453+o(1) (b75b595c) | improves old .39346 |
| (.996), (.921,.996) — wider smooth window | .6006 | .09860+o(1) | >6.09 times ordinary mean |

These fractions are covered by edge-disjoint genuine growing grids of the types in b75b595c, up to o(m). Wide-window recurrence exponents for separate D and S shapes respectively .000325 and .004, still positive. No requirement that the two types have a common right cluster or anchor, and no adding nested windows.

Further, for the exact old marked singleton sector q>P^.932, r>P^.38035, q≤P and r≤sqrt(P), unique n=qrd with d<r, improve the necessary fraction from .0616 to **>.0898**. Wider sector q>P^.9213, r>P^.375 requires **>.1239**. Ordinary means .019261686... and .023581174..., respectively. These hold simultaneously on the same narrow saturated heights as the grid constraints but marked singletons may overlap S; do not sum them without weighting or further overlap control.

## 2. Convex lower bound on the allocation cost of missing high singleton mass

Let Γ_K(t)=12/[t(6−K−3t)] on [.92,1]. Inherited F is its domination of the ALL-row high-incidence limiting measure there. Write τ for this measure, τ_s for singletons, τ_m=τ−τ_s for multi high incidence. Define missing singleton measure M=Γ dt−τ_s=(Γ dt−τ)+τ_m. This is a nonnegative measure dominated by Γdt; for ANY interval I in [.92,1],

    D_cap(I)+D_H(I)=∫_I (t−z) dM(t).

The restricted defects are additive on disjoint intervals and nonnegative; we are NOT obtaining a strip bound by subtracting independent upper bounds. From K≤K1=1.6687, Γ is increasing in t on [.92,1] (derivative of its denominator is 6−K−6t<0), and Γ≤C_max=12/(3−K1). Put A=(3−K1)/24=1/(2 C_max).

Elementary bathtub lemma: if a nonnegative measure μ supported on [a,∞) has density at most C and mass y, then ∫(x−a)dμ ≥ y²/(2C). By layer cake, for h≥0 the mass at x>a+h is ≥max(0,y−Ch); integrate over h. Applying to M|I with I=(a,T], y=M(I) yields

    D_cap(I)+D_H(I) ≥ (a−z)y + A y²,      S(a,T)=∫_I Γ_K(t)dt−y.       (1)

This is stronger than the former charge (a−z)y, including a=z. All arguments at limiting measures; no assertion that the discrete finite-P measures have exact densities. Endpoints in high intervals have zero limiting mass by the inherited F domination and endpoint control.

## 3. Joint D and S: partition D_H, not two independent full Δ debits

Set w0=.0004, W=.147, H0=2log((.5−w0)/(.5−W)); F12(r)=1−r Σ_{k=0}^{11} log(1/r)^k/k! . Define baseline

    B(K,b)=b−c−2log(.5/.4996)−H0 F12(.025)−.00001138688−H0*8192e−9.

This is the same lower baseline in b75b595c BEFORE the high/short-cofactor tail loss. It is valid by subtracting all triple rows and the short cofactor cutoff and all canonical-mark/cofactor-pattern failures, the latter bounded by the inherited arbitrary-subset switched sieve on .0004≤w≤.147. Remaining exclusions x for D are exact doubles with w>W or tmax>T_D. To make costs disjoint, assign w>W exclusions first, then high tmax>T_D with w≤W. Therefore D(T_D)≥B−x, with each w>W exclusion consuming W−u of D_tail, and each assigned tmax>T_D exclusion consuming T_D−z of D_H *at its high exponent*. Put g=min(W−u,T_D−z)>0.

**Nonoverlapping case** T_S≤T_D: all assigned high-maximum charges lie outside the S interval I=(a,T_S]. Only D_tail and D_H outside I are spent on x, and (1) spends D_cap(I)+D_H(I) on y. Thus Δ≥g x+(a−z)y+A y². For 0<λ≤g, completing the square for the y term gives

    x+y ≤ [ Δ + (λ−a+z)_+²/(4A) ]/λ.                   (2)

Hence D+S≥B+∫_I Γ_K−RHS. Substitute the affine upper bound on c. With all other constants fixed, this lower bound is decreasing in b since 1−(K−u−z)/λ<0, and increasing in K since .665/λ−σ>0 and Γ increases with K. Thus minimization is at b=.31,K0=5/3. For a=.921,T_D=T_S=.996, λ=.01723, B(K0,.31)>.101864063090314, the reference ∫_I Γ_K0>.645046112923845, and (2) costs <.146266308, proving >.6006. In particular the two exclusions are not charged twice to the same complete Δ, and the improvement for these windows includes both partition and convex cost.

**Overlapping case: the EXACT old windows** T_D=.995, a=.96, T_S=.999. Split I=I1 union I2 at T_D, with y_i=M(I_i), h_i=left endpoint−z. Of the D exclusions, x0 are assigned w>W or assigned tmax>T_S; x2 are assigned high tmax in I2. Then x2≤τ_m(I2)≤y2, as each such exact double contributes at least one actual multi incidence in I2. This is a counting inequality, not independence. The costs for x0 are disjoint from I1,I2, so

    Δ ≥ g x0 + h1 y1 + A y1² + h2 y2 + A y2²,
    x+y1+y2 ≤ x0+y1+2y2.

For λ≤min(g,h1), completing the square gives loss ≤[Δ+(2λ−h2)_+²/(4A)]/λ. Choose λ=.03847, g=h2=.075,h1=.04. The same monotonicity check in K,b applies. Total ∫_I1∪I2 Γ_K0>.34269706491852, loss<.035091294, so D+S>.4094 on EXACTLY the original windows. This compares directly with .39346 of b75b595c. In particular it is not valid to simply add the two independent estimates with one single budget, nor to count x2 as if it independently consumed Δ; the overlapping exponent mass is paid at most twice.

### Genuine grids and ordinary means for enlarged windows

For S with a=.921, cofactor exponent satisfies 2/3−o(1)≤w≤1.6687−.921=.7477<.75, so the greedy split proof of b75b595c remains valid, with both factors in [P^(5/3−T_S−.5−o(1)),P^.5]. They differ except o(m) square rows; proof unchanged by these endpoints (q high, v<P). D has fixed residual bound α=.003675, T_D=.996 gives 1−T_D−α=.000325>0, so every relevant dyad length U=P/(dR) grows polynomially, and the rough-integer error z_sieve^4 with z_sieve=P^(4e−22) remains o(U/L). For S length U=P/R exponent≥.004. The term NB0/(PR) is o(1) uniformly (for D R≫P^((K−W)/2), for S R≥P^a/2), so the same growing KST packing and shape entropy proof of b75b595c applies with r=s=floor(L^(1/3)), B0=ceil(L³), A0=ceil(L^(s+1)(log L)^s). Labels disjoint between D/S as j differs. The actual grid recurrences separately gain P^.000325 exp(−(1+o(1))k log L) and P^.004 exp(−(1+o(1))k log L) for wide windows, since each cohort separately has a positive lower fraction (e.g. x≤Δ/g<Dbase; y≤sqrt(Δ/A)<∫Γ). No new generic fixed-shape upper asserted.

As in b75b595c, unconditional ordinary mean D upper (ignore canonical mark restrictions) over even N in [P^K,2P^K+P] is

    ∫_(K−W)^(K−w0) (1/s) log(T_D/(s−T_D)) ds+o(1),

and mean S ≤ ∫_a^T_S (1−log(2(K−t)))/t dt+o(1). First integrand decreases in s on s>T_D+.5 and s<2T_D, second decreases in K and increases in t on this window. The full formulas are derived in b75b595c by counting odd integers with unique high prime factors and using PNT/reciprocal Mertens; ordinary long blocks, not uniform pointwise. Note N up to 2P^K may move K(N) by O(1/log P); fixed-scale enlargement in the counting and strict boundary margins absorb it. Left/right Riemann sums of 1000 cells respectively give wide joint mean <.09860. The old joint upper .07453 is inherited exactly. This is only a quantified gap vs ordinary heights, not a contradiction.

## 4. Improve the genuine marked-singleton fraction by a second convex penalty

Take low mark interval [a_m,.5], high cutoff T_m≥z. Denote k=# DISTINCT low primes with exponent in this interval. The *all-row* mark incidence converges to dx/x by ordinary maximal-residue BV on compact upper exponent <.5, with BT for the thin endpoint strip then limiting; r|N exceptional terms negligible, see exact proof in sieve-marked-singleton-frontier. This also licenses the measure domination of any selected subcollection of mark occurrences by dx/x, without a conditional distribution assumption.

Assume a_m>.37, g_m=z−K1+2a_m≥0, T_m+2a_m>K1, as in the choices below. Let S_h be high-singleton fraction with t>T_m, X the fraction among those carrying at least one mark. Each high singleton has at most one mark by product size. Non-high singleton rows have at most three marks since 4a_m>K1−.5. Let e be expected extra mark count beyond one on singleton rows outside S_h: E[1_{j=1,t≤T_m}(k−1)_+]. Let M_o be total mark incidence on zero and multi rows. Thus, exactly as the earlier counting bound,

    log(.5/a_m) ≤ X + 1−b−S_h + e + M_o.

The same deficit identity bounds M_o at cost g_o M_o where g_o=min(a_m−u,z a_m/K1), using D_tail and D_zero. If k≥2 marks of a lower singleton have exponents v_i≥a_m, then t+Σv_i≤K and

    z−t ≥ g_m(k−1) + Σ(v_i−a_m),

because z−K+ka_m≥g_m+(k−2)a_m≥g_m(k−1). In particular this row lies below z. All such duplicate-row mark occurrences have total mass j_dup≥(3/2)e, since k≤3. Their aggregate measure is dominated by dx/x≤dx/a_m. Apply the bathtub lemma to this mark measure at left endpoint a_m: Σ expected deviations ≥a_m j_dup²/2≥(9a_m/8)e². Hence D_low≥g_m e+B_m e², B_m=9a_m/8. This strict convex charge follows solely from the true first marginal, not a BV estimate for the product of these medium marks.

Let y=∫_(T_m)^1 Γ_K−S_h. Use (1) with a=T_m; all three charges use disjoint deficits, giving

    Δ ≥ (T_m−z)y+A y² + g_m e+B_m e² + g_o M_o.

For any fixed 0<λ≤g_o, completing both squares yields

    y+e+M_o ≤ [Δ+(λ−T_m+z)_+²/(4A)+(λ−g_m)_+²/(4 B_m)]/λ.     (3)

Then X≥log(.5/a_m)−1+b+∫_(T_m)^1 Γ_K−(3). Minimize again at (.31,5/3) by ∂_b/∂_K exactly as above (no mixing different worst K's). With a_m=.38035,T_m=.932, λ=.02015, (3) gives loss<.082936258 and X>.0898. With a_m=.375,T_m=.9213, λ=.01622 gives loss<.152168538 and X>.1239. These are separate simultaneous tests, not cumulative across overlapping windows.

Both sector definitions meet 2T_m>K1,T_m+2a_m>K1 and K1−T_m−a_m<a_m, hence q,r unique and n=qrd with d<r; exactly the same bijective product geometry as the previous .0616 result. Ordinary means equal (Σ_{P^T_m<q≤P}1/q)(Σ_{P^a_m<r≤sqrt P}1/r)+o(1)=log(1/T_m)log(.5/a_m)+o(1) by ordinary even-height congruence averaging with error O(π(P)π(sqrt P)/#even heights) on blocks much longer than P^1.5/log²P. No AP extension used, and the pointwise version is missing.

## 5. Diagnostics, source coverage, and first unsupported estimate

Exact companion arith23-joint-bathtub-20261231.py certifies all constants by rational atanh log brackets, derivative and range guards, monotone 1000-cell Riemann upper sums and rational Fenchel (completing-square) inequalities. Computed exact enclosure lower .4094698343474 (same windows), .6006438682988 (wide), means upper .0475621837293+.0510223485068=.0985845322362, marked lower .0898437592992 and .1239809180141. The ratios to means are >6.09 (wide grids), >4.66 and >5.25 (marked). Testing 1000 rational step-density moments and 4005 feasible synthetic mark rows found no violations; actual-row tests on P=1009,3001,10007 for 13 even heights per P checked 23,751 rows, 47 pre-cut overlap rows and 469 unique marked rows (no failures). The overlap test is before the canonical mark filter, so it does not require finite rows with 12 marks. Neither synthetic rows nor finite primes test F or certify the asymptotic. Lean/lake absent.

The new convex charges, and the disjoint-exponent accounting of the one common D_H, are independent of unverified new distribution estimates; they are valid **conditional on the already inherited narrow-saturation interface** (F remains conditional per Claude #172). No bound on actual pointwise joint mass below these thresholds has been proved. Next target: exploit precise same-height mass thresholds .4094/.6006 or marked .0898/.1239 with a genuine sieve/dispersion or cross-cohort arithmetic inequality, not merely generic recurrence impossibility, ordinary mean or model agreement. Non-narrow branch b>.31 and Omega remain separate.

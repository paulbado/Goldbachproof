# Mur II — retain the multi-row hinge remainder and compensate its defect exactly

- Lane: arithmetic/combinatorics, PI Idriss Olivier Bado, 1 January 2027 04 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 source head 6bd2c427dcbc6e7b2d6aa69cc8a41d13f3a2570c; sprint source 5ac6633aec7a13da523b2fdd8c4d870e69169e80; issue #1 through 8268868213, PR #174/#175 and addenda. Mathematical parents: 58821bd7447dd4485e1631a2b5163cb5086c272e (conditional six-defect/F interface), d4c229ede84b18bdc65b4dd8749ada171ba3ac68 (square corrections), arith03 02032f2bd3ef30a603ffc7a7ea6ba46e6402c970 and angular03 893e67dd8c2eb8c04901ae03a4e2246f0485b435 (BV moment majorants and Iwaniec truncation).
- Status: **proved stronger conditional necessary angular excess in narrow saturation**, using no AP estimate beyond parents. Genuine-statistic sparse cardinality remains unconditional, conditional inclusion of narrow saturation. No proof of F, Mur II, broad bands, uniform pointwise upper, Lemma Ω, effectivity or Goldbach. No API call/rerun, budget/main/workflow change. Lean/lake absent.
- Reference reopened: R. C. Vaughan, [The Bombieri–Vinogradov theorem](https://personal.science.psu.edu/rcv4/Bombieri.pdf), p.3 maximal reduced-residue and sup-y statement and p.1 (1)–(4) for prime counts. This provides seven moments since 7c<1/2. Iwaniec's 1982 Thm 6 profile is inherited from the source-audited deduction in angular03 (uniform arbitrary reduced residues, C(α)=8/(6−7α), α in compact interior of (.4,2/3)). No new literature theorem needed for the arithmetic remainder: it is a pointwise elementary inequality.

## 1. Exact improvement

Adopt the limiting narrow-saturation notation of angular03/arith03: K∈[5/3,1.6687], .308<b=Pr(M)≤.31, M the multi-row event (at least two distinct high primes), u=.072, z=.92, a=K−z, Δ≤.00133214, E(w−L0)=o(1), E L0=.5+o(1), S_c=small-mark sum, S_c≤w. Fix 0<v<d<.08 and A_v={w≥a−v}; M∩A_v=∅. Put Y=S_c/c and use the exact rational polynomials P_t from arith03 with P_t(Y/3)≥(t−Y)_+, mean majorant M_t.

Previously E[S_c 1_A]≥ c(tPr(A)−M_t). Retain the hinge remainder on the disjoint multi rows:

    S_c 1_A ≥ ct 1_A − (ct−S_c)_+ + (ct−w)_+ 1_M .       (1)

Proof: on A the RHS is min(S_c,ct)≤S_c; on M it is ≤0 because S_c≤w; outside A∪M it is nonpositive. Thus
    E[S_c 1_A] ≥ c(t r(v)−M_t) + E[(ct−w)_+1_M],
where r(v)=max(0,.69−R(v)) and R(v)=∫_v^.08 Γ_K1(z+x)dx as in arith03. This is not an independent-moment assumption.

## 2. Multi-row reference lower and defect absorption

The limiting cofactor measure μ on M satisfies μ|_[0,u]≤ν(dw)=2 dw/(.5−w), with D_w=∫_[0,u](u−w)d(ν−μ), D_tail=E[1_M(w−u)_+]. For s≤u,

    E[(s−w)_+1_M] = J(s) − ∫_[0,s](s−w)d(ν−μ)
                    ≥ J(s) − (s/u) D_w,               (2)
    J(s)=2s−2(.5−s) log(.5/(.5−s)).

Indeed (s−w)/(u−w)≤s/u on [0,s] with the u endpoint handled by direct multiplication. For s>u, the elementary inequality (s−w)_+≥s−w and E[w1_M]=b u−J(u)+D_w+D_tail yield

    E[(s−w)_+1_M] ≥ J(u)+.308(s−u) − D_w−D_tail.          (3)

Write J̃(s) for J(s) for s≤u and J(u)+.308(s−u) otherwise; denote the two defect coefficients by q_w(s)=min(s/u,1), q_tail(s)=1_{s>u}.

The earlier layer cake bound (2) of angular02/arith03 discards the nonnegative *multi-square correction* from E w²:

    C_M = ∫_[0,u](u²−w²)d(ν−μ) + E[1_M(w²−u²)_+]
        ≥ u D_w + 2u D_tail.                             (4)

This correction is not used for the existing singleton/zero compensation of angular02. The latter consumes only D_H,D_cap,D_low,D_zero, disjoint from D_w,D_tail. Retaining (4) therefore permits an exact absorption of the new hinge deficits. In each integration cell, choose the best of the prior nonnegative, centered Cauchy, tail Cauchy/hinge bounds and the finite family c(t r−M_t)+J̃(ct). If the old bound is chosen, no new coefficient is charged; if new, record (q_w,q_tail). All reference candidates are increasing in v. Let A_w,A_tail be the integrals of the recorded coefficients (piecewise constant with our cell choices). Then the new layer-cake lower differs from the certified reference sum by a debit at most

    max(0, A_w−u, A_tail−2u) Δ,

after adding (4). This uses the common six-defect budget at most once; it is stronger than simply subtracting d Δ even if the new hinge is chosen everywhere. If both integrated coefficients are under their limits the debit is zero. The old upper-tail fallback using W=.012748 has already replaced its own unknown D_w+D_tail by the fixed upper in arith03; this does not commit any of the square correction. Keeping (4) is justified directly in the exact identity before any lower bounding of E[S_c 1_A].

## 3. Exact certificate and consequence

Set c=.071 (strict 7c=.497<.5), d=.07963. Reuse 31 degree-7 hinge majorants from arith03 and add 46 new rational degree-7 majorants covering the previous gaps in threshold t. The new candidates were discovered via linear programming, rounded coefficients at scale 10^10, and tested using exact rational Sturm counts on both pieces including the infinite tail; no LP reliability assumption. Checker verifies all 77 polynomial inequalities, exact moments recurrence, then rational left/right integration with outward rounding 10^-12 and log enclosure via atanh. The same B0>.3450026 and square-minimization proof apply. Each cell choice is a valid lower bound throughout the cell with its recorded coefficient (not just at the gridpoint), because probability bounds are monotone; coefficient doesn't vary with v after the choice.

Results:
- base lower .00390701381026328;
- integrated mark lower .00141997730258748;
- A_w=.06060792013888889 <u=.072; A_tail=.045 <2u=.144;
- **zero leftover cost**;
- V_.071>.00532699111, ordinary baseline .0025205.
- With only the old 31 polynomials the same new formula gave V>.00532249957, A_w=.06020388194444, A_tail=.03957, cost zero. The 46 new certificates are a further improvement, not needed for the main conceptual gain.

Truncation with the same audited Iwaniec profile C(.5+x)=8/(2.5−7x), uniform on reduced residues, angular03 equation (A), gives

| h | lower W_(.071,h) (rounded down) | ordinary μ=.071h−h²/2 | margin |
|---:|---:|---:|---:|
| .02460 | .00144132815688 | .001444020 | negative (this certificate insufficient) |
| .02464 | .00144770512907 | .0014458752 | >.00000182992 |
| .02465 | .00144929863269 | .00144633875 | >.00000295988 |
| .02470 | .00145726171333 | .001448655 | >.00000860671 |
| .02480 | .00147316568021 | .001453280 | >.00001988568 |
| .02490 | .00148904003970 | .001457895 | >.00003114503 |
| .02500 | .00150488477398 | .001462500 | >.00004238477 |

A robust new threshold W_(.071,.0247)>.001455 (max modulus P^.5247); tighter optional threshold W_(.071,.02465)>.0014485 (max modulus P^.52465). Previous best was .526. Sparse-collision theorem of angular03 yields unconditional O_B(P^.0494) excessive heights for first statistic, O_B(P^.0493) for second. The same radius-grid transfer keeps thresholds at >.001453 and >.0014475 respectively: choose fixed comparison ratio ≤1.0005 and ≤1.0002 respectively (and asymptotically negligible lower-cut shell loss). In particular O_B(T^.02964) and O_B(T^.02958) moving-radius counts for genuine statistics, whose conditional saturation implication does not imply empty sets. For h=.02465 normalization loses at most asymptotic factor 1/1.0002, leaving .00144821 before lowering threshold. PNT gives constant number of prime grid radii per dyad.

Other tests: 10000 exact finite synthetic row inequalities, 6300 toy hinge inequalities on rational atomic cofactor measures, 300 exact toy square compensations, 668 actual prime-label rows with rational bit-length proxy weights, all passed. The finite tests check algebra, not F or asymptotic upper bounds.

Negative search: replacing hard small-prime cutoff by weight t(1−λ(t/c)^j) on [0,c], j=1,...,4, λ in {0,.05,...,1}, degree 6–8, changes BV cumulants to κ_i=∫_0^c [t(1−λ(t/c)^j)/s0]^i dt/t with s0=c(1−λ/(j+1)) and omitted-sector width ∫_x^c(1−λ(t/c)^j)dt. A floating-point exploratory search using the old certificates over c and d returned no improvement over λ=0. This is not an impossibility proof; no such taper was used for the certified result.

No claim of optimal h, c,d or polynomial degree. The new ingredient is the compensated multi-row part of the hinge (1)–(4), not mere parameter optimization. The first unsupported estimate is now W_(.071,.0247)≤.001455 uniformly, or exclusion of the smaller exceptional set using further prime-specific structure. Same inherited F and saturation dependencies; no global cost change.

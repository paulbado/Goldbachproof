# Wall II — all-threshold Loewner interpolation, monotonicity on the contiguous cutoff, and repair of the discrete lift obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; independent analytical/joint-deficit lane, not a paid specialist output.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source research commit:** PR #121 `f67d71ecc225c752555d9805fec3a11981a63009`, also 393a9ac (optimal exponent denominator). Claude #160 `8b7d35a4ca8e00172657850021218724a4cc3223`, issue #1 comment 8226895355, independently rechecked both previous notes and the 827-column dual, correct as far as checked. Main unchanged; #158/#159 unchanged. Source audit #160 correctly identifies missing continuous X2 and moving-threshold cone.
- **Task ID:** issue #1 / Wall II / simultaneous tiny-factor and complementary deficits.
- **Status:** proved Loewner interpolation for all fixed J, monotonicity of the full-Euler lower cap on the nonempty-cutoff regime for all J, and monotonicity of the *optimal* contiguous-cutoff cap for J<=2 with moving exponent budget; explicit counterexample to the latter monotonicity for J=3. Exact repair of the prior equality-only restricted discrete-lift obstruction on the same 197 base points using new realizable X2 values; global threshold PSD pilot, not a proof of cost reduction or closure.
- **Assumptions:** same ordinary prime-count BV and reciprocal-prime Mertens as f67d71e, at fixed strict exponent margin; no new number-theoretic assumption or stronger distribution theorem. The identities below concern the exact limiting integral/Hilbert matrices. The prior Assing reference was not independently verified by Claude #160; it is not a new dependency here. No Lean environment executable.
- **Dependencies:** f67d71e (joint threshold theorem and prefix cutoff), 393a9ac (exact Selberg denominator and rational enclosure), #158 Addenda 18–19.

## Statement

Use the preceding note's factorial tuple box [t0,t1], tuple main mass mu, eta>0, prefix w<=y and A=y-t0>0, or omit A for all-row constraints. Fix a positive strict margin e and put

    C=(h-t1)/2-e, a=min(A,delta eta,eta) (omit A when absent),
    b=a/eta, L=C-a,
    I=(delta eta,min(eta,L)] union (A,L] [when A present].

Only consider parameters for which 0<delta<=1, a>0 and L>0. At each such fixed delta the valid limiting normalized upper Gram in f67d71e is K_J(delta)=H_J(b)/Z(L,I). Its raw H is indexed 0,...,J:

    H00=1, H0i=b^i/i, Hij=b^(i+j)(1/(ij)+1/(i+j)).

Let c=1/Z(L,I) and c_E=prod_{(l,u] in merged I} l/u; c_E<=c is a **lower** cap, used only as a sufficient compatibility criterion. Empty product is 1.

**Theorem A (interpolation):** for any valid delta>=delta0 with delta<=delta1, let b0=b(delta0), b1=b(delta1). Then

    K_J(delta) >= c(delta0)*(b0/b1)*H_J(b0).                    (A1)

The same holds with c_E everywhere. For J<=2 the factor b0/b1 can be strengthened to max(b0/b1, 1-(7/8)(b1/b0-1)), which is entirely rational for rational endpoints. Any rigorous lower enclosure of c(delta0) can be used on the right. For fixed finite-support rows, the left side of the necessary event constraint (the selected empirical Gram) is constant between jumps. Thus (A1) gives a rigorous all-threshold certificate strategy using finite interval subdivisions, not a floating interpolation assertion. At each new jump check the new Gram. Valid-domain endpoint limits follow by continuity where L>0; do not assert BV at equality.

**Theorem B (exact monotone regimes):** on variable-a intervals with L>=a, K_E,J=c_E H_J(b) is Loewner-nondecreasing for every fixed J. When a is constant, both K_E,J and K_J are nondecreasing. Moreover whenever I=(a,L] and a varies with delta, the *optimal* K_J is Loewner-nondecreasing for J=1,2 as long as L>=a. For J=3 the latter assertion is false already at L/a=2, see exact counterexample below. When L<a and a varies, use A1 instead of claiming monotonicity.

## Proof or derivation

### 1. Weighted Hilbert identity and general interpolation

Write G=H_J(1), D=diag(0,1,...,J), B_b=diag(1,b,...,b^J). H_J(b)=B_b G B_b. The logarithmic derivative of b H_J(b) is congruent (up to positive scalar b) to G+DG+GD. Its (0,0) entry is 1, its 0i entry is 1+1/i, and its ij entry is (1+1/i)(1+1/j)+1/(i+j). This is the raw Gram with shifted means 1+1/i and unchanged covariance (1/(i+j)). The covariance is strictly positive definite by its integral representation as the Gram of x^i in L²((0,1), dx/x). Hence G+DG+GD is positive definite at every fixed J. This proves that b H_J(b) is increasing in Loewner order.

As delta increases, a is nondecreasing, L is nonincreasing, and the forbidden union I shrinks by inclusion. The positive integral for Z decreases, so c increases; same for c_E by positivity of the excluded reciprocal mass. Thus H_J(b)>= (b0/b)H_J(b0)>=(b0/b1)H_J(b0) and c(delta)>=c(delta0), proving A1. This comparison is PSD, not entrywise.

For J<=2, the leading principal minors of (7/8)G+DG+GD for J=2 are exactly 7/8, 33/128, 7/36864. By Sylvester's criterion it is positive definite, and so is its J=1 leading principal submatrix. Hence b^(7/8) H_J(b) increases, giving the sharper factor (b0/b1)^(7/8). The displayed rational tangent bound follows from convexity of (1+x)^(-7/8) for x>=0. At b0=.4,b1=.41 it gives 313/320=.978125 instead of 40/41=.975609756.

For integrated tuple subboxes, lower bounds on the main masses multiply PSD right sides; sum A1 with each box's own b and c. A subbox with t0>=y contributes zero limiting selected mass. Boxes not admitting the strict BV level cannot simply be dropped from a total Gram bound; only claim the summed constraint when all contributing subboxes have valid caps. This is why the pilot skips ineligible entire summed groups.

### 2. Full-Euler lower-cap monotonicity in the nonempty-cutoff regime

If a varies, a=delta eta<=min(A,eta) with A omitted in pure case. While L>=a let U=min(eta,L). If A<=U, the union is contiguous and c_E=a/L. Otherwise it is disjoint or pure, and c_E=(a/U)*min(1,A/L), taking the final factor as 1 in the pure case. In both cases c_E/b is nondecreasing as L decreases. These formulas agree at the case boundaries, including when L=A or L=eta. Since b H_J(b) increases, K_E,J=(c_E/b)bH_J(b) increases as claimed. If a is constant, H_J(b) is constant and both scalars increase. The lower-cap test is sufficient for compatibility only, not a new arithmetic upper bound.

### 3. Exact optimal contiguous cutoff for J<=2

For I=(a,L], scale each exponent by a and let r=L/a>=1. Then the denominator depends only on r:

    W(r)=1+sum_{k>=1} 1/k! int_{x_i>=1, sum x_i<=r} prod dx_i/x_i.

For r<1 define W(r)=1, as only the empty configuration contributes. The sum is finite locally. For r>1,

    r W'(r)=W(r-1).                                             (B1)

To see this, differentiate the simplex volume with respect to its total, multiply the boundary integrand by r=sum_i x_i, and use symmetry. Each of k identical terms cancels the reciprocal of one variable, leaving the (k-1)-fold simplex with sum<=r-1 and factor 1/(k-1)!. This yields B1 almost everywhere; W is continuous and locally absolutely continuous on the positive domain. In particular W(r)=1+log r for 1<=r<=2.

Because L=C-a, r=C/a-1 and d r/d log a=-(r+1). Thus

    alpha=d log c/d log b=(1+1/r) W(r-1)/W(r).                  (B2)

If 1<=r<=2, alpha=(1+1/r)/(1+log r)>=3/[2(1+log 2)]. For r>=2, integrate B1 over [r-1,r] and use monotonicity of W:

    W(r)<=W(r-1)*(1+log(r/(r-1))).

Hence alpha>=(1+1/r)/(1+log(r/(r-1)))>=3/[2(1+log 2)]. The last ratio, as a function of x=1/r in (0,1/2], is (1+x)/(1-log(1-x)), decreasing in x because -log(1-x)<=x/(1-x). The lower bound is >7/8 by log 2<5/7, independently checked by the exact atanh enclosure. Numerically it is .8859241637.

Now d K_J/d log b is congruent to the scalar c times alpha G+DG+GD, which is positive definite when alpha>=7/8 and J<=2. Continuity gives monotonicity throughout the contiguous variable-cutoff regime. No conjectural stochastic model enters.

**Explicit J=3 obstruction.** At r=2, alpha=3/[2(1+log 2)]. Choose v=(1,-4/5,4,-4). Then v^T G v=181/225 and v^T(DG+GD)v=-56/75 exactly. The derivative quadratic form (after congruence and dividing by c) is alpha*(181/225)-56/75 < -.03398989. This follows by a rational lower bound on log 2; in particular alpha<168/181. Thus the optimal raw matrix cap does not have monotone Loewner order for J=3 even in the clean contiguous overlap. Such a valid r=2 example can be realized with eta=.04, delta=.5, a=.020, C=.060, L=.040, prefix A=.025, t1=.3799 and e=.00005 (h=.5), all strict; t0=.3790, y=.4040 (a<=A<=eta). The derivative test applies locally on both sides of r=2 because B1 gives the same limiting W'(2).

The numerical sample inherited from f67d71e has eta=.04, C=.09946, A=.020, delta=.4,.45,.5 and L/a=5.21625,4.525555...,3.973. Using 512-cell rational enclosures, the scalar caps increase from [.2860138994,.2867145352] through [.3218359008,.3225188712] to [.3576713836,.3583234362]. The theorem proves monotonicity of the *whole* J2 matrices in this domain, which mere scalar monotonicity would not prove.

## Quantitative obstruction and repair of the previous discrete lift

The f67d71e dual certified nonexistence over the 827 sampled X2 columns. It does not extend continuously: its exact minimum on the old 197 base points with z=X2 in [0,zmax] is negative (approximately -.4924165062). We tested at the exact stationary minima of quadratic dual columns, and the equality system becomes numerically feasible after one column-generation step.

**New exact result:** keeping those very same 197 base points (not their old weights), a positive 1127-column measure realizes all 149 equality targets simultaneously for every target vector in the original rational interval box. Thus the earlier equality-only obstruction is strictly a discretization effect. No earlier inequality, PSD, or numerical result is reversed by this claim.

For a fixed x=X1>0 the full realizable z=X2 interval is (0,zmax], zmax=floor(x)+(x-floor(x))². The maximum follows by moving mass from a smaller interior coordinate to a larger one until 0 or 1 is reached; this does not reduce the sum of squares. To attain any specified z>0 not exceeding zmax, take enough parts n>=ceil x with x²/n<=z; the equal partition minimizes sum of squares, and the extreme partition (padded by zeros) maximizes it. The convex segment between them is in [0,1]^n with total x and the continuous square-sum has every intermediate value. Delete any zero parts; all are abstract log ratios, not claimed arithmetic primes.

The companion constructs a phase-I separating functional over sampled z, adds exact stationary quadratic minima on each base point (rounded to new positive rational feasible z), and then maximizes the minimum column weight. Output: 1127 positive weights, rank 149, min tentative weight ~2.68782867e-6. Instead of trusting LP or symbolically inverting a 149x149 rational matrix, it rounds the weights to 10^-15 and a numerical inverse of a rational 149-column basis B to 10^-14. Write M for that rational approximate inverse, W for the rounded positive weight vector, and norm ||v||_W=max |v_i|/W_i over basis coordinates. The exact rational check gives

    rho=||Id-M B||_W = 4.906188288907754e-10 (approx),
    beta=max_target ||M(target-A W)||_W <= 4.854383425037759e-7 (approx).

The beta is computed by exact midpoint and interval radius, not sampled targets. Since rho<1, M B and B are invertible, and the unique correction on the basis has norm <= beta/(1-rho)<1 by the convergent Neumann series. The positive margin for every interval target is >2.68778e-6. This proves simultaneous exact equality feasibility; every off-basis weight stays positive. The stored witness contains rounded weights, rational z values and the basis; independent verifier recomputes the approximate inverse but verifies the products and inequalities over Fraction. Thus solver nondeterminism is not relied on.

Reproduce from certificate (no LP):
    
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-continuous-lift.py verify-witness chatgpt-2026-12-30-wall-II-continuous-lift-witness.json

Reproduce exact rational monotonicity constants and derivative obstruction:

    python chatgpt-2026-12-30-wall-II-threshold-monotonicity.py

## First implementation of joint threshold PSD constraints in the restricted model

The additional pilot `chatgpt-2026-12-30-wall-II-threshold-lift-audit.py` takes the new 1127 columns, all 149 equality rows, all eligible coarse/refined tuple boxes, all-row and selected prefix masks, 14 distinct thresholds (including 1), and 1183 joint J2 PSD groups in the Euler mode. The conservative Euler lower matrices use the monotone regime of Theorem B and the interval tangent lower factor of Theorem A where L<a might occur; refines subboxes as in the prior script. This actually puts the threshold-dependent matrices into a global *restricted* search, but does not include all inherited linear/actual-second rows. The floating equality witness alone violates 297 Euler/interpolation PSD cones, worst scaled eigenvalue -5.87434. With the initial coarser interpolation at every jump the LP was numerically infeasible after 361 cuts; with the improved monotone rule the first two rounds were feasible, the third had status Unknown/primal infeasible. Neither status is an exact impossibility certificate; lower caps are deliberately stronger than the arithmetic constraints.

Also tested necessary outer matrix caps using the lower denominator 1+lambda+lambda_half²/2, where lambda_half is reciprocal mass of I intersect (0,L/2]. A grid mode adds the larger 32-cell rational lower denominator endpoint, so these matrices point in the correct direction for an exclusion test, but cutting planes are floating and the support remains restricted. The outer test continued through 12 successful linear cutting-plane LPs without complete PSD compatibility. Grid test ongoing at drafting (see final log record below). No genuine full-model artifact is certified by these pilots.

## First unsupported estimate / next action

Need a single feasible witness satisfying all inherited rows, all threshold PSD cones and all continuous z constraints, or a necessary-constraint dual valid on the entire admissible continuum, not only this 197-point base. The new monotonicity theorem removes the threshold-interpolation obstacle on the stated regimes, but the global conic feasibility/obstruction remains open. First unsupported arithmetic estimate remains V_(16,rest)^+<=.296; cost MV+H++ 3.244 (3.121 conditional), F=3.008 against 7/6. No effective P0, Lemma Omega, Mur II or Goldbach closure.

## Sprint coordination (30 December, afternoon cycle)

Checked main, issue #1, #121, #154, #158, #159, #160, #155, and schedule for main 715bb7a. As of ~16:21 UTC only AM wallii-sprint [52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986), already audited with artifact 18219693501, is returned. Three calls, estimated USD 1.463318, 95,923 tokens; PM 12:27 UTC run/artifact still not listed. No new observed consumption or terminal failure, no analytic/transfer output to audit yet. Campaign ceiling USD 50.904 / 42 calls and indicative USD 60 unchanged. No external paid API calls, workflow reruns, cap changes or main writes.

Final grid snapshot: through round 26, all finite-cut LPs were feasible; 3811 accumulated directions, round 27 still 120 violated groups, worst scaled eigenvalue -0.01134252. Search stopped without full certificate. The solver trajectories are auxiliary diagnostics, not claimed numerical bounds. The exact equality witness verifier was independently rerun successfully after saving the compact certificate; all three Python companions compile. Lean/Lake unavailable.

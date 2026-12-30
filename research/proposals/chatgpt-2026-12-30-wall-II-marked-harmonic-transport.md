# Wall II — mass-aware marked harmonic transport, prefix Loewner monotonicity and a strict obstruction to the previous all-threshold witness

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; independent analytic / joint-deficit lane, not a paid sprint output.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** #121 26b6871ab451ab97f1caf86d52757bccbed3a117 (all-threshold split and H witness); issue #1 read through 8227706647, #158 c7f94f6, #159 a84fbc5 and #160 d5562a1 unchanged. Sprint #155 unchanged.
- **Task ID:** issue #1 / Mur II / joint tiny-factor and complementary deficits.
- **Status:** proved (necessary inequalities and real-analysis monotonicity); refuted (the particular previous abstract all-threshold witness as a candidate for this stronger model); global Wall II remains open. No exclusion of every possible witness.
- **Assumptions:** inherit the switched harmonic domination from 546c4e6, 539a996, 423fb69, 902a47c, 6b1b7be and the conditional local formulation in 6b52169. In that argument the ordinary prime-count Bombieri–Vinogradov theorem with max over reduced residues and a fixed strict product margin uses Assing, *On gaps between primes*, Theorem 4.1 and Lemma 4.3, pp. 14–16 and 21, and reciprocal-prime Mertens / weighted partial summation. No new distribution theorem. The transport optimization is deterministic for dominated measures, and the Loewner statements use the continuum split cap of #160/d9d3102. No executable Lean/lake.
- **Dependencies:** 26b6871 (continuum split monotonicity and exact 1372-column/149-target witness, q<.0093 correction), 6b52169 (conditional CDF/stop loss), 393a9ac (Selberg denominator), c7f94f6/#158 and d5562a1/#160 (joint tiny-factor moments and split score). All limits at fixed positive exponent cutoffs before refining.

## Statement

Use the selected I-pair rows of the preceding notes: n=N-ell, cofactor v=n/(qr), w=log_P(v), h=1/2, tiny cutoff eta, T the count of ordered-by-bin distinct prime selections with reciprocal main measure mu (multiplicity factorials included). On selected rows with tuple exponent sum t and tiny distinct log X1, the support relation is

    eta X1 <= w-t.

This holds because the tuple and tiny marks are disjoint prime factors of v; one can also use the tiny log counting multiplicities whenever the corresponding support relation holds. Restrict to a fixed tuple box with t>=t0, selected w in J=[l,y] subset [K-1.414,K-1.295], y<h, with positive total reciprocal tuple mass M=mu(box). Write m=E[T 1_(S,w in J)]/M. The inherited harmonic domination, in the limiting normalized measure, is

    d nu(t,w) <= d mu(t) 2 dw/(h-w), w>=t.

This is the joint domination on every fixed tuple subbox and w interval (not an independence assumption). It includes the coarse marginal domination d nu(w)/M <= 2 dw/(h-w) on [max(l,t0),y]. The same statements apply to the submeasure given by any additional event.

**1. Mass-dependent first-moment capacity.** With m<=2 log((h-max(l,t0))/(h-y)), and t0<y, we have

    E[T 1_(S,w in J) X1]/M <= Phi(m),
    Phi(m) = ((h-t0)m - 2(h-y)(exp(m/2)-1))/eta.             (1)

In fact for every rational slope lambda, a sharper boxwise cut is

    E[T 1_(S,w in J) (X1-lambda)] <= int B_lambda(t) d mu(t), (2)

    L(t) = max(l,t,t+eta lambda),
    B_lambda(t) = 0 if L(t)>=y,
                  (2/eta)[(h-t-eta lambda) log((h-L(t))/(h-y))-(y-L(t))]
                  otherwise.

Both inequalities are uniform limiting inequalities on the same admissible height family as the harmonic input; each fixed box/slope obeys the input's fixed-margin hypotheses.

**2. Directional marked transport.** For X1<=delta<=1, X2<=X1^2. For each real p=(p0,p1,p2), put

    U(w)=min(delta,max(0,(w-t0)/eta)),
    g_p(w)=max_{0<=x<=U(w), 0<=z<=x^2} (p0+p1 x+p2 z)^2.

Then, with m the mass of this thresholded submeasure divided by M,

    E[T 1_(S,w in J,X1<=delta) (p0+p1 X1+p2 X2)^2]/M
      <= int_(h-(h-y)exp(m/2))^y 2 g_p(w)/(h-w) dw.          (3)

The coarse integral is explicit piecewise. It can be refined by (2)'s subbox method (and a free scalar subtraction lambda); no assertion that a single Loewner cap represents every such p.

**3. Two-parameter monotonicity of the continuum split cap.** In the notation of 26b6871 fix C=(h-t1)/2-e>0 and eta>0. For any fixed degree J and fixed tuple subbox, K(delta,y) from equations (1)-(5) of that note is coordinatewise Loewner-nondecreasing in both delta and y, within the common admissible range a=min(delta eta,eta,y-t0)<C, a>0. Extend by zero when y<=t0. Consequently every fixed interval l<=y with admissible upper endpoint gives an extra weighted PSD inequality

    E[T 1_(S,w<=y,X1<=delta) (y-max(w,l)) vv^T]
         <=_PSD int_l^y K(delta,z) dz * M,                  (4)

where v=(1,X1,...,XJ) and the expectation uses the same fixed tuple subbox. With refined subboxes integrate/sum the corresponding individual K with their positive masses. Restricting the LHS to w>=l yields another valid bound. This is the matrix-valued analogue of the earlier count stop-loss; the full LHS retains the contribution of w<l. All RHS integrals admit rigorous one-sided Riemann matrix enclosures at fixed z. No uniform AP assertion for z moving with P is used.

## Proof or derivation

### A. Terminal-interval rearrangement

Let rho be the normalized w-marginal of nu on J, of mass m. It is dominated by dH=2 dw/(h-w). The extremal upper-tail interval starts at w*=h-(h-y) exp(m/2), which belongs to [max(l,t0),y] because m<=H(J). Define rho*=1_[w*,y] H. It has the same mass m. For any increasing measurable bounded g, integrate (g-g(w*)) against rho*-rho: on w>=w* both factors are nonnegative, and on w<w* both are nonpositive (rho*=0 there). Hence int g d rho <= int g d rho*. This also proves the claim for arbitrary dominated submeasures. No probabilistic independence or approximation is involved; m=0 and m=H(J) are allowed.

For g=(w-t0)/eta, direct integration gives (1). Phi(0)=0, Phi''(m)=-(h-y) exp(m/2)/(2 eta)<0; its tangent at any m0>=0 gives

    E[T 1_J X1] - lambda_0 E[T 1_J] <= M b_0,
    lambda_0=(h-t0-(h-y)exp(m0/2))/eta,
    b_0=(h-y)[2+(m0-2)exp(m0/2)]/eta >= 0.                (5)

The inequality with upper-enclosed slope and intercept is safe since m and M are nonnegative. In particular an upper-enclosed slope lambda can be used with (2) directly: for every actual mark X1, (X1-lambda) <= ((w-t)/eta-lambda)_+. Integrate against the dominating joint measure; the integrand is nonnegative, so the bound follows even if the original score is signed. On w>=t only w>L(t) can contribute. Integrating the linear score against H gives its stated primitive in (2). For fixed w the integrand, including support w>=t, decreases in t. Thus B_lambda(t) decreases in t, and replacing t by the lower exponent of each refined subbox and mu by an outward upper mass gives a certified upper bound. This is strictly more discriminating than charging the entire box at its smallest possible t. No division by the unknown actual selected mass is required in the linear (2) or (5).

For (3) the domain defining g_p is nested as w increases, hence g_p is increasing. Support X2<=X1^2 follows by expanding the square of the nonnegative tiny exponents. The maximum is computed by selecting z=0 or x^2, then maximizing the squared linear/quadratic polynomial over x in [0,U(w)] (endpoints and the real stationary point -p1/(2p2) if in range; a root of the polynomial has square zero). Apply the rearrangement to g_p. No claim of simultaneous sharpness for every p or actual attainability by factor configurations.

### B. Prefix monotonicity and weighted matrix cut

Fix delta. Set A=y-t0. When 0<A<min(delta eta,eta,C), the forbidden exponent set I=(delta eta,eta] union (A,infinity) is just (A,infinity). Thus a=A is precisely a moving lower endpoint: dZ(L,I)/da=-Z(L-a,I)/a for L>a, c'=c(C)^2/(a c(C-a)), and

    S' >= c(C-a) v(a)v(a)^T/a,   m'=v(a)/a.

These are the same boundary identities proved in 26b6871, now with y varied instead of delta; the covariance is S=int_0^a c(C-s)v(s)v(s)^T ds/s. Conjugating the derivative of the raw split matrix by D^{-1} with D=[[1,0],[m,Id]] gives the identical positive rank-one term plus diag(0,S'-c(C-a)v(a)v(a)^T/a). In particular strict increase holds on this interval in every fixed positive degree by the same polynomial linear-independence argument. Once A reaches delta eta, a is fixed and I shrinks with y, so c and S are nondecreasing and the fixed congruence preserves PSD order. At regime boundaries the formula is continuous. As A decreases to zero, c(C)<=1/(1+log(C/A)) tends to zero and the mean/covariance tiny coordinates tend to zero, proving the zero extension. Coordinatewise nondecrease follows together with 26b6871's delta theorem. For any two comparable (delta,y) inside the common admissible domain, a is nondecreasing in either coordinate, so moving first delta and then y stays admissible.

For each selected row, (y-max(w,l)) 1_(w<=y) = int_l^y 1_(w<=z) dz. Multiply by T 1_(X1<=delta) vv^T and use this exact layer-cake identity. For an arbitrary fixed quadratic direction, the integrand is a nonnegative nondecreasing function of z. Apply the limiting prefix cap at finitely many right endpoints of a partition of [l,y]; then refine the partition. Quadratic forms of K(delta,z) are nondecreasing and bounded, hence Riemann integrable, and lower/upper rectangles certify the matrix integral in Loewner order. Fixed subbox admissibility at y guarantees it at intermediate positive z; null tuple-boundaries carry zero mass. This proves (4) without exchanging an uncontrolled moving-P limit. In particular the right side is strictly smaller than (y-l) K(delta,y) in any nonzero direction on intervals of strict monotonicity. An upper bound on prefix Gram must *not* be subtracted from another upper bound to obtain an upper bound on an interval Gram.

## Quantitative gain (or quantified obstruction)

**Local rational separation.** Take t0=.30, l=.30, y=.32, h=.5, eta=.05, m=.12. The unweighted harmonic capacity is >.2107210313; the full first-moment harmonic cap without mass conditioning is >.0428841252. The elementary coarse checks allow mass .12 at w=.32 with X1=.35 (moment .042, support X1<=.4, stop-loss y-w=0). But (1) has cap <.034777, strict discrepancy >.007223. This example is only a counterpoint to those aggregate checks, not to full harmonic subinterval constraints or all prior Gram cones. It uses Taylor enclosure for exp(.06), no floating evaluation needed.

**Exact rejection of the 26b6871 witness in the strengthened model.** Re-evaluate its 1372 encoded columns and the certified interval-correction bound q<93/10000. For each of 436 eligible contiguous selected-band/tuple tests choose m0 rational by taking floor(1000*min(1,raw_mass/mu_upper))/1000. Use (5)'s outward coefficients (positive Taylor terms through degree 18 for exp(m0/2), remainder bounded by a geometric tail; m0<=1 means both coefficients are safely upper-enclosed with the lower exponential). A correction of the raw functional is at most q times the basis-weighted sum of the absolute score coefficients. Five tests robustly violate (5), independent of the true equality target anywhere in its certified interval and independent of the permitted correction. Worst coarse discrepancy >.005701388: one marked prime in (0.25,0.30], band 1, w in [4147/15000,563/1875]. Here m0=23/125, raw T mass .0336932306481, raw T-X1 moment .0331601686322, slope .620387990728, RHS .00655590477302; the basis correction to this functional is zero in the stored certificate.

With the same rational slopes, refine (2) by 8 subboxes per exponent bin and their outward reciprocal masses. This strictly increases the certified rejection in the preceding band: gap >.0108636938 instead of .005701388. For the same single marked bin and selected bands 0..2, the improved linear score robustly violates by >.0159357892 (slope approximately .5824637553), even though the unrefined mass-dependent tangent did not separate that interval. Twelve tests have a strictly positive refined gap larger than the coarse positive gap (or larger than zero); do not infer infeasibility of the full relaxation merely because this one witness fails.

Reproduce using `OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-harmonic-mass-transport.py chatgpt-2026-12-30-wall-II-expanded-euler-witness.json` in research/proposals. It checks the elementary example and 441 rational tangent sanity comparisons, then reconstructs both signed inequalities on all coarse eligible intervals. The q bound relies on the exact interval proof of 26b6871, not a floating eigenvalue. The companion's q is deliberately tied to its specific certificate. All displayed decimals are summaries of rational bounds, not rounded proof assumptions.

**A new exact linear-relaxation counter-obstruction.** It is essential not to mistake rejection of the old 1372-column solution for global exclusion. A separate search uses 12,067 candidate columns, all 149 equality moments, all 687 inherited H/CDF/stop-loss/gap rows and all 56 previous individual split cuts. Add 2,180 refined transport cuts (436 intervals times five slopes lambda in {0,1/4,1/2,3/4,7/8}*(y-t0)/eta). The LP reaches positive diagnostic margin .0835330. The independent exact Fraction verifier gives rho<1.587e-7, beta<2.208e-5, relative correction q<2.208e-5; 218 positive columns, minimum corrected weight >4.0100e-8. All 687 inherited rows (minimum absolute slack 8.8255e-11), 56 old cuts (minimum .0056264), and all 2,180 new rows (minimum 1.237e-12) pass correction-aware tests. This proves exact compatibility with every target in its certified 149-dimensional interval box and with these **2,923 linear inequalities**, not compatibility with all projected or continuum PSD groups or every slope. Separately the floating diagnostic on the 4,637 lower-enclosed continuum split groups has 721 negative directions, worst scaled eigenvalue -47.7492; failing a sufficient lower cap is not a proof of violation of the actual cap. Exact positivity is via a rounded inverse and rational Neumann bounds; no claim is based on the floating LP status.

Reproduce the new witness verification using `OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-harmonic-transport-verify.py chatgpt-2026-12-30-wall-II-harmonic-transport-witness.json`. Its certificate commit is b9db669cc1e466ed5082cd1681c346c9adb4fde4; numerical proposal and verifier commits are 91d2351ef5718e1843ec207bb92974537b87a4e3 and 2c4fe27f2a067707f855ab56bc46ff2cc9d80290. The transport proof/audit code is 91f7091509930b764e398e4f4206578049caeb0f.

The parallel-in-time local (non-API) computational search for joint continuum split + projected finite cones + all 687 inherited scalar rows, **without** the new transport rows, had positive scalar LP margins but negative PSD directions through iteration 6 (224 violated numerical cones, worst scaled residual -1.10945). Its code and proposed exact verifier are committed (cc3b525b66c60ee485871baa41f1a5f5c8acb6b4, 325c0776a5159cdb063b8b32820b42d9a6b03c8a). No exact joint witness or uniform dual was obtained in this run. This is an unfinished numerical search, not an infeasibility conclusion.

## First unsupported estimate / gaps

The new constraints disqualify this particular continuum-split/H model as a candidate for the full marked harmonic system. They are necessary, not sufficient: a new joint model must satisfy the refined signed transport tests, all factorial projection/continuum Gram families, and geometric consistency across continuous tuple and w intervals. Neither failure of a candidate nor feasibility of a finite model decides whether arithmetic saturation can occur. The first unsupported arithmetic bound remains V_(16,rest)^+<=.296; MV+H++ 3.244 (3.121 conditional), F=3.008 versus threshold 7/6. No new deterministic uniform bound, effective P0, Lemma Omega, Wall II or binary Goldbach closure.

## Next action

Use (2) as linear cuts in the model, not merely separate directional Gram and scalar rows. Optimize slopes locally, include the mixed Gram stop-loss (4), and iterate strict witnesses or certified global dual restrictions. Proving coordinatewise monotonicity permits checking rectangle endpoint comparisons for genuinely diffuse w models rather than relying on atoms, which cannot satisfy every harmonic subinterval. No inference from isolated numerical certificates.

## Sprint coordination

At ~19:14 UTC GitHub still returned only completed AM specialist run [52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986), artifact 18219693501, separately audited in f948a53; 3 observed calls, estimated USD 1.463318, 95,923 tokens. The scheduled 12:27 UTC specialist run/artifact not returned, so cannot certify execution, failure or zero consumption. No new observed budget anomaly; cumulative observed consumption below cap USD 50.904 / 42 calls and indicative USD 60. No paid API call, rerun, workflow/budget edit or main write.

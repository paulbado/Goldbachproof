# Wall II — nested exponent-budget Selberg kernels, forbidden factorial projection, and an exact continuous-X2 restricted-base obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytical / joint-deficits lane.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source research commit:** PR #121 `d8fd44e3ac2cf9987566e87f7f840a4bc3a2f558` (threshold interpolation and equality-only continuous lift). Also 393a9ac (optimal denominator), f67d71e (joint Hilbert cones), forbidden-polynomial note of 08 UTC. Reviewed issue #1 through 8227706647, Claude #160 `d5562a11ea12627aa4330f7926eff934b0b89bda`, comment 8227631029 (split budget), #158/#159 and #155. Claude's split-budget idea and audit were independently checked; the inverse-residual numerical discrepancy in the previous equality lift is due to different approximate inverses, not a substantive contradiction.
- **Task ID:** issue #1 / Mur II / simultaneous tiny-factor and complementary deficits.
- **Status:** exact nested finite-kernel identity and stronger necessary moment family; rational strict local gain (over 25% relative to the continuum split-only rank-one cap); exact infeasibility of the previous 197-point BASE support for the equality targets plus 56 necessary split-budget directions **even allowing the entire continuous X2 interval**. Not a global obstruction on all base points. New marked-row score does not improve the integrated bound. No closure or cost reduction claimed.
- **Assumptions:** as in f67d71e, ordinary prime-count Bombieri–Vinogradov with maximal reduced residue error, reciprocal-prime Mertens, fixed positive bins and strict exponent margin in all new square expansions. Critical moment targets are those of the prior restricted model; the algebraic certificate is relative to precisely these intervals. No extra distribution conjecture. No executable Lean/Lake available.

## Statement and proof

Use the previous notation: t in [t0,t1] for an eligible distinct-prime tuple, all tuple primes above P^eta, with reciprocal prime tuple mass mu. Fix prefix w<=y with A=y-t0>0, or omit A. For threshold X1<=delta let a=min(delta eta,eta,A), with A omitted for all-row events. Set C=(h-t1)/2-e with e>0, and require 0<a<C. The event excludes every prime in the disjoint-from-tiny gap
I=(delta eta,min(eta,C)] union (A,C], the latter omitted without a prefix. All primes dividing N or the tuple are excluded from the kernel. Use X_i=sum of (log_P q/eta)^i over distinct tiny divisors. On the event the tiny sum of *exponents* is at most a, and its X_i coincide with those from (0,a]. In particular the gap is empty on the event.

### 1. Exact nested kernel identity

For any L in [0,C] let V_L be the span of squarefree gap-divisor indicators with divisor exponent <=L, including 1, with the positive Bernoulli main-term inner product (each q has inclusion probability 1/(q-1)). Here the gap is fixed I, but a gap prime with exponent>L cannot occur in V_L. Factor probabilities for the formal main term only. Let Q_L minimize its square norm among V_L with Q_L(empty)=1. The norm is c_L=1/G_L, where G_L is the Selberg denominator of 393a9ac; for L below the first gap exponent Q_L=1. In the limit c_L tends to c(L)=1/Z(L,I intersect (0,L]). If L<=M, V_L is contained in V_M. For H in V_M, H-H(empty)Q_M has value 0 at the empty configuration, so orthogonality of the minimizer gives

    <Q_M,H> = c_M H(empty).
    <Q_M,Q_L> = c_M = c_max(L,M).                    (1)

This is exact at finite P, not Cauchy–Schwarz. The minimizers use the same gap prime set with the same omitted tuple/N primes. Their squarefree coefficients have modulus <=1 by the product orthogonal basis proof in 393a9ac. The nesting concerns spaces of divisors, not a claim of independence between the different kernels.

### 2. Enlarge split-budget scores by forbidden tiny factorials

Split (0,a] into finitely many bands B_j=(l_j,u_j], with l_0=0 permitted for the weighted observables, but all counting bins have l_j>0. Put U_ij=sum of (log_P q/eta)^i over the tiny prime divisors in B_j, m_ij=E_formal U_ij and N_j=count of distinct divisors in B_j. With U_i=sum_j U_ij, the scores

    S0=Q_C,
    Si=sum_j Q_(C-u_j)(U_ij-m_ij)                 (i=1,...,J)

equal respectively 1 and U_i-m_i on the event. This is the split construction of #160. For any fixed nonnegative integer vector e on positive-lower-endpoint counting bins satisfying sum e_j l_j>=a, and u(e)=sum e_j u_j<=C, the new score

    F_e=prod_j binom(N_j,e_j),
    Z_e=Q_(C-u(e)) F_e

vanishes on the event: any such choice of distinct prime divisors would have exponent sum strictly greater than a. The strict lower-endpoint convention matters when sum e_j l_j=a. Thus for arbitrary real score coefficients alpha and beta, the expected square of sum alpha_i Si+sum beta_e Z_e majorizes the selected tuple event moment of (alpha_0+sum alpha_i(X_i-m_i))².

Each monomial of a score has extra exponent at most C; any pair in the square has tuple-union exponent <=t1+2C=h-2e<h. The symbol e in this last expression is the positive margin, not a factorial vector. Fixed positive gap/counting-bin lower endpoints bound the number of large-prime presentations of any modulus; at most two additional weighted tiny insertions can have arbitrarily small exponents. Their number of presentations is polynomial in log P, absorbed in classical BV with sufficiently large saving. All their weights, kernel coefficients and fixed-bin means are bounded (for weighted moments i>=1); hence the error is o(1) after normalizing by pi(P), uniformly in admissible N as in f67d71e. Exclusion of primes dividing N changes logarithm-weighted moments by o(1); positive exponent intervals lose o(1) reciprocal mass. No statement at critical BV equality is made for these new scores.

Formal Bernoulli independence is used only in the finite arithmetic main term after BV. On the tiny bins define lambda_j=log(u_j/l_j) for l_j>0. The limiting first moments m_ij=((u_j/eta)^i-(l_j/eta)^i)/i and within-bin covariance v_ij,k=((u_j/eta)^(i+k)-(l_j/eta)^(i+k))/(i+k) follow from weighted Mertens; different bands have zero formal centered covariance. For the factorial terms, expanding exact overlap counts in each bin yields

    E F_e = prod_j lambda_j^e_j/e_j!,
    E F_e F_f = prod_j sum_(r=0..min(e_j,f_j))
         lambda_j^(e_j+f_j-r)/(r!(e_j-r)!(f_j-r)!),
    E[(U_ij-m_ij)F_e] = m_ij E F_(e-unit_j)  if e_j>0, else 0.    (2)

For the last formula only the cases in which the weighted mark is one of the e_j selected distinct marks survive centering. Finite-prime collision corrections to these limits are o(1) because counting bins start at positive exponents; the weighted tiny insertions have earlier bounded moments. These are deterministic asymptotic main-term identities, not Poisson assumptions about rows.

By (1) and disjoint ranges the limiting Gram G of the scores is as follows:
- G00=c(C), G0i=0, Gik=sum_j c(C-u_j) v_ij,k.
- G0,e=c(C) E F_e.
- Gi,e=sum_j with e_j>0 c(max(C-u_j,C-u(e))) m_ij E F_(e-unit_j).
- Ge,f=c(max(C-u(e),C-u(f))) E F_e F_f.

After minimization over beta the resulting upper Gram is the Schur complement of the forbidden-score block (use an infimum or pseudoinverse if singular). In particular every explicit rational coefficient vector q gives a necessary bound for the mass M of a single local abstract event atom with centered response v=(1,x_i-m_i): M/mu <= q^T G q/(q_(0:J) dot v)^2 when the denominator is nonzero. This scalar proof does not require inverting an interval matrix. It applies also after summing over fixed disjoint tuple boxes with their correct positive main masses. The continuum split-only limit uses c(C-s) in the weighted covariance integral; no forbidden score is included there.

## Quantitative strict local separation

In the same previous local test h=.5, t0=.300, t1=.301, eta=.04, y=.320, delta=.4, a=.016, C=.09946. The gap is contiguous (.016,C], and t1+2C=.49992. Four equal tiny ratios .1 give (X1,X2)=(.4,.04), hence centered response v=(1,0,-.04). A 64-interval Loewner lower/upper enclosure of the continuum split-only matrix using monotonic c(C-s) and 512-grid exact denominator bounds gives the optimum rank-one cap in [.0798918038128,.0802355059156] (rounded outward). In particular the old split-only cap cannot be smaller than .0798918038128 at this point.

Use equal tiny bands, exclude the band starting at zero from factorial counts, and include *all* eligible factorials up to the listed fixed total degree. The companion proposes a rounded score via numerical linear algebra but upper-bounds its norm by exact Fraction interval arithmetic, with sign-aware products. Results (upper caps rounded up):

| Bands | Degree | New upper cap |
|---:|---:|---:|
| 4 | 2 | .0771686880015 |
| 4 | 3 | .0724282188604 |
| 8 | 2 | .0728329535918 |
| 8 | 3 | .0637495221417 |
| 8 | 4 | .0602422611169 |
| 8 | 5 | .0597972586351 |

Degree 5 uses 750 forbidden monomials, and gives a relative gain >25.15% against even the **lower** endpoint of the continuum split-only cap. For example an abstract local atom of normalized mass .07 passes the split-only cap, but violates this new constraint. This is a local separation, not a global deficit estimate. Runtime of exact norm enclosure grows rapidly with the number of factorials; the norm result is valid for the displayed fixed score, not asserted globally optimal. Reproduce with budget-projection.py (default and --deep); exact rational lower/upper denominator grid is inherited.

## Marked scalar application: stronger local norms, but a precise nonbinding obstruction

Apply (1)-(2) to the actual previous marked-row setup with normalized tiny cutoff 1, R=(h-t)/(2 alpha), alpha=b-t>0, gap (1,R], and fixed strict margin before taking the compact-domain limit. With eight bands and degree <=4, the companion gives 38 rationally rounded norm caps. For R=5,6,8,10 the previous and new ceilings are respectively

    .24801045 -> .242599324047
    .2214232  -> .205847391727
    .1866047  -> .158191957797
    .1642751  -> .128666500503

(See exact table.) However all these improvements are nonbinding for the old marked integral: for R>=5 the previous harmonic cap is 2 log(2R/(2R-1)), decreasing in R. At these four thresholds the **new** caps still exceed its upper enclosure by .03187829, .03182464, .02911491, .02607991. Monotone extension of each discrete norm certificate to R>=R0 therefore cannot beat the harmonic cap anywhere on that region. The microscopic rounding difference at R=21/20 is dominated by the previous pair cap; all other new table values are no better. This proves no change for the entire table-envelope technique, not just no difference on quadrature nodes. The exact integration yields the same endpoints .520990758334 and .588740779743. No change of the earlier conditional theta=.64 benchmark, and no reason to repeat the same scalar-only integration without a substantially different bound. Companion marked-budget-projection.py, with its JSON table, supports integrate and recomputation mode.

## Exact continuous-X2 restricted-base dual (new obstruction)

This part uses only the split scores (without the stronger factorial extension), eta=1/20, same 197 fixed base points (g, integer tuple-bin count vector n, prefix/cofactor log w, tiny exponent sum r) as d8fd44e. Retain the prior 149 equality target intervals. In that earlier cycle the positive 1127-column lift proved equality feasibility, so equality-only separation cannot work. Write x=r/eta and z=X2. Allow every z in [0,floor(x)+(x-floor(x))²] including the nonrealizable z=0 endpoint for x>0, a relaxation. The cut cap is computed for a fixed rational threshold and fixed prefix from an eight-fold subdivision of each tuple bin. In each subbox C=(h-t1)/2-eta/1000. Split the tiny interval into two bands; use exact upper c bounds via the larger of 1+lambda+lambda_half²/2 and 32-cell grid lower Z, then congruence to the raw moment coordinates. All upper reciprocal tuple masses are positive outward rational enclosures of the true subbox masses. A subbox with t0>=y contributes zero limiting selected mass; skip the entire group if any needed subbox has invalid budget. There are 1183 eligible groups across 14 thresholds, all-row and fixed prefixes. These are necessary outer caps: directions cannot be excluded merely by failing a too-small Euler/interpolation lower cap.

The equality-only model targets are inherited, including certain T and RT boxes with endpoint exponent exactly h. The model certificate is explicit about those rows. For the usual arithmetic limiting justification at such a box, truncate at exponent h-epsilon first, apply BV on the strict range, then bound the remaining corner by Brun–Titchmarsh at modulus <=P^h: when upper exponent sum=h, all its fixed tuple marks must be within epsilon of their upper endpoints, including any weighted tiny mark if present. The reciprocal-prime mass of this corner is O(epsilon) by Mertens (one tuple interval suffices, the remaining fixed tuple and weighted tiny masses are bounded). Normalize by pi(P), then epsilon->0. This does not assert BV with exponent exactly h. Critical saturation and other inherited equality targets retain their previous status.

A floating cutting-plane pilot found a negative finite-column margin, then we generated additional columns precisely at stationary minima of the quadratic dual functions. For the final certificate the 1329 sampled columns are no longer needed to validate the dual. Let E_i(g,n,w,r,z) be the 149 polynomial equality rows, with targets in [l_i,u_i]. For each of 56 retained rational directions define B_j as the outward split-cap quadratic form divided by a positive scale, and U_j as the selected tuple incidence times (p0+p1*x+p2*z)^2 divided by the same scale. On an admissible measure we would have E_i-averages in [l_i,u_i] and U_j-average <= B_j. The certificate stores 107 nonzero real rational lambda_i and 56 nonnegative rational nu_j. For each of the 197 base points, its pointwise polynomial

    D(z) = sum_i lambda_i E_i(z) + sum_j nu_j U_j(z)

is quadratic in z. Exact endpoint and stationary-point evaluation on the entire closed z interval proves D(z)>=0, minimum over all base/intervals exactly zero. The exact upper bound on its integral is

    sum_(lambda_i>=0) lambda_i u_i +
    sum_(lambda_i<0) lambda_i l_i + sum_j nu_j B_j
       < -5589/10^7 = -.0005589.

The approximate value is -.0005589185355481403. This is a contradiction for **any positive measure on these 197 base fibers**, even with continuously variable X2. It is not the earlier refuted discrete-X2-only dual. Its scope is still restricted: the g,n,w,r support can change, and the cut directions do not yet separate all admissible base patterns. Equality-only compatibility remains true. The exact rational independent verifier reconstructs every RHS from the refined subboxes, checks nonnegative multipliers and every quadratic minimum, with no trust in the LP, stored RHS or sampled eigenvalues; it was executed successfully. The margin-search script preserves the generation history, and the JSON stores the fully rational certificate. Reproduce the exact test with:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-split-dual-verify.py

Requires the already committed denominator-grid, continuous-lift, joint-hilbert companions and support/witness JSON. Tested Python, no Lean/Lake. Additional optional numerical 'proj' mode is exploratory and not used by this certificate.

## First unsupported estimate / next action

Extend the dual verification/separation to the *whole admissible base support*, varying counts and the continuous cofactor and tiny-sum coordinates (not just X2), respecting every threshold and prefix mask. Hold the 56 directions as a starting point, add new support points from exact cellwise minima, and strengthen with the factorial projection where needed. Do not infer actual shifted-prime impossibility from the restricted certificate. The scalar marked method has hit the explicit harmonic obstruction above. The first unsupported arithmetic estimate remains V_(16,rest)^+<=.296; MV+H++ cost 3.244 (3.121 conditional), F=3.008 against 7/6. No effective P0, Lemma Omega, Mur II, or Goldbach closure.

## Sprint coordination / cost

At ~17:18 UTC the schedule for main still lists AM run [52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986), successful, artifact 18219693501 already independently audited; 3 calls, estimated USD 1.463318 and 95,923 tokens. No PM (12:27) run/artifact visible, hence neither failure nor zero actual cost can be certified; no new lane output to audit. Campaign ceiling USD 50.904 / 42 calls and indicative USD 60 unchanged. No API calls, reruns, workflow edits, or main writes in this independent cycle.

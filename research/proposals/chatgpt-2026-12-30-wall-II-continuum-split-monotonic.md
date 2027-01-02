# Wall II — exact monotonicity of the continuum split-budget Gram in every degree; expanded-support counter-obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytic / joint-deficit lane (not a paid specialist result).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source research commit:** #121 `d9d3102970543b2058bfa10a25fd5c42d6dd6511` (nested Selberg factorial projection, continuous-X2 restricted-base dual), d8fd44e (previous raw monotonicity and equality-only completion). Issue #1 read through 8227706647; #158 c7f94f6, #159 a84fbc5, #160 d5562a1 unchanged; #155 unchanged. #160 audit covers previous split-budget construction, not the new derivative theorem or witnesses.
- **Task ID:** issue #1 / Mur II / joint tiny-factor and complementary deficits.
- **Status:** prove the monotonic Loewner order of the *continuum split* raw Gram for every fixed degree J on its valid threshold range, including J>=3 where the old common-budget monotonicity is false. Exact negative direction disproving extension of d9d3102's restricted-base dual to even an interior coarse base point. Exact finite positive witnesses on enlarged base support, matching all 149 moment equality intervals and the 56 old cuts plus the stated finite split or projected cone families. **A third exact witness certifies continuum split compatibility at every threshold and every one of the 82 inherited coarse completion rows.** These are only specified relaxations; no proof of arithmetic realizability, closing estimate or cost reduction.
- **Assumptions:** ordinary BV and log-weighted reciprocal-prime Mertens at fixed strict margin as in d9d3102; the new monotonicity identity itself is deterministic real analysis on finite-integrated Selberg denominators. The critical-profile model and moment targets are inherited as stated; no new distribution assumption. No executable Lean/Lake.
- **Dependencies:** 393a9ac (optimal denominator), f67d71e (threshold joint moments), d8fd44e (old degree-3 counterexample), d9d3102 (separated split score and factorial projection).

## Statement

Fix one factorial tuple box of primes above P^eta with exponent sum in [t0,t1], a fixed prefix w<=y (or all rows), strict available budget C=(h-t1)/2-e>0 with e>0, h=1/2. Write A=y-t0>0 when a prefix is used. At a threshold 0<delta<=1 put a=min(delta eta,eta,A) (omit A for all rows). Require 0<a<C. Define the forbidden exponent set

    I_delta = (delta eta,eta] union (A,infinity)

with the latter interval omitted for all rows. It is always intersected with (0,L] by the denominator. Define the positive denominator with a fixed set I by

    Z(L,I)=1+sum_(k>=1) (1/k!) integral_(x_i in I, sum x_i<=L) prod dx_i/x_i,
    c_delta(L)=1/Z(L,I_delta).

The sum is locally finite for delta>0. In the continuum split budget theorem of #160/d9d3102, use v(s)=((s/eta)^i)_(i=1..J), m(a)=((a/eta)^i/i)_(i=1..J) and

    S_delta(a)=integral_0^a c_delta(C-s) v(s)v(s)^T ds/s,
    K(delta)= [[c,c m^T],[c m,S+c m m^T]], c=c_delta(C), S=S_delta(a).   (1)

This is the upper raw Gram for (1,X_1,...,X_J), normalized by the tuple main mass. The theorem:

**For every fixed J>=1, K(delta) is nondecreasing in Loewner order throughout the admissible threshold range a<C.** It is strictly increasing on any nontrivial interval where a=delta eta varies and a<C. No such unrestricted degree statement holds for the old common-budget raw matrix (d8fd44e counterexample at J=3). The scalar J=0 claim is immediate.

## Proof

### 1. Moving forbidden boundary identity

On a variable-cutoff interval a=delta eta<min(eta,A) (ignore A if absent), the gap has lower endpoint a and all other endpoints fixed. Denote I_a=I_delta. For every fixed L>a,

    d/da Z(L,I_a) = - Z(L-a,I_a)/a.                                  (2)

Proof: for each k>=1, remove the infinitesimal slab at the lower endpoint a in one integration coordinate. The k boundary integrals are identical by symmetry, and have density 1/a times the (k-1)-fold simplex integral with exponent sum <=L-a. Multiplying by k/k! and summing gives (2), including the empty configuration at k=1. Intersections of two slabs are O(da²) on compact positive a intervals. Fixed endpoints and possible coincident boundary planes affect at most a null set of a. The denominator is locally absolutely continuous in a there (finite number of terms locally, integrands bounded on positive cutoffs); (2) holds a.e., enough for integration. If L<a, Z=1, and derivative is zero. On the variable interval a<C, the one-coordinate boundary at a is present regardless of whether the two forbidden intervals overlap, since a<min(eta,A,C).

Consequently, at L=C,

    c'(a)= c_a(C)^2/[a c_a(C-a)].                                     (3)

Also for every fixed s, c_a(C-s) is nondecreasing as a increases, since I_a shrinks. It is locally absolutely continuous with derivative >=0. On any compact subinterval of 0<a<C the derivative of c_a(C-s) is bounded uniformly for 0<=s<=a (by the finite-denominator bound in (2)), and v_i(s)v_j(s)/s is integrable. Differentiation of the integral in (1) gives

    S'(a) >= (c_a(C-a)/a) v(a)v(a)^T,   and   m'(a)=v(a)/a.             (4)

The inequality is PSD; the discarded integral of nonnegative derivatives times rank-one PSD matrices is PSD. In fact that integral is positive definite for J>=1 because for every s in (0,min(a,C-a)), C-s>a, so dc_a(C-s)/da>0 by (2), and the polynomials v_i(s) are linearly independent in any such positive interval.

### 2. Exact cancellation of the raw-center shear

Let D(a)=[[1,0],[m(a),Id]], so K=D diag(c,S) D^T. Differentiate and conjugate by D^-1:

    D^-1 K' D^-T = [[c', c m'^T],[c m', S']].

Put kappa=c_a(C-a)>0. Equations (3)-(4) show that this equals a rank-one matrix plus a PSD residual:

    (1/a) (c/sqrt(kappa), sqrt(kappa)*v(a))
           (c/sqrt(kappa), sqrt(kappa)*v(a))^T
       + diag(0, S'-(kappa/a) v(a)v(a)^T).                           (5)

The rank-one matrix supplies the exact cross term; no norm loss, no constant such as the previous 7/8, and no dimension-specific eigenvalue estimate. The residual is positive definite on the J tiny coordinates as above, and the rank-one first coordinate is nonzero, so K' is PD a.e. on the variable interval. Integrate along the interval. If a is constant because the prefix cutoff A is binding, the mean is fixed, the forbidden set still shrinks, c and S are nondecreasing, and the fixed congruence preserves Loewner order. The formulas are continuous at the regime boundaries with a>0 and a<C. The conclusion holds for the entire admissible threshold interval. This argument uses the *continuum* split covariance, not a finite number of bands that move with a, and does not assert monotonicity after projecting on additional forbidden factorials.

### 3. Consequences for a finite-support certificate

For any fixed subbox the admissible interval is downward closed in delta (since a is nondecreasing). A positively weighted sum of these raw Gram matrices for refined tuple boxes is monotone on the common admissible interval. For an atomic model, the selected empirical Gram is constant between jumps in X1=r/eta. Thus it suffices to certify Loewner domination at every positive atom jump in (0,1] (and 1 if needed), with the same strict per-subbox insertion budget C; before the first jump its Gram is zero. A group that loses eligibility as delta grows does not impose any new condition beyond that point. Subboxes with t0>=y contribute zero as in the prior limiting prefix theorem. No assertion about the limit delta->0 uniformly in P is needed. At every jump it is enough to use a rational *lower* matrix enclosure of the actual continuum split cap. This proves compatibility for all thresholds, rather than compatibility only on a selected threshold grid. A finite upper cap, conversely, is legitimate only for exclusion tests, not a sufficient certificate of compatibility with the actual cone.

### 4. Independent numerical direction check

Use the old J=3 counterexample direction in raw coordinates p=(1,-8/5,16,-32) at C=.060, eta=.04, A=.025. Compare delta=.50 and .55, where the forbidden interval is contiguous. The old common-budget derivative was negative at .50 in this direction. In the new continuum split matrix, use 64 tiny bands and 128-cell rational denominator bounds. The integral of the squared polynomial sum p_i(s/eta)^i against ds/s over each band is **exactly** rational and nonnegative. Since c(C-s) increases in s, lower and upper left/right endpoint weights bound the scalar integral. This yields p^T K(.50)p in [.3634063742,.3651920866], p^T K(.55)p in [.3813292779,.3830491529]; certified positive increase >.01613719. This numerical check is secondary to identity (5), which holds for every J and every admissible threshold.

## Expanded base-support obstruction to the previous dual

The d9d3102 dual was rigorously certified only on 197 fixed (g,n,w,r) base points, with z=X2 continuous. It **cannot** be extended pointwise to all admissible coarse patterns. For eta=1/20, K=5/3, choose the complement group g=5 and

    n=(3,3,1,0,0,0,0,1,0),
    w=5/3, r=19997/30000, x=r/eta, z=59/9.

The sum of the bin lower endpoints is exactly 1, the sum of their upper endpoints is 7/5, and w-r=10001/10000 is strictly between them. Hence coarse distinct exponent choices can have this total (positive width in every occupied bin); z is strictly positive and strictly below floor(x)+(x-floor(x))², hence attainable by abstract normalized tiny exponent parts in (0,1] by the partition argument in d8fd44e. No assertion that these exponents are realized by actual shifted primes. Here x>1, so all threshold-specific cone cuts are inactive, and the previously stored 107 equality multipliers alone determine the score. Exact Fraction evaluation gives D≈-581.3926504621, rigorously D<-580. This is an interior counterpoint, not a discretization or threshold-endpoint artifact. The earlier restricted-base certificate remains valid; its extension fails by a large margin.

More generally a dual of this kind has an exact semialgebraic minimization procedure over the entire coarse relaxation, rather than a grid test. Enumerate the finitely many integer bin patterns with sum of lower endpoints <=K. For each band and pattern let m_- and m_+ be the sums of lower and upper endpoints, and w_l,w_u its cofactor band. The domain is

    r in [max(0,w_l-m_+), w_u-m_-],
    w in [max(w_l,r+m_-), min(w_u,r+m_+)],
    0<=z<=floor(r/eta)+(r/eta-floor(r/eta))².

Split r at all tiny-threshold jumps (retain both one-sided limits and values), integral multiples of eta, and the changes of the two w endpoints. The score in each resulting cell is affine in w and quadratic in (r,z). Minimize w at an endpoint according to its coefficient. The remaining quadratic in z has coefficients a(r), b(r), c where a is quadratic, b affine, c constant. Its minimum on [0,M(r)] occurs at 0, at M(r), or, if c>0 and 0<-b/(2c)<M(r), at -b/(2c). Here M(r) is quadratic on each cell. Thus the edge functions are quadratic or quartic in r, and the interior stationary-z branch is quadratic. The only additional boundaries for the latter are roots of b(r)=0 or b(r)+2cM(r)=0. Real-root isolation of rational polynomials of degree <=3 (derivatives of quartics) and exact signs at algebraic points suffice to verify the universal dual inequality; endpoint evaluation on closed cells may relax a one-sided threshold, so keep its actual limiting polynomial as well. This is a finite deterministic alternative to a grid separation for a candidate dual, but the above explicit point already defeats the old candidate.

## Positive expanded-base finite witnesses

The 197 old base points are kept if needed for rank repair, not fixed as the only allowable support. Search additional patterns respecting the coarse support polygon using deterministic sample of complement patterns and all selected pattern bins. The first search over 53,597 columns / 1,433 pattern-group pairs yielded a positive solution proposal with 148 active columns and common cap margin 1.0 for the 56 old cuts (LP diagnostic only). A separate 12,748-column pool across 522 pattern-group pairs was used to search all 2319 eligible groups at the 14 previous fixed thresholds, all five prefixes and all-row groups, at the same 8-subdivision tuple and 32-cell denominator enclosure as d9d3102.

1. Split-only saturated moment outer-cone system: four cutting-plane passes gave a strict proposed PSD residual, then mix the previous strictly positive equality witness at weight 10^-4 to retain a full-rank basis. Exact interval correction over the 149 equality targets gives rho<=3.212e-7, beta<=.003542, relative basis correction <.003542; 1298 positive columns, 206 pattern-group pairs. The 56 old cuts have relative slack >.97007 and all 2319 raw upper split matrices pass exact principal-minor tests, including correction uncertainty; minimum residual-to-RHS determinant ratio >.0160. This gives an exact **outer** witness for these finite constraints. It is not a certificate respecting all actual split cones; the continuum lower-cap test below is separate.
2. Optional projected upper matrices: for each local subbox when C>2a, add the forbidden upper-half factorial binomial(N_(a/2,a],2) with score Q_(C-2a) times this factorial. The main-term cross norms are exactly those of d9d3102. A symmetric midpoint plus diagonal row-sum radius gives a PSD upper enclosure of the entire Gram; minimize over the extra coefficient (Schur complement) and round up in Loewner order. When C<=2a use the split matrix. The resulting upper cap is legitimate but not necessarily ordered below the separately computed split upper enclosure due to interval inflation. Six cutting-plane passes gave a positive proposal. After the same exact interval repair, the 1313-column, 203-pattern witness passes all 2319 projected upper cones and 56 old cuts, rho<1.968e-8, beta<.005760, relative correction <.005760; min determinant ratio >.03887. Tested applying this very witness to both families: it failed at tuple ((0,1),(2,1)), selected prefix end 0, threshold 13/30, determinant about -1.2384e-9. Thus separately passing the projected family does not imply the separately enclosed split family. A joint witness requires both sets, and is not inferred from the two separate feasibility tests.

Neither of the first two witnesses includes all inherited H/completion, harmonic, stop-loss or 750-degree-five factorial projection constraints in its search. Indeed the split-only witness robustly violates the inherited Hlo row for a single prime in bin (0.10,0.15] by >.002648 even after allowing the certified basis correction and using the outer RHS endpoint; this identifies a concrete missing joint restriction, rather than claiming full model compatibility. The projected-only witness also robustly violates this same Hlo row by >.0070557. The third witness below simultaneously passes the completion rows.

The independent verifier checks corrected-weight positivity via a rounded inverse and exact Neumann row sums, verifies all equality values for every vector in their rational interval box, and uses an entrywise *PSD upper Gram correction* bounded by the weighted basis Gram times the relative correction ratio. Principal minors are exact Fraction computations. Raw witnesses encode inherited columns by index to avoid duplication. Floating QR/LP/linear algebra proposes a witness, but all final assertions use rational bounds. No assumption of independence of actual rows is used. Reproduce with OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-expanded-verify.py verify <witness filename>. The old-dual interior point is verified in that command too. For regenerating numerical proposals use expanded-base.py, expanded-cones.py and expanded-verify.py mix <split or proj>; underlying legacy source files are all already present in #121.

### 3. Exact all-threshold continuum split compatibility, including all 82 completion rows

The new monotonicity proof enables a stronger test. Instead of upper split caps use the lower full-Euler c(L) >= prod_(l,u] l/u for every merged forbidden interval, the left endpoint c(C-s) in each of four tiny bands (a rigorous lower enclosure of the limiting covariance, not the finite moving-band upper matrix), and outward **lower** reciprocal tuple subbox masses (8-fold subdivision). All these scalar lower enclosures multiply PSD terms, followed by the exact raw congruence. Dynamic threshold column checks retained every jump of the current positive measure and of the basis-repair witness; the search ended at iteration 6 with positive scaled PSD diagnostic .0031811.

The exact repaired witness `chatgpt-2026-12-30-wall-II-expanded-euler-witness.json` has 1372 positive columns and 214 pattern-group pairs. Verify independently using the same rational interval correction, rho<4.907e-10, beta<.009296, relative basis correction <.0093, positivity margin >2.66e-10. The 56 old cuts have relative slack >.9069. For all 29 final atom jump thresholds (including 1), all eligible fixed tuple-box/prefix groups, **4806** lower matrices pass exact rational principal-minor tests with min residual-to-RHS determinant ratio >.005821. The actual continuum split cones are therefore satisfied at every jump and, by (5), at **every threshold delta in (0,1] wherever the same subbox budgets are valid**. This is not a grid-only compatibility assertion. The degree is J=2 in the witness, although the monotonicity theorem holds for every J.

Furthermore, although H constraints were omitted from its LP, it was independently tested against all 82 Hlo/Hhi completion rows of the complement-pattern note (coarse 41 tuple boxes), using interval uncertainty on both the true tuple moment target and corrected weights. Their *inward* slack is >.0002872185 (worst Hhi, five marks in first bin). Thus this exact abstract witness simultaneously meets the 149 equality targets, continuum split thresholds of this fixed refinement and all 82 inherited completion rows. The missing harmonic/stop-loss, stronger forbidden-degree projection and other continuous geometric constraints remain; no claim of compatibility with the entire arithmetic model. In particular this forbids trying to exclude the critical profile solely by the tested combination of moments, split cones and coarse completion inequalities. This is a more substantial counter-obstruction than either finite upper witness.

Reproduce: `OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-expanded-verify.py verify chatgpt-2026-12-30-wall-II-expanded-euler-witness.json`. The lower-cap companion also provides the direct J3 numerical test via its directional_test function. To regenerate the floating proposal, run continuum-search.py euler from the companion directory, after generating the split proposal (expanded-base.py and expanded-cones.py); then expanded-verify.py mix euler. The certificate does not require these LPs.

## First unsupported estimate / next action

The exact unrestricted-in-threshold monotonicity theorem removes the raw-matrix interpolation loss for the continuum split method. The earlier restricted dual cannot be promoted, and the expanded all-threshold witness with completion rows shows why more joint constraints are needed. Next add the full harmonic/stop-loss and factorial-projection families simultaneously; do not reuse the isolated split dual without a new uniform restriction. No new deterministic bound for genuine I-pair mass. First unsupported arithmetic estimate: V_(16,rest)^+<=.296; MV+H++ 3.244 (3.121 conditional), F=3.008 versus threshold 7/6. No effective P0, Lemma Omega, Mur II, or Goldbach closure.

## Sprint coordination / cost

At ~18:06 UTC main schedule still lists only AM specialist run [52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986), successful, artifact 18219693501 independently audited in f948a53; 3 calls, estimated USD 1.463318 and 95,923 tokens. PM 12:27 UTC specialist run/artifact was not returned. Therefore cannot certify execution, failure, or zero consumption of the missing slot. No new observed error or anomalous cost. Campaign ceiling USD 50.904 / 42 calls, indicative USD 60 unchanged. No paid API calls, reruns, budget/workflow edits or main writes.

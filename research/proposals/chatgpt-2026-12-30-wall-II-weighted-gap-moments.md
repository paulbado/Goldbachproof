# Wall II: weighted forbidden-gap moments with overlap and optimized affine variance cuts

- **Author (lane):** ChatGPT, for PI Idriss Olivier Bado (analytic/joint-deficit lane, separate from AM structure/deficits sprint).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head af15c5e744099a05e986d691b43ec85fdc4384ad, code 6b521690aac5a29bda6da9b748d3d19147ec20e4. Issue #1 and PR #3 (ea9e5446), #154 (abb1df48), #159 (a84fbc5) read; PR #158 head 3e5ca118519393dc789dada2d5cebb21c32cdee4 (Addendum 11), and discussion 8216665702 (plain/disjoint-gap variance), 8217065494 (Claude audit: plain-Q1 violations and floating conic test, not exact). New work treats **overlapping** gap/tiny ranges, weighted first-moment majorization and a weight-specific optimized square. It does not simply retest the earlier plain variance.
- **Task ID:** issue #1 / Mur II / joint deficits and deterministic conditional constraints.
- **Status:** new necessary asymptotic moment inequalities for actual selected I-pair rows, with exact local separation examples and finite affine outer feasibility tests. Independent review pending; no closure and no actual arithmetic counterexample.
- **Assumptions and dependencies:** preceding [af15c5e](https://github.com/paulbado/Goldbachproof/commit/af15c5e744099a05e986d691b43ec85fdc4384ad), [6b1b7be](https://github.com/paulbado/Goldbachproof/commit/6b1b7be278d1a7efa57f84d9a2b6f68bc9e939ca); classical Bombieri–Vinogradov in the maximum over reduced residues, prime-count formulation (Assing, [On gaps between primes, Theorem 4.1 and Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), checked in preceding cycle at PDF pp. 14–16, 21), and Mertens. No EH, independence hypothesis or level beyond 1/2.
- **Companion code:** [5d296b0](https://github.com/paulbado/Goldbachproof/commit/5d296b05d78f8bf931e06fcf8631e5747648e05b).

## Statement and conventions

Keep the notation of af15c5e: P prime, N even, n=N-ell with odd prime ell<=P, h=1/2. At the limiting critical case K=log_P N=5/3, selected S rows have a distinct high-prime I-pair q,r>sqrt(P) dividing n and residual v=n/(qr) with w=log_P v in [a,b], a=K-1.414, b=K-1.295 (up to the usual vanishing endpoint shifts). The moment inequalities below do not require saturation; the numerical outer test does, using the critical mass and log density in af15c5e.

Fix a positive exponent cutoff eta, and a box of eligible distinct-prime tuples with all tuple primes >P^eta, product d, exponent t=log_P d in [t0,t1]. Let T count the tuple choices on a row, and mu be its product reciprocal-prime measure, with factorials for repetitions of the same bin. Restrict selected rows to w<=y (or a subinterval thereof). If t0>=y the limiting contribution vanishes, including the null boundary. Otherwise choose the uniform forbidden gap

    A=y-t0>0,   B=(h-t1-k eta)/2-eta/1000

where k=1 for the weighted first moment or k=2 for the centered second moment, and require t1+k eta<h. If B<=A, use the empty gap. More generally any fixed A>0 with A>=y-t0 and B>A satisfying t1+2B+k eta<h works. Let Z count distinct primes of exponent in (A,B] dividing n, excluding primes in dN. Let

    X = (1/eta) sum_{p<=P^eta, p|n} log_P p

count distinct tiny primes by normalized log. On the selected event Z=0, since such an extra prime must divide v/d and its exponent exceeds y-t. Thus Q=1-alpha Z equals one on the selected event for any real alpha. Write

    lambda=log(B/A), G=1+lambda, c=1/G,
    J_j=integral_{(A,B] intersect (0,eta]} (x/eta)^j dx/x.

For an empty gap take lambda=J1=J2=0. Explicitly J1=(min(B,eta)-min(A,eta))/eta and J2=(min(B,eta)^2-min(A,eta)^2)/(2eta^2) for B>A. These are nonnegative even when the two exponent ranges overlap.

For a fixed subbox, after division by its tuple measure, the following necessary limiting upper bounds hold (or, equivalently, integrate them against the tuple measure on finitely many subboxes, with o(1) before passing to the limit):

1. Tiny-log first moment on a selected interval [l,y]:

    E[X 1_(S,l<=w<=y) | tuple] <=
      1-(lambda+J1)^2/(lambda^2+lambda+(2lambda+1)J1).         (1)

The empty-gap value is 1. Intersect (1) with (y-t0)/eta times the inherited conditional count upper bound B_[l,y](t0) (Section 1 of af15c5e). If t1+eta>=h only the latter is used.

2. With count-optimal alpha=c and common gap for all selected bands in a prefix w<=y, the attainable limiting masses m_i and centered tiny moments D_i satisfy

    sum_i D_i^2/m_i + (d_*-sum_i D_i)^2/(c-sum_i m_i) <= v_*  (2)

where d_*=-J1 c^2 and v_*=c/2+(2J1^2-J2)c^2. Zero denominators are interpreted through the closed perspective (0/0=0 if numerator vanishes, otherwise +infinity). Also sum m_i<=c. When summing over subboxes, use the integrated c,d_*,v_* and unnormalized masses/moments.

3. More generally, for arbitrary fixed rational a_i,a_0 the valid affine inequality is

    sum_i [2(a_i-a_0)D_i+(a_0^2-a_i^2)m_i] <=
      u0-(u0 lambda+J)^2/
          [u0(lambda^2+lambda)+(2lambda+1)J+2J1^2],          (3)

where u0=1/2+a_0^2, J=J2-2a_0 J1. Empty-gap RHS is u0. This RHS is no larger than the count-optimal bound v_*-2a_0 d_*+a_0^2 c. Importantly it is optimized for the specific nonnegative weight (X-1-a_0)^2, rather than count. The inequality integrates with the *same* a_i,a_0 across subboxes but an individually optimized gap coefficient. For empty selected support t0>=y skip the contribution; the chosen polynomial weight is then identically zero.

Here conditional notation is only shorthand for a tuple-normalized limiting marked measure, not a claim that individual moduli or residues have uniform errors.

## Proof / derivation

### 1. Why the moments are supplied by ordinary BV

Every monomial in the expansion of X^k Q^2, k<=2, gives d times the union of at most two gap primes and at most k tiny primes. Repeated primes (including overlap between ranges) collapse; each such squarefree modulus is at most P^(t1+2B+k eta) with a fixed strict margin to P^h. Excluding primes dividing N ensures a reduced residue. Rows ell|N have normalized mass O(log P/pi(P)); tuple counts and X are bounded by constants at fixed eta and bounded log_P N. Tuple presentations of a modulus have bounded multiplicity depending on tuple order and k, and all coefficients are bounded for each fixed choice of gap and alpha. Thus maximum-residue BV summed over these moduli controls the normalized weighted error o(1), uniformly over admissible heights. We do not apply BV individually to d or assert independence of actual row events.

The main terms are the corresponding formal independent Bernoulli moments, prime inclusion weight 1/(p-1), for primes outside dN. On positive exponent intervals reciprocal mass tends to log(B/A). Tiny weighted sums of orders j=1,2 tend to 1/j by Mertens and partial summation; the sum of squared inclusion weights times squared tiny weights is o(1). One can first truncate tiny exponents below a fixed rho>0 and then let rho down to zero using the weighted prime sums. Removing p|N changes these weighted sums by o(1): split at log^2 P, sum log(p)/(p-1) for smaller primes by Mertens, and use the bound sum_{p|N} log p <= log N for the remainder. The same applies to weights of higher fixed positive powers; omitting d costs o(1) since its primes have exponent >eta. Prime-power multiplicities in the earlier pattern tiny log may be replaced by distinct primes with o(1) average by the preceding multiplicity truncation (6b1b7be); no squared prime-power BV assumption is made. Equivalently use distinct tiny log throughout; boundedness and the o(1) discrepancy transfer all affine scores.

Hence in the limiting **formal moment calculation** the tiny mark has mean 1, variance 1/2, and the gap count has Poisson moments with intensity lambda. The joint limiting low-degree moments use the overlap J_j, not independent tiny/gap variables. This is a notation for expanded main-term sums only. It can be derived by expanding distinct-prime factorial moments, or via the elementary one-/two-mark Poisson identity.

### 2. Weighted first moment

Insertion of a gap prime of exponent x adds r=x/eta to X if x<=eta, and zero otherwise. Summing over one insertion gives E[XZ]=lambda+J1. For two distinct insertions the contributions are lambda^2+2lambda J1; the diagonal adds lambda+J1. Thus

    EX=1,
    E[XZ]=lambda+J1,
    E[XZ^2]=lambda^2+lambda+(2lambda+1)J1.

X>=0 and Q=1 on selected rows imply E[X 1_selected]<=E[X Q^2]. The latter is the quadratic 1-2alpha E[XZ]+alpha^2 E[XZ^2]. Minimizing gives (1). On selected rows the tiny primes are disjoint from the tuple and from q,r, hence X<= (y-t0)/eta from the residual product. This proves the additional intersection bound.

### 3. Count-optimal tilted variance, and its weight-specific improvement

For alpha=c the count moment is E Q^2=c. The one-/two-insertion expansion gives

    E X Q^2   = c-J1 c^2,
    E X^2 Q^2 = (3/2)c-[J2+2J1(1-J1)] c^2.

Centering at 1 yields d_* and v_* in (2). Under the nonnegative weighted measure Q^2, split into the selected bands (where Q^2=1) and their complement. Cauchy–Schwarz on each part proves (2), also after summing over tuple choices and subboxes. In particular Q=1 gives the previous plain variance and J1=J2=0 gives the disjoint-gap identity; neither is sufficient to derive the overlap correction just by substituting mass c.

For (3), put U=(X-1-a_0)^2. Then EU=u0, and one gap insertion changes its mean by r^2-2a_0 r. Two distinct insertions add the cross term 2r_1 r_2. Consequently

    E UZ   = u0 lambda+J,
    E UZ^2 = u0(lambda^2+lambda)+(2lambda+1)J+2J1^2.

The first mixed moment is nonnegative. With arbitrary alpha, Q^2=1 on selected bands, and the pointwise inequality U>=2(a_i-a_0)(X-1)+a_0^2-a_i^2 follows from the nonnegative square (X-1-a_i)^2. On other rows UQ^2 is nonnegative. Summing proves that the LHS of (3) is at most E UQ^2. Minimize this quadratic in alpha; if its quadratic coefficient is zero its linear coefficient is also zero, leaving u0. We may choose alpha independently in each subbox. Formula (3) therefore does not need exact computation of the full nonlinear shifted variance cone. The count-optimal RHS is recovered by setting alpha=c. In the disjoint case J=J1=0 the two optima coincide; the overlap is what can make the weight-specific optimization strictly stronger.

### 4. Explicit rational checks and integration

For eta=1/24, t1=t0+1/240, use the safe gap specified above. The companion derives outward rational logarithmic bounds with the atanh series and geometric tail and uses them in the nonnegative square quotients (lower bounds on numerator, upper bounds on denominator; sign of J handled explicitly). All examples below are exact inequalities between stated rational enclosures, not statements about achieved arithmetic mass.

- t0=.23, y=.31: the old first-moment upper bound (plain EX and product times conditional count) is 1. The weighted gap-square cap is <=.748030328850201 (the 15-decimal ceiling is .748030328850200). This is a reduction of over 25% of the old bound.
- t0=.25, y=.29: consider the abstract tuple-normalized one-band mass m=8/25, tiny first moment 0, D=-8/25. It satisfies the inherited local count cap, product budget, weighted first cap, and Q=1 variance since m/(1-m)<1/2. But the overlap affine inequality with a_1=-1,a_0=1 gives LHS=1.28 and count-optimal RHS<=.893229157069141. The certified gap is >.38677. This is a strict local separation from the retained pointwise constraints and Q=1 variance; it is not a full-LP countermodel.
- t0=.30, y=.305, a_0=-1/2: the count-optimal RHS enclosure is .234372805365152, while the optimized weight-specific RHS is <=.105744926210140 (15-decimal ceiling). Thus the upper coefficient decreases by >54%. This is a comparison of upper certificates, not a measured arithmetic deficit.

The companion additionally verifies the overlap identities by exact raw Poisson moments (Stirling numbers) for three independent formal categories (tiny/gap overlap, gap-only and tiny-only), rational intensities (2/3,3/5,1/2), nontrivial rational tiny weights, five shifts, and the preceding 100 finite stop-loss identities. The identities are algebraic, the example only checks the implementation.

The original pattern vertices have tiny log R and residual log w, with affine scores for fixed integer counts. The new m_i,D_i and X score are affine in R too, so all constraints can be added without a new column geometry. The new weighted rows use the same eight refined exponent subbins and all contiguous selected band intervals. The variance groups use only original tuple boxes with upper exponent sh+2 eta<h, maintaining strict BV slack. Both gap and Q=1 groups may supply affine cuts; (3) is integrated against a positive outward bound on each refined tuple measure. The per-subbox RHS is nonnegative (it majorizes a nonnegative squared moment); rounding up is safe. The affine coefficients themselves are evaluated exactly with rational shifts. Numerical residuals merely propose new cuts, never certify them.

## Exact computation / first unsupported step


Reproduce with the companion (last argument 0=count-optimal RHS; 1=weight-optimized RHS; preceding argument 2=two insertion rounds, followed by one residual check):

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-weighted-gap-moments.py .05 5 8 8 12000 2 0
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-weighted-gap-moments.py 1/24 10 8 8 25000 2 0
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-weighted-gap-moments.py 1/24 10 8 8 25000 2 1

| eta, bands, RHS | columns tested | eqs | weighted rows | variance groups | final upper rows | positive support | exact positivity margin | exact slack |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| .05, 5, count-opt | 12,596 | 82 | 436 | 83 | 1,136 | 163 | >5.40e-7 | >3.03e-11 |
| 1/24, 10, count-opt | 26,937 | 153 | 2,742 | 301 | 6,197 | 458 | >1.42e-9 | >1.70e-13 |
| 1/24, 10, weight-opt | 26,937 | 153 | 2,742 | 301 | 6,185 | 488 | >1.74e-11 | >3.92e-12 |

All selected vertices are included (and complement vertices sampled with fixed seed). Zero extension embeds the attained certificates in the full outer polytope of 249,202 columns in the fine case. The original analytic equality targets are enclosed by rational log bounds; the floating solver merely proposes a support, then a rational basis inverse certifies feasibility for the true equality values inside their intervals. Every inserted inequality is checked with exact coefficients, interval correction and nonnegative weights. The 57 legacy seven-norm/global gap rows are independently rechecked in the fine weight-opt test (margin >.0001030204). There is no numerical-to-arithmetic transfer asserted.

**Critical limitation:** The final residual check still found 6 (coarse count-opt), 34 (fine count-opt), and 25 (fine weight-opt) violated proposed affine cuts, with maximum respective floating excess .04457576, .04399032, .09244216; these cuts were not inserted in those finite runs. There is no claim of feasibility of the full variance family, no exact SOCP certificate, no infeasibility certificate, and no arithmetic counterexample. In particular the new weighted first-moment rows plus the finitely inserted cuts do not close the tested relaxation, while the infinite family remains a live, strictly stronger test. Nonmonotonic residuals are natural when the LP objective is zero and the solver changes feasible vertices. Next step: use the exact separation functional (3) with a positive objective controlling residual violations or a bundle/conic solver and rigorous primal/dual enclosures. A multi-bin gap polynomial or higher marked moment requires a separately checked modulus budget, not an assumption that the tiny mark and gap are independent.

The global first unsupported estimate remains V_(16,rest)^+<=.296 (S=1.10, delta=1/3000); cost record MV+H++ 3.244 (3.121), F=3.008 versus budget 7/6. Smooth-only switched level .640 is still prospective. No effective P0, Lemma Omega or Goldbach closure. Lean/lake not executable in this environment; all checks above use exact rational symbolic arithmetic, not formal Lean certification. The standalone conic solvers CVXPY/Clarabel/SCS were unavailable here.

## Campaign and budget

First AM sprint run 52698867986 remains the only scheduled sprint run recorded at this cycle's read; artifact 18219693501 previously downloaded and read, SHA256 b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478. Three calls / 95,923 tokens / estimated USD 1.463318 under the USD 3.636 slot guard. Structure, deficits and referee lane findings were recorded separately at f948a53 and reviewed in #159. No new PM analytic/transfer/referee run due before 12:27 UTC; no unscheduled paid API call, no rerun, no workflow budget change, and no main update in this cycle. This note is the independent analytic continuation, not a certification of either lane by agreement.

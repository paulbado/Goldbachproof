# Wall II: continuum optimal gap completion, redundancy of optimal positive first-mark score, and actual second moments

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytic / joint-deficit lane.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** #121 09afc040f0e416b64c8a261c7a4c7ad7a346ab61; #158 539dc8666033ecc81f6018e3861a57cfa2e1a1ad (Addendum 16); comments 8219217522 (reproduction of fine finite cone), 8219609702 (closed-form continuum optimum), 8219648117 (audit).
- **Task ID:** issue #1 / Mur II / joint-deficit analytic completion near K=5/3.
- **Status:** proved new optimization and redundancy identities in the marked BV main-term algebra; necessary actual second-moment constraints and an exact local strict separation from the previous Jensen cone; exact finite strengthened outer-model witness at coarse resolution. Fine status below. No global closure, no claim about a distribution of actual shifted primes.
- **Assumptions:** classical Bombieri–Vinogradov in maximum over reduced residue classes (Assing, [On gaps between primes, Thm 4.1 and Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), PDF pp. 14–16, 21, checked in earlier cycles), Mertens with partial summation; all modulus exponent inequalities have the stated fixed strict margin. No GRH/EH/Poisson assumption on actual arithmetic rows. Asymptotic at fixed tuple boxes and eta>0.
- **Dependencies:** #121 af15c5e, 6b1b7be, a06bf8a, 5d296b0, f87f72b, 69c3d3e, 09afc04; #158 Addenda 13–16, latest 539dc866. Critical numerical profile A=1000/1161, C=1-A, selected bands [5/3-1.414,5/3-1.295] retained; the new analytic identities do not require saturation.
- **Companion code:** [04137925b7af962254c66fc7f9fd56d7da97b297](https://github.com/paulbado/Goldbachproof/commit/04137925b7af962254c66fc7f9fd56d7da97b297). Standalone successor to 69c3d3e; previous code unchanged.

## Statement

Use n=N-ell, P prime, ell<=P prime, h=1/2, and tuple d of distinct primes of exponents >eta, product exponent t in [t0,t1]. The selected class S has distinct high-prime pair q,r>sqrt(P), residual v=n/(qr) and residual log w=log_P v. Fix a prefix w<=y, with A_gap=y-t0>0. As in f87f72b, extra gap primes in G=(A_gap,B] (excluded from dN) cannot occur on selected tuple rows. Write the formal insertion measure nu(dx)=dx/x and rho(x)=x/eta for x<=eta, zero otherwise. Let X be the normalized distinct tiny log, Y=X-1; the formal mean and second moment are EX=1, EY²=s=1/2.

There are two new parts.

**(I) Positive first-mark score.** For t1+2B+eta<h (one tiny prime in a monomial), the optimal bound arising from E[X(1-sum_{gap primes} f(x))²] over the formal weighted square space is (attained by a bounded piecewise-continuous f, for which the BV/Mertens insertion argument applies)

    W* = 1/(1+H1),   H1 = lambda+j+j²/(1-u),
    lambda=nu(G), j=int_G rho dnu,
    u=int_G rho²/(1+rho) dnu.

For no gap W*=1. For a genuine overlapping interval, W* is strictly smaller than the constant-mark optimum, but it is **redundant** after intersecting with the existing product times count-square cap. This exhausts this weighted linear-mark optimization at the same modulus budget; one must not infer progress merely from the local coefficient reduction.

**(II) Actual second-moment completion in the outer model.** At every fixed tuple box with sufficient strict budget t1+2eta<h,

    E[T X²] = (3/2) mu,

where T is the factorial tuple count and mu its reciprocal-prime main term. The unconditional identity corresponds to T=mu=1. In the finite pattern witness, if x=r/eta is the tiny-log coordinate, match its actual second moment, not just mass and first moment. For each prefix with optimal continuum Schur matrix R*= [[c,d0],[d0,f0]], integrate as in 09afc04. Write

    m = sum_selected T weight,
    D = sum_selected T (x-1) weight,
    E2 = sum_selected T (x-1)² weight.

Impose

    [[m,D],[D,E2]] <= R*  (Loewner);
    c-m>=0,  f0-E2-(d0-D)²/(c-m)>=0,                (1)

with the closed zero-mass convention. This retains actual E2 from the *same witness* instead of replacing it by sum_i D_i²/m_i, a weaker Jensen surrogate. It uses exactly the same BV budget as the mixed matrix just audited, but adds information absent from the previous numerical relaxation.

## Proof or derivation

### 1. Audit and scalar enclosure of the continuum matrix

Re-derived comment 8219609702: with centered Poisson insertion I(rho)=Y, write f,g supported on the gap, K=f+rho g, z=int g. Expanding the square of a+bY-sum f-Y sum g gives the squared norm

    (a-int K)² + int ((b-z)rho-K)² + s int g² + (int rho g)².

The product centered term I(rho)I(g)-I(rho g)-int rho g is orthogonal to constants and first-order centered sums. The formal fourth cumulant cancels the diagonal term; these are insertion identities, not actual independence assumptions. For fixed z, minimize K as in the comment, then g with T=s Id+rho⊗rho. Writing j=int_G rho, k=int_G rho²,

    H=(lambda-j²/(s+k))/s, c0=1/(1+lambda),
    M22=c0 j²+s-k, L=1+H M22.

H>0 for nonempty gap by Cauchy–Schwarz (s>0). The audited rank-one Schur formula simplifies to

    R*00 = c0(1+H(s-k))/L,
    R*01 = -c0 j/L,
    R*11 = M22/L.                                      (2)

Indeed det(M)=c0(s-k). This version eliminates subtraction of near-equal Schur entries and division by H, and uses only one uncertain logarithm. The five-mark attainment from the prior comment holds: K and g affine in rho, f=K-rho g quadratic. No partition refinement is needed.

For computation, enclose lambda with the rational atanh series / geometric tail, round outward at 10^-22. All other values j,k are rational functions of endpoints. Bound c0,H,M22,L using positive products, then enclose the entries by (2) with direction appropriate to signs. For rounded symmetric midpoint Rm and maximum entry error e, Rm-2eI<=R*<=Rm+2eI. Round the entries down to 10^-15 with another +/-2*10^-15 diagonal shift. Every integrated lower cone uses lower positive subbox measures against the lower PSD-ordered matrix, as before. The proof that its use is conservative for *feasibility* is mu_lo R_lo<=mu_lo R*<=mu_true R*, since R* PSD. Lower-cone infeasibility would not be a necessary arithmetic exclusion.

### 2. Weighted first-moment optimal score and obstruction

For a bounded piecewise-continuous arithmetic score f on G (and, within the formal norm algebra, its L² extension) and Q=1-sum f, write b=int f and j_f=int rho f. The one-insertion identity gives

    E[X Q²] = (1-b)² + int f² - 2(1-b)j_f + int rho f²
            = (1-int (1+rho) f)² + int (1+rho) f² - (int rho f)².

This uses at most two gap primes and one tiny prime; if the same prime appears in both, squarefree modulus union counts it once. Because X>=0 and Q=1 on each selected tuple row, every such score gives a weighted first-moment majorant. The last quadratic form is <f,Tf> with T=D-rho⊗rho and D=multiplication by (1+rho). Since u=int rho²/(1+rho)<=int rho<=1, with strict u<1, Cauchy–Schwarz in the D-weighted norm proves T positive definite with lower factor 1-u. Put v=1+rho. The inverse applied to v is

    T^-1 v = 1 + (j/(1-u)) rho/(1+rho).

Verify by direct substitution, or Sherman–Morrison. Hence <v,T^-1 v>=lambda+j+j²/(1-u)=H1 and the unique minimizer of (1-<v,f>)²+<f,Tf> is f=(T^-1 v)/(1+H1), with norm W*=1/(1+H1). This bounded function uses the unchanged modulus budget. If rho nonconstant on a genuine overlapping interval then f is not constant (j>0), so the constant-mark optimum is strictly larger. On nonoverlap j=u=0 and constant marks already optimal.

For a single gap interval put alpha=min(A_gap,eta)/eta, beta=min(B,eta)/eta. Then j=beta-alpha and u=j-log((1+beta)/(1+alpha)). Exact example at eta=.04,t0=.300,t1=.301,y=.320 and B=(h-t1-eta)/2-eta/1000:
- constant-mark optimum .31566889198530185;
- optimal weighted mark .3128022047157837;
- certified gap >.00286668.
The companion also matches the optimal score and zero derivatives exactly on an independent rational toy (three Poisson categories with means 1/2,2/3,1 and weights 1/2,3/4,1/4, first two in gap); exact norm 177/658.

**But the improvement is redundant in the old relaxation.** Suppose A_gap<eta, put z=A_gap/eta in (0,1). Then 0<=u<=j<=1-z, so

    j+j²/(1-u) <= j+j²/(1-j)=j/(1-j) <= (1-z)/z.
    W* >= 1/(lambda+1/z)=z/(1+z lambda) >= z/(1+lambda).

On a selected row X<=z. The old count-square cap uses R_count=(h-t0)/(2 A_gap) > B/A_gap, giving the product/count first-moment cap at most z/(1+log R_count) <= z/(1+lambda) <= W*. The other pointwise bound can only lower the old cap. Thus overlap refinement produces no improvement after the old minimum is taken (the very small finite differences in the companion's 155 random boxes are rounding). For A_gap>=eta no overlap occurs, so W* equals the old constant-mark optimum. This is a precise redundancy proof; do not reopen this route without changing the mark, support or modulus budget.

The numerical code nevertheless uses lower enclosures of W* and lower refined tuple masses in the intersection with the inherited product/count cap, for the direction needed to certify compatibility. A failure of this tightened finite model would not certify exclusion.

### 3. Actual second moment, arithmetic budget, and exact local separation

In the normalized insertion expansion R_tiny=eta X from distinct tiny primes. E X²=(EX)²+int rho²=3/2. More explicitly the two distinct insertions yield the product of the two first weighted Mertens sums, and the repeated prime yields int rho²; squared inclusion weight errors are o(1). All marked products use at most two extra distinct tiny primes, so maximum modulus exponent is t1+2eta<h. Removing dN from the main sums is controlled as in 6b1b7be and f87f72b. The replacement of actual tiny log including powers by distinct tiny prime log has o(1) error in bounded first and second moments at fixed eta, since the tuple and rows are uniformly bounded and the first absolute discrepancy tends to zero. This supplies the additional factorial equality targets without any new distribution theorem.

For selected rows use the actual second-moment matrix S, since all gap marks vanish. Minimizing the Gram score over the five marks gives S<=R*, hence after aggregation (1). The old perspective condition only bounded S from below using mass and first moments of each band, thus discarded E2 in the pattern witness. Equivalently impose all affine directions

    E2 - 2 a D + a² m <= f0 - 2 a d0 + a² c      (all real a)

with mass m<=c. The optimal a=(d0-D)/(c-m) certifies the residual when c>m. No Jensen replacement is made in this check. The same constraint applies at G empty / Q=1, and after summing over fixed refined tuple subboxes.

**Strict local distinction from the Jensen cone:** eta=.04, t∈[.300,.301], y=.320, R* from (2) using B=(h-t1-2eta)/2-eta/1000=.05946. Take m=.209,D=-.188518, and distribute Y at -1 and -.525 with the unique positive masses matching m,D. The endpoint -.525 is permitted even at t1=.301 by X<=.019/.04. The actual second moment is E2=.17776495. This point satisfies the tested inherited local count cap .210721..., the product/weighted first-moment caps, and the continuum Jensen lower-cone residual exceeds .00415. But its actual second moment violates even the continuum *upper* cone by more than .0035. These inequalities are checked rationally from the Loewner interval bounds. This is a local two-point abstract measure, not an assertion that either point occurs for actual primes.

### 4. Finite witness verification

Retain all previous factorial, completion, pointwise, stop-loss and weighted first rows. Replace each integrated three-subgap matrix by (2), and optionally enforce:
- global E[R_tiny²]=(3/2)eta²;
- E[T R_tiny²]=(3/2)eta² mu for every eligible tuple (strict sh+2eta<h);
- actual selected moment cone (1) for each group, incl. Q=1.

In that option the previous polygon-vertex support is enriched with extra tiny-coordinate grid knots eta/2, eta, 3eta/2, 2eta, 3eta, 4eta whenever strictly within each old interval. Every new point obeys the old support inequalities. This is a restricted *witness search*, not an exact representation of every possible nonlinear moment point; infeasibility is intrinsically non-certifying. Real arithmetic and convex weights are not asserted to be realizable by any prime sequence.

The LP proposes a sparse candidate; the interval correction reconstructs true analytic equalities using a rational basis inverse, with uncertainty radii, and verifies all bounds with rational arithmetic. For the actual-moment cone, take the upper sum of E2 over interval-corrected weights, then the maximum of (d0-D)² over its closed interval divided by the lower c-m; require this sum <=f0. This verifies every real direction at once. The code also tries QR bases with row and weight scaling to avoid accidental ill-conditioned floating supports; the exact matrix inverse, positivity and cone checks alone certify feasibility.

## First unsupported estimate / gaps

The new second-moment system is stronger than the tested Jensen relaxation and its full coarse finite family is exactly compatible. The two fine candidate searches (without/with actual second moment) initially had floating residual zero but failed exact positivity of one chosen unweighted QR basis. Such failure is neither a certificate of infeasibility nor a witness. Weighted-basis rechecks of both fine candidates recovered positive exact weights but violated inherited linear bounds, so neither is certifying. Further details are in the quantitative section. No contradiction to actual prime estimates is proved. We continue to lack the uniform estimate V_(16,rest)^+<=.296 (S=1.10, delta=1/3000); inherited cost MV+H++ 3.244 (3.121), F=3.008 against 7/6. The smooth-only switched level .640 is prospective, not obtained. Neither Lemma Omega nor effective P0 is closed.

## Quantitative gain (or quantified obstruction)

Reproduce with the exact script (last optional argument 1 activates the actual tiny-log second moments and nonlinear witness-support enrichment, 0/absent keeps the older Jensen mode, optional tightening is zero here):

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-optimal-gap-cone.py .05 5 8 8 16000 15 1 1 0 1
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-optimal-gap-cone.py 1/24 10 8 8 40000 12 1 1 0
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-optimal-gap-cone.py 1/24 10 8 8 40000 15 1 1 0 1

| Tested system | Coarse actual second | Fine Jensen (initial) | Fine actual second (initial) |
|---|---:|---:|---:|
| Full finite columns | 165,980 | 249,202 | 661,633 |
| Sampled columns | 17,070 | 41,937 | 43,698 |
| Analytic equality rows | 97 | 153 | 183 |
| Weighted first rows | 436 | 2742 | 2742 |
| Full integrated cone groups | 83 | 301 | 301 |
| Final linear rows | 1123 | 6437 | 6134 |
| Positive candidate support | 183 | 376 | 459 |
| Floating cone residual violations | 0 | 0 | 0 |
| Exact positivity margin | >6.76e-8 | failed initial basis | failed initial basis |
| Exact all-linear slack | >8.82e-11 | not certified initially | not certified initially |
| Exact legacy count-row slack | >.00129329 | not certified initially | not certified initially |
| Exact full normalized cone slack | >.00534922 (all 83) | not certified initially | not certified initially |

The coarse result is reproduced also after adding row/column-scaled QR candidate bases: normalized full residual slack .005349227239914456, 97 equality targets, no extra tangent constraints needed. This certifies a significantly stronger finite model, including 15 additional analytic equalities relative to the previous coarse model. The exact local full-second separation >.0035 is genuinely stronger than the continuum Jensen cone; the first-mark optimal score improvement >.00286668 is redundant once the product/count cap is retained. In the fine initial runs the unweighted basis correction positivity minima were -6.06833e-5 and -1.07649e-5 respectively. Those negative minima say only that the particular correction did not yield a witness. A subsequent weighted/row-scaled basis check in Jensen mode gave positivity margin 2.8114e-9, but the exact Sloc row for tuple ((0,1),), band 1, exceeded its bound by .0018553156428383426. The corresponding actual-second recheck gave exact positivity margin 1.6227759822052522e-10 but exceeded Sloc for tuple ((1,1),), band 0 by .0003528230624042053. Thus neither fine candidate has been certified in this cycle. These are exact rejections of these particular candidate corrections, not of the analytic systems.

Lean/lake not executable here. The toy algebra, local strict inequalities, log enclosures, positivity, linear rows and cone verifications use rational arithmetic (interval certification of existence of real corrected weights), not a formal Lean proof.

## Next action

1. Complete exact interval correction at the fine resolution (try an interior LP with positive margin on inherited linear rows, or select among exact bases by all constraints rather than positivity alone; also test the original 09afc04 feasible support against R* rather than relying solely on a fresh LP extreme point) and then vary the selected band/tiny log discretization. If a new candidate fails, distinguish poor conditioning from infeasibility; use full column domain and necessary upper enclosures for any genuine separating certificate.
2. The weighted first-score refinement is provably redundant under the retained product/count bound. Merely dividing a gap into finer intervals also cannot improve (2). The next promising analytic family is a second independent tiny observable (e.g. normalized sum of squared log exponents), with joint support and mixed moments rather than arbitrary new partitioning of the same two marks. Any higher-degree mark must separately recheck the product-modulus exponent and the actual prime-power truncation.
3. Ask for audit of positive-weight T inverse, redundancy comparison, and exact selected second-moment inequality; preserve the distinction between finite compatibility and arithmetic.

## Campaign check

On December 30 current main schedule records only AM sprint 52698867986 (success), artifact 18219693501 previously SHA256-verified b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478, structure/deficits/referee audited separately at f948a53 and #159. cycle.json errors empty. Read the local artifact metadata again: estimated USD .647192 + .682728 + .133398 = 1.463318, 95,923 tokens, 3 calls, slot guard 3.636 / calculated campaign cap 50.904 USD. No anomalous usage; afternoon slot not yet due. No external paid call, rerun, quota change, main write or merge was made.

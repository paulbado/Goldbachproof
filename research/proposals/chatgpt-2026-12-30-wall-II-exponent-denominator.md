# Wall II — exact optimal exponent-budget Selberg denominator, Dickman endpoint, and all-threshold compatibility obstruction

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; independent analytic / simultaneous-deficit lane (not a paid sprint output).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source research commit:** #121 `64a3f21b517e9ee4eafe1d66f1b9c004abffa18f` (Markov lower denominator and coarse CDF); #158 `c7f94f646965fc9c2dd68736def1fd78cd1cf926` (Claude Addendum 19, comments 8222655574 / 8222682806, prefix-adapted Hilbert matrices) and preceding Addendum 18. Latest issue #1 discussion checked through 8214561124; #159 same head a84fbc5.
- **Task ID:** issue #1 / Wall II / product-level BV and joint deficits, near K=5/3.
- **Status:** proved exact limiting optimal Selberg square denominator, explicit linear Dickman endpoint bound and rational numerical bracket. **Exact finite same-witness compatibility even with every threshold in (0,1)** for the full-Euler lower caps at the fixed coarse tuple-box / selected-prefix scheme and all inherited actual-second-moment rows. This is a family obstruction, not a statement about realizability by shifted primes or a closing proof.
- **Assumptions:** ordinary Bombieri–Vinogradov in prime-count form (max over reduced residues; prior paper Assing, [On gaps between primes, Theorem 4.1/Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), pp. 14–16, 21), reciprocal-prime Mertens and logarithmic partial summation, same bounded-height uniformity and fixed strictly positive exponent intervals as source 64a3f21. All BV statements have fixed strict exponent margin. The elementary Dickman identity is derived here; no smooth-number asymptotic, GRH, EH or probabilistic hypothesis on actual primes.
- **Dependencies:** #121 6b1b7be, f87f72b, 09afc04, d3cf63c, 64a3f21. #158 Addendum 19 is a separate genuine improvement in the observable cone: truncation at min(eta,y-t0) frees modulus budget, disjoint covariance and the local 921/625 are correct by the prime-divisor support and inverse calculation. It is not implemented in the global witness below; do not confuse the two advances. The inherited critical profile A=1000/1161, K=5/3, h=1/2, selected band [K-1.414,K-1.295] is unchanged.
- **Companions:** exact denominator/Dickman/grid [190d91f9f16e6719f5b058b455c8ea139481ff33](https://github.com/paulbado/Goldbachproof/commit/190d91f9f16e6719f5b058b455c8ea139481ff33); exact all-threshold witness [eb02cecf364b607a14846abb29355582b9a1ffc2](https://github.com/paulbado/Goldbachproof/commit/eb02cecf364b607a14846abb29355582b9a1ffc2). Previous files unchanged.

## Statement

Continue the notation of 64a3f21: n=N-ell, ell prime<=P, h=1/2, a factorial tuple d of primes >P^eta with exponent t=log_P d in [t0,t1], reciprocal-prime main mass mu and row multiplier T. Define X as the distinct tiny-prime logarithmic sum divided by eta log P. In a selected prefix w<=y, with the two high primes >sqrt(P) peeled, put A=y-t0>0. For all rows omit A. Let M_delta be the normalized T-weighted mass of X<=delta (and w<=y if selected), at fixed delta in (0,1).

Choose L>0 with t1+2L<h, and define the **maximal available forbidden exponent union at this square level**

    I = (delta eta,min(eta,L)] union (A,L] [second interval selected only],

omitting empty intervals and merging overlaps. Write I=union_i (a_i,b_i]. This incorporates the gap even when A<eta; any actual tuple primes and divisors of N are excluded from sieve marks. If t0>=y the selected contribution has zero limiting mass. All a_i are positive in a nonempty pertinent box.

Let

    Z(L,I) = sum_{k>=0} (1/k!) int_{x_j in I, sum x_j<=L} prod_j dx_j/x_j.     (1)

It is a finite sum since a=min_i a_i>0; for I empty, Z=1. Then

    M_delta <= mu / Z(L,I) + o(1).                                          (2)

In fact 1/Z is the limiting **optimal** normalized formal mean of a Selberg square over the entire downward-closed divisor basis of exponent <=L supported on I, with its value at the empty sieve configuration at least 1. The same optimum holds for sums of squares in this basis with total value at that configuration >=1. It is not an assertion of optimality among arbitrary signed weights, nonlinear row observables, or all positive sieves.

Write E=prod_i b_i/a_i. Let D(x) be the CDF of the scale-invariant Poisson logarithmic sum on (0,1], defined below. With B=max_i b_i (if I nonempty),

    E D(L/B) <= Z(L,I) <= E.                                                (3)

In the pure case with U=min(eta,L)>delta eta, (2) implies

    M_delta/mu <= delta eta / [U D(L/U)] + o(1),                             (4)

where mu>0. For fixed L,U, the normalized optimal square cap divided by delta tends to eta/[U D(L/U)] as delta decreases to zero **after** the P limit. For selected A<=eta<=L the union includes (delta eta,L]; it therefore gives

    M_delta/mu <= exp(gamma) delta eta / L + o(1).                           (5)

If instead eta<A<L and eta<=L, use (3) on the disjoint intervals, obtaining exp(gamma) delta A/L. Equality of the asymptotic endpoint coefficient in (5) holds as delta->0 at fixed A>0 (the union is then exactly (delta eta,L]). At the previous example L=.09946, eta=.04 this improves the pure coefficient from 1.673 to **<1.039**, and in a selected overlap A=.02 it gives **<.717**. All statements are for fixed parameters and asymptotic P, not jointly uniform in tiny delta or an effective finite-P threshold.

## Proof or derivation

### 1. Exact finite square and limit

The absence argument is unchanged from source 64a3f21: X<=delta excludes all prime divisors in (delta eta,eta]; on a selected row an extra prime outside the tuple with exponent>A would force w>y. This is why the full union above is valid. It is larger than any previously tested subunion at the same strict L. Positive exponent lower endpoints make all insertion multiplicities bounded; none of the selected pair primes exceeds the modulus range in reverse, i.e. both are >sqrt(P) and cannot be in I.

For each actual d and N use the formal independent Bernoulli product with mean g_p=1/(p-1) on primes p in I outside dN. For the divisor family D_L = {e supported there, squarefree, log_P e<=L}, the centered subset products

    phi_e = prod_{p|e} (xi_p-g_p)/sqrt(g_p(1-g_p))

are an orthonormal basis of the polynomial span of these same divisor monomials (downward closure). At xi=0, phi_e(0)^2 = prod_{p|e}g_p/(1-g_p). Cauchy–Schwarz in this basis shows E Q²>=|Q(0)|²/G_L, where G_L=sum_{e in D_L}prod odds. The reproducing square Q=G_L^(-1)sum_e phi_e(0)phi_e achieves equality with Q(0)=1. Summing the same norm inequality proves the assertion for sums of squares. The coefficient proof in 64a3f21 gives |monomial coefficient|<=1 for this attaining score (downward closure). Its squared terms use modulus exponent at most t1+2L<h and finitely bounded prime factor count, so ordinary BV transfers this score to the actual weighted prime rows with o(1) error. No need to transfer other arbitrary scores with unbounded coefficients; their stated optimality is in the main-term algebra.

It remains to evaluate G_L. In the k-fold distinct-prime expansion, each exponent is >=a, so k<=floor(L/a); Mertens gives weak convergence of the reciprocal-prime measures on I to dx/x. Replacing g/(1-g)=1/(p-2) by 1/p is uniformly o(1) in sums there. Repeated indices contribute o(1): max reciprocal prime tends to zero and total reciprocal mass bounded. Deleting d,N removes at most O(1/a) primes of exponent >=a, giving uniformly o(1). The boundaries of the exponent boxes and the hyperplane sum x=L have Lebesgue zero measure for k>=1, and k=0 is exact. Hence G_L=Z(L,I)+o(1) uniformly in the pertinent heights and tuples. Remainder estimates are precisely the bounded-presentation BV argument of the source, so (2) follows. Monotonicity of the positive sum (1) in both I and L proves that the maximal union is optimal among its subsets at that level, replacing the Markov-based numerical cutoff optimization.

### 2. Poisson-sum coupling and self-contained Dickman normalization

Use an auxiliary Poisson random measure on (0,1] with intensity dx/x, constructed by independent Poisson measures in dyadic intervals. Its nonnegative sum S of points is finite almost surely because E S=1. Define D(x)=Pr(S<=x), D(x)=0 for x<0. For any scaled finite exponent set I, the expansion of a finite Poisson measure with intensity dx/x gives

    Z(L,I)= E * Pr(S_I<=L),   E=prod_i b_i/a_i.                             (6)

Here S_I is the sum over I of the auxiliary points. It is stochastically bounded above by B S by coupling with *all* points in (0,B]. Hence (3). This is a statement about the explicitly defined main-term integral, not a model assumption about shifted primes. For I=(delta eta,U] as delta decreases the auxiliary sum increases to U S almost surely; continuity from above of the decreasing events {S_I<=L} gives the exact endpoint coefficient in (4). The same argument applies to the overlap case eventually I=(delta eta,L].

For completeness derive D(1)=exp(-gamma) and the numerical values used below. The Laplace transform is

    phi(s)=exp(int_0^1 (exp(-sx)-1) dx/x).

By monotone construction, dominated convergence and differentiation for s>0, -phi'(s)=phi(s)(1-exp(-s))/s. Uniqueness of Laplace transforms for finite measures yields x dD(x)=dD * 1_[0,1]dx. The convolution is absolutely continuous. There are no atoms at positive x; at zero phi(s)->0 as s->infinity. Consequently D is locally absolutely continuous away from zero with x D'(x)=D(x)-D(x-1) a.e. On (0,1], D(x)=c x. To determine c, s phi(s)->c by integrating the density on (0,1] and bounding the remaining mass by s exp(-s). Also int_0^s (1-exp(-u))du/u-log s -> gamma: compare at integer n with H_n-log n using H_n=int_0^n [1-(1-u/n)^n]du/u. The difference tends to zero by dominated convergence (on (0,1), e^-u-(1-u/n)^n<=u by Bernoulli; on (1,n), divide the bound e^-u by u). Extending from integer n to real s uses the integral increment and log increment O(1/n). Thus c=exp(-gamma). In particular D(L/B)>=D(1)=c, proving (5) and its disjoint counterpart. For A<delta eta in the overlap case the union may extend even lower than delta eta, which only strengthens (5).

For a sharper pure constant evaluate at s=L/U=2.4865. On [1,2], D'(x)=c(1-log x), as follows by differentiating xD'=D-D(x-1). On [2,3],

    D(s)/c = 3-2 log 2 + (s-2)(1-log 2)
             - int_2^s (s-t)(1-log(t-1))/t dt.

The integral has a nonnegative decreasing integrand throughout 2<=t<=s<3. Use a left Riemann upper sum with 512 intervals, lower rational logarithm bounds at every point, and upper 10^-18 rounding of each contribution. Also gamma < H_1000-log 1000 < log(1.782) by the companion's rational log enclosures; hence 1/c<1.782. These yield 1/D(2.4865)<1.038640399<1.039. For A=.05 the disjoint coefficient <1.782*.05/.09946<.895838; for A=.02 the overlap coefficient <1.782*.04/.09946<.716671. The strict modulus exponent is .301+2*.09946=.49992<.5. No analytic constant is used outside its quantified regime.

### 3. Exact rational enclosure of arbitrary positive-interval denominator

Normalize L to 1 and partition it into M equal cells. Let lambda_j be the mass dx/x of I intersect (j/M,(j+1)/M], 0<=j<M. All lambda_j are finite. Round every exponent upward to (j+1)/M. The resulting compound-Poisson expansion with total rounded sum <=1 is a subset of the true simplex domain, so

    sum_{n<=M} [z^n] exp(sum_{j=0}^{M-1} lambda_j z^(j+1)) <= Z.

Round downward to j/M to obtain the reverse upper enclosure, with the zero-bin factor exp(lambda_0)=product of endpoint ratios in that cell exactly rational. For either series, with coefficients c_0=1, c_n=(sum_{j=1}^n j lambda_j c_(n-j))/n by logarithmic differentiation. Nonnegativity gives a certified lower/upper recursion by respectively rounding lambda_j and every coefficient downward/upward to fixed rational scale 10^22. The logarithm enclosures are the rational atanh series plus a geometric positive tail (24 terms after exact reduction to a ratio <=2); no floating arithmetic is used except printing. Intersect the upper G with E. Invert the positive bracket to enclose the *optimal* cap. For example I=(.6,.9] at normalized L=1 admits at most one jump; the code verifies the enclosure of exact G=1+log(3/2). The fine table uses M=2048. This finite grid provides actual error enclosures, not a numerical estimate assumed to enclose.

## First unsupported estimate / gaps

The stronger local cap and sharpness theorem do not establish a global contradiction. Below, a finite coarse abstract witness actually satisfies stronger (smaller) full-Euler caps for every threshold delta in (0,1), at the prescribed fixed refined boxes and selected band prefixes. It does not implement the later prefix-adapted J>=2 Hilbert cones of #158, joint tiny-exponent realizability, all prefix endpoints y or all arbitrarily finer t subdivisions. No finite-P effective error is extracted. First unsupported estimate remains V_(16,rest)^+<=.296 with the project's S=1.10, delta=1/3000 (different notation); inherited MV+H++ record 3.244 (3.121), F=3.008 versus 7/6. Wall II, Lemma Omega and Goldbach remain open.

## Quantitative gain (or quantified obstruction)

### Certified local upper caps

At t0=.300, t1=.301, eta=.04, L=.09946, compare pure, selected disjoint gap A=.05 (y=.350), and selected overlap A=.02 (y=.320).

| delta | Prior pure Markov cap (rounded up) | Pure optimum upper | Disjoint optimum upper | Overlap optimum upper |
|---:|---:|---:|---:|---:|
| .1 | .156728648 | .103053723 | .078567650 | .068896742 |
| .01 | .016615437 | .010375290 | .008119211 | .007142123 |
| .001 | .001671597 | .001038372 | .000815019 | .000717203 |

All new decimals are rounded outward from the exact grid certificate. For instance at delta=.001 the overlap optimal cap lies between .000714471810 (lower rounded down) and .000717202815 (upper rounded up). These are not measured prime proportions. The universal pure coefficient <1.039 is 38% below 1.673, while the overlap coefficient <.717 takes advantage of the entire contiguous forbidden interval. The simple Markov cap is now superseded by (1)-(4) for this family.

### Exact obstruction for the full continuum of thresholds

An important distinction: to prove compatibility it suffices to impose the reciprocal of the **untruncated** Euler product on the full forbidden union (the *lower* cap 1/E, not a valid arithmetic upper cap). Indeed every admissible fixed L'<(h-t1)/2 and subunion has actual optimal cap >=1/E at L=(h-t1)/2, since even its truncated denominator is at most the untruncated product of the maximal union. For compatibility the limit L at equality may therefore be used as a stronger test without claiming BV at equality. If L=0, use 1. This does not claim a witness at every possible subdivision; it is at exactly the given test boxes. Sum these nondecreasing rational lower caps against lower refined tuple masses and also retain the inherited Charlier caps. If the strengthened abstract system is feasible, no further product-level square optimization of those fixed CDF tests can refute it. Failure would not prove arithmetic exclusion.

For sampled coarse support, no point has X=0. Across all 21,845 candidate columns there are only 14 distinct positive X<1 thresholds. Since every finite-support CDF is constant between jumps and the reciprocal-Euler cap is nondecreasing in delta, checking its value at every rational jump proves all thresholds (0,1). In fact the same monotonicity holds for the lower Charlier cap intersection as its tiny reciprocal mass decreases with delta; one can directly impose every candidate threshold (and retain original five thresholds) when solving. Upper radii of corrected rational weights and lower refined cap sums certify all inequalities. Test all-row CDFs also for tuples whose upper exponents do not admit the degree-2 tiny moment; at strictly positive leftover budget the exponent-level cap still applies. If no budget remains the pure reciprocal-Euler cap is 1.

An initial five-threshold LP gave exact compatibility for its 1,868 rows and 83 cones, but failed the *new* continuum audit: 37 of 521 exact jump checks under the all-row/selected-prefix set, worst deficit .0100146982 at tuple ((6,1),), delta=.8. This was a failure of that particular witness against newly imposed rows, not an arithmetic refutation. Enforcing every candidate threshold and every relevant tuple row repaired it:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-exponent-denominator.py .05 5 8 8 20000 15 1 1 0 1
    python chatgpt-2026-12-30-wall-II-denominator-grid.py

| Quantity | All-threshold exact model |
|---|---:|
| Full candidate columns | 283,327 |
| Sampled columns | 21,845 |
| Exact analytic equalities | 97 |
| Linear inequalities | 3,587 |
| Charlier / reciprocal-Euler CDF test thresholds | 14 |
| Full actual-second-moment cones | 83 |
| Positive support | 197 |
| Exact positivity margin | >8.82e-9 |
| Exact all-linear minimum slack | >8.82e-11 |
| Exact legacy count-row minimum slack | >.00085971 |
| Explicit continuum jump checks | 644 |
| Failed continuum checks | 0 |
| Minimum continuum slack | >9.999e-9 |
| Normalized full lower-cone margin | >.00540463 |

The rational interval basis corrects true target moments rather than testing only floating equalities. The 644 checks are a separate post-solve audit with support breakpoints against the integrated full-Euler lower cap, including all tuple rows. They certify every real delta in (0,1) by the argument above; the 3,587 pre-imposed exact rows likewise cover all Charlier intersection breakpoints in that model. The 83 PSD cone check uses the actual second moment as in the source, not a Jensen surrogate. All counts of support and bands refer to an abstract finite witness only. No claim is made that actual rows satisfy the smaller full-Euler cap, or that there is an arithmetic counterexample to Goldbach. Lean and Lake are not installed here; no formal Lean proof is claimed.

## Next action

1. **Do not spend another cycle only optimizing this same CDF Selberg denominator for the fixed coarse boxes.** Exact optimum and even the deliberately smaller full-Euler bounds cannot contradict this witness family at those tested boxes.
2. Implement simultaneous prefix-adapted Hilbert J=2 actual mixed-moment support from #158 Addendum 19 with the all-threshold witness. Verify deterministic constraints on X_1,X_2 (and if helpful use the count of tiny factors in the finite marked intervals), not merely independent separate cones. Add J=1 prefix-truncated actual moments first if useful. Need exact direction of Loewner bounds on both feasibility and exclusion.
3. A different promising strengthening: disintegrate the actual tiny-factor total across full tuple subboxes and combine with the new CDF caps at all y, rather than merely summing the subbox caps. If testing finer resolution, distinguish a restricted-support failure (noninformative) from a valid necessary-constraint impossibility.

## Sprint campaign surveillance (30 December, 14:17 UTC)

The current schedule listing and artifact listing remain unchanged from 64a3f21. AM [52698867986](https://github.com/paulbado/Goldbachproof/actions/runs/52698867986) completed successfully; artifact 18219693501, SHA256 b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478, structure/deficits/referee independently audited in f948a53 and #159, no analytic/transfer in that AM artifact. Estimated cost 1.463318 USD, 95,923 tokens, three calls, no reported error; below slot guard 3.636 and campaign cap 50.904/42 calls. Workflow remains active. The 12:27 UTC PM slot is not yet listed nor is its artifact (the AM slot itself appeared about 6.5 hours after schedule); no terminal failure or additional spend observed, PM lanes not yet reviewable. No paid call/rerun, quota change, permission change, main write or merge this cycle. Earlier legacy failure 52242977483 predates the specialist sprint, not new campaign usage.

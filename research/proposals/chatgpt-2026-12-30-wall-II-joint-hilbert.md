# Wall II — threshold-adapted joint Selberg/Hilbert cones: strict local separation beyond the optimal scalar CDF and unthresholded moment tests

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado; independent analytical / joint-deficit lane, not a paid sprint-engine output.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source research commit:** #121 `393a9acd3f2e2e0dd6b931f3246f96a2e1f9f441` (precise optimal exponent Selberg denominator and all-threshold scalar obstruction); #158 `c7f94f646965fc9c2dd68736def1fd78cd1cf926` (Addendum 19, truncated prefix observable, comments 8222655574/8222682806). Issue #1 still through 8214561124; #159 a84fbc5. No new commits in those lanes at initial read.
- **Task ID:** issue #1 / Wall II / simultaneous tiny-factor and complement deficits.
- **Status:** proved a stronger necessary family of joint moment cones, including threshold-adapted truncation and the exact optimal product-level gap square in the permitted disjoint insertion space. Exact rational strict local separation from previous optimized scalar CDF and unthresholded Hilbert/gap cones. Numerical global lifting audit below; not a proof of closure.
- **Assumptions:** classical Bombieri–Vinogradov for prime counts in maximum over reduced residue classes (previously checked Assing, [On gaps between primes, Theorem 4.1/Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), pp. 14–16, 21), reciprocal-prime Mertens and partial summation. Fixed positive cutoff parameters, fixed tuple bins and fixed number J of marked observables, all BV exponent margins strict. No independence assumption for actual shifted primes, EH, or enhanced level of distribution.
- **Dependencies:** #121 1ead19e, 64a3f21, 393a9ac; #158 Addenda 18–19 (Hilbert covariance and prefix truncation independently checked). Previous witness profile A_mass=1000/1161, K=5/3, h=1/2, selected residual band [K-1.414,K-1.295]; prior scalar and actual-second cones unchanged.

## Statement

Let n=N-ell with prime ell<=P; d is an eligible factorial tuple of distinct primes with exponents >eta, t=log_P d in [t0,t1]. Let T count such tuples, mu>0 their reciprocal-prime box main mass. Define X_i=sum_{p|n,p<=P^eta,p not dividing N}(log_P p / eta)^i, for fixed i<=J. On selected rows w=log_P v is the short cofactor exponent after the two distinct high prime factors (>sqrt(P)) are removed; d divides v. At fixed prefix w<=y put A=y-t0>0. All inequalities count distinct primes for the tiny observables. Exclude negligible ell|N as usual.

For threshold X_1<=delta (fixed 0<delta<=1), put

    a=min(A,delta eta,eta), b=a/eta
    0<L<(h-t1-2a)/2,
    I=(delta eta,min(eta,L)] union (A,L]

with empty intervals omitted and overlap merged. For all-row CDFs omit A, take a=min(delta eta,eta) and omit the second interval. For an unthresholded prefix use a=min(A,eta), I=(A,L]. Assume t1+2a<h. Define the optimal finite integrated Selberg denominator Z(L,I) as in 393a9ac (Z=1 if I empty). Define the raw matrix H_J(b) of dimension J+1:

    H00=1,
    H0i=Hi0=b^i/i,
    Hij=b^(i+j)(1/(ij)+1/(i+j)), 1<=i,j<=J.

Then the actual submeasure M of selected prefix **and** tiny-log threshold satisfies

    E[T 1_(w<=y,X1<=delta) v v^T]/mu <= H_J(b)/Z(L,I) + o(1),  (1)

in Loewner order, where v=(1,X_1,...,X_J)^T. There is an analogous all-row joint threshold bound, and the unthresholded version follows with its stated a,I. Here o(1) is entrywise and hence in operator norm at fixed J. For t0>=y the selected limiting mass is zero (boundary negligibility as previously). For the full-scope J=0 scalar test use no mark budget, a=0: this recovers the preceding optimal CDF square instead of imposing an unnecessary tiny-mark deduction.

Statement (1) is a genuinely joint constraint, not the conjunction of a scalar CDF cap and an unconditional Hilbert moment cap. Both threshold and prefix restrict the representative of all tiny observables; the freed exponent budget expands the disjoint product-level forbidden sieve. It works even in the overlapping range A<eta. It gives a new necessary matrix family without requiring a stronger BV theorem.

## Proof or derivation

### 1. Cutoff on the event and disjoint main-term factorization

On a selected tuple row, every tiny prime divides v/d, because both removed primes exceed sqrt(P) and d has only primes >P^eta. Thus every tiny exponent is at most A. On a row X1<=delta, every tiny prime exponent is also at most delta eta by positivity of the sum. Consequently on the event all original X_i coincide exactly with U_i=sum_{p<=P^a,p|n,p not dividing N}(log_P p/eta)^i. The forbidden union I contains only exponents strictly greater than a, and none of its primes outside dN can divide an event row. Its two stated parts follow from positivity of X1 and of the cofactor product respectively. In particular the tiny insertion basis and the forbidden sieve variables are disjoint.

For each fixed tuple, take the normalized optimal reproducing polynomial Q on squarefree divisors of exponent<=L supported on I outside dN, constructed in 393a9ac. Q=1 on the sieve-empty configuration and its monomial coefficients are bounded by 1. Its formal main-term square norm is 1/G_L, with G_L->Z(L,I) by reciprocal-prime Mertens and the positive lower exponent cutoff. In the actual expectation of Q² times the Gram of (1,U_i), each summand contains at most 2 distinct tiny insertions and 2 sieve divisors; the squarefree union with the tuple has exponent <=t1+2a+2L<h. The number of divisor/mark presentations of a fixed union modulus is bounded in terms of the fixed positive lower exponent in I and tuple order, plus at most two tiny insertions (even though their lower exponent may tend to zero). This is ordinary max-residue BV, as in the source. Primes dividing N are removed with uniform o(1) in logarithm-weighted tiny moments and positive exponent intervals; coefficient magnitude remains bounded at fixed J. No prime p dividing N contributes for ell not dividing N, and tuple and tiny primes are disjoint by the >eta restriction.

The formal Bernoulli insertion main term factors between I and tiny marks because the ranges are disjoint. This is an identity of main-term finite prime sums, not an assumption of Poisson joint distribution on actual n. Tiny first moments tend to b^i/i; centered covariance tends to b^(i+j)/(i+j) by separating equal and distinct prime insertions and applying weighted Mertens. The denominator converges uniformly over the tuple/height exclusions. Thus E[T Q²(1,U)(1,U)^T]/mu = H_J(b)/Z + o(1). On the event Q=1 and U=X, and the remaining actual terms Q²(1,U)(1,U)^T are PSD. This proves (1). The same argument with threshold or prefix omitted proves the respective variants. The unthresholded version strictly improves the former linear-count gap/Hilbert test whenever the product-level square includes new divisor terms that make the denominator strictly larger.

In centered form H is congruent to diag(1,C_J) with C_ij=b^(i+j)/(i+j). For a rank-one local selected measure of mass m at x=(x_1,...,x_J), PSD is equivalent (for b>0) to

    m <= 1/[Z(L,I) * (1+(x-u)^T C_J^(-1)(x-u))], u_i=b^i/i.    (2)

This follows from rank-one Loewner domination after conjugation by the positive definite inverse square root. In the following tests all masses, support points, inverse matrices and strict exponent margins are rational.

### 2. Simple elementary denominator improvement

If I=(A0,L] with L>2 A0, the positive integral expansion in 393a9ac gives

    Z(L,I) >= 1 + log(L/A0) + (1/2) log(L/(2 A0))^2.           (3)

The degree-2 term includes the entire square (A0,L/2]^2, because its sum is <=L; all remaining terms nonnegative. Thus no compound-Poisson numerical approximation is needed even for the two strict separations below. The 512-cell exact grid lower/upper enclosure of 393a9ac additionally brackets the optimal denominator itself for sharper constants. No use of a sieve upper limit at the BV equality: all local numerical L have margin .00008.

## First unsupported estimate / gaps

The new joint moment cones have not been combined with a certified feasible all-threshold continuum model. Local separation proves genuine extra information but not a contradiction on all selected rows. The numerical lift below examines only J=2 **unthresholded** prefix cones together with the previous scalar CDF tests and inherited full actual-second matrices; it does not solve the threshold-dependent PSD family (1). The continuum monotonicity trick for scalar CDFs cannot be simply reused for (1) since the matrices depend on both the changing cutoff and varying means. A new argument or checked fine grid plus interpolation bounds is needed.

The first unsupported arithmetic estimate remains V_(16,rest)^+<=.296; MV+H++ 3.244 (3.121), F 3.008 against 7/6. No effective P0, closure of Mur II, Lemma Omega or Goldbach follows.

## Quantitative gain (or quantified obstruction)

### Two nested, exact local separations including the previous scalar CDF

Use t0=.300, t1=.301, eta=.04, y=.320, A=.020. Choose the local abstract normalized tiny logs x_1=.4, x_2=.04 (four equal exponent ratios .1, all positive <=1). Their total tiny exponent .016<=y-t1=.019, so the support is consistent throughout the box. These are local abstract masses, not actual prime rows or a global moment completion.

1. Unthresholded truncated prefix a=.020, b=.5, L=.07946, strict exponent .301+.04+.15892=.49992. For this point the rank denominator is exactly 1636/625. Former linear-count gap/Hilbert J=2 cap >.1605488093. Former CDF lower cap (all old intersected scalar tests including full-Euler) at x=.4 is .1608040201; CDF below .4 has zero mass. Old local scalar cap .2107210313 and weighted first .1053605156; old R* residual determinant exceeds .02523 for m=.15. The point passes all these tested local inequalities with m=.15. But (3) bounds the product-level gap/Hilbert cap by <.146087263, and the exact 512-cell denominator bracket gives cap in [.1366409625,.1368900658]. Hence m=.15 is excluded.

2. Now lower mass to m=.13, which passes even the **optimal unthresholded** product-level gap/Hilbert cone (its cap >=.1366409625), hence also the preceding local tests. Impose delta=.4 and shrink a=.016, b=.4, L=.08346, strict exponent .301+.032+.16692=.49992. The threshold and prefix forbidden intervals merge to I=(.016,.08346]. The rank denominator is now exactly 13/4. Formula (3) gives cap <.098896176, and the exact 512-cell reciprocal denominator bracket gives cap in [.0880042767,.0882198570]. Thus the new joint threshold cone excludes m=.13 even though separate old optimized scalar CDF and unthresholded J=2 gap cone both allow it. This is the promised strict separation beyond both previous families; new optimal cap is about 35.5% smaller than the optimum unthresholded bound at this point. All interval endpoints above rounded outward and all strict comparisons checked by the companion; the two coarse elementary violations independently use only rational atanh enclosures.

### 3. Exact failure to lift the previous sparse witness; broader search

The preceding 197 base columns (group, prime pattern, cofactor exponent, X1) are preserved in the companion prior-support JSON. Their original rational scalar witness was rechecked before the lift. Each column with X1=x>0 is expanded to attainable *abstract* X2 values: x²/(ceil(x)j) for j=1,2,4,8 (equal normalized logs), and floor(x)+(x-floor(x))² (as many ones as possible, then the remainder). Zero has only X2=0. These are finite point choices, not the full range of X2, and repeated equal normalized logs are abstract limits, not identical integer primes. The resulting 827 columns have 149 equality rows, adding the global and each eligible tuple's exact raw moments E[X2]=1/2, E[X1 X2]=5/6 and E[X2²]=1/2 after dividing by its main mass. In particular the former witness cannot just be carried over with one of these choices.

A phase-I LP found a separating functional; the stored dual is rational, and its exact verification uses **no** LP status. For every one of these 827 columns c, y·c>=0 (minimum exactly zero); for every possible equality right-hand side in the enclosed analytic target box, y·target <= -4056195864168147136450797/24025000000000000000000000000 < -0.0001688. This certifies infeasibility of this particular restricted finite lift even ignoring inequalities. Neither support outside the prior 197 base columns nor the other possible X2 coordinates has been excluded.

Reproduction from the verified dual, in the directory with the companion files and the preceding denominator-grid.py:

    GOLD_SEED_JSON=chatgpt-2026-12-30-wall-II-prior-support.json GOLD_SEED_ONLY=1 GOLD_VERIFY_DUAL_JSON=chatgpt-2026-12-30-wall-II-prior-lift-dual.json GOLD_HG_MODE=count OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u chatgpt-2026-12-30-wall-II-joint-hilbert.py .05 5 8 8 1 1 1 1 0 1

The expanded exploration uses 5 selected/cofactor bands, 41 tuple boxes, 134 new unthresholded J2 PSD groups, 83 prior actual-second groups, 436 weighted tiny rows. A 9292-column seeded grid mode (64-cell upper denominator endpoints, lower Loewner RHS for a conservative *sufficient* compatibility test) solved its scalar relaxation, but initially violated 10 Hilbert cones, worst normalized eigenvalue -0.00727255. The cutting-plane/global certificate search and a 12688-column Euler-only comparison had not produced an exact witness or an exact full-model separation within this cycle. A 49354-column count-only run was stopped without a result. No claim of infeasibility from solver timeouts, floating eigenvalues or restricted search. In particular the threshold-adapted global matrix constraints (1) still have to be implemented.

Reproduction of both strict local separations by exact interval arithmetic:

    python -u chatgpt-2026-12-30-wall-II-hilbert-gap-test.py

Lean/lake unavailable in this execution environment, so no formal certification claimed. No external paid API call made.

## Next action

Extend the spatial support, treat X2 continuously (rather than only five candidates), and add the threshold-dependent matrix rows at rational thresholds. For a negative continuum result, use valid outer matrix caps (denominator *lower* endpoints), bound missed thresholds/columns with rigorous interval subdivisions, and extract a rational dual valid on every admissible log partition. For a positive existence result, certify actual full cone slack and all thresholds separately; a grid-only witness is not enough. The restricted dual above is not an estimate of V^(+) for actual primes.

## Campaign / sprint coordination (30 Dec, afternoon cycle)

No second wallii-sprint run/artifact returned by the schedule query for main 715bb7a as of this cycle, despite the nominal 12:27 UTC slot. This is a delay, not a known terminal failure (the morning run also started late). The morning artifact 18219693501 (run 52698867986) had already been read and independently audited; estimated $1.463318, 3 calls, 95923 tokens, no new charge observable. The $60 indicative budget and $50.904 computed ceiling / 42-call maximum stand unchanged. No workflow dispatch, rerun or cap change. Continue independently; lanes not conflated with ChatGPT's analytical contribution above.

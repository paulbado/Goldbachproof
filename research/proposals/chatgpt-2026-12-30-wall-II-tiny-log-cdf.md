# Wall II: linear tiny-log CDF bound at the BV product level and disjoint count-square completion

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytical / joint-deficit lane (not a sprint-engine output).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source research commit:** #121 `d3cf63c21ff5dfbf855fbb29b6709d8c3f97b454`; #158 `adf5c12b4e6514ef896d4101acb69918d950f297`, discussion 8221071270 (Hilbert tiny-log observables), 8221098384 (Claude's independent audit of Addendum 18), 8220672001 (audit of previous #121 cycle). Issue #1 latest comment 8214561124 at initial read. #154, #138 and #159 checked for new relevant dependencies.
- **Task ID:** issue #1 / Mur II / joint-deficit analytic completion near K=5/3.
- **Status:** proved new conditional CDF upper estimates in the ordinary BV range, including a linear small-threshold bound; strict local separation from the J=2 Hilbert moment cone and from previous scalar gap estimates; exact finite compatibility certificate at coarse resolution for the inherited actual-second-moment model plus the new CDF rows. Not a distribution theorem for all primes, not a Wall II closure.
- **Assumptions:** ordinary Bombieri–Vinogradov (maximum over reduced residue classes, as in Assing, [On gaps between primes, Theorem 4.1 and Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), PDF pp. 14–16, 21, previously checked); Mertens for reciprocal primes and weighted partial summation. All new tests use fixed strictly positive exponent intervals and fixed strict BV margins, not growing moment order or individually uniform AP error.
- **Dependencies:** #121 6b1b7be, f87f72b, 69c3d3e, 09afc04, d3cf63c; #158 Addendum 18 and comments above; previous exact coarse outer pattern, same saturation profile A=1000/1161, h=1/2, K=5/3, selected w band [K-1.414,K-1.295]. The new analytic CDF theorems are independent of saturation and work for every fixed tuple box satisfying their stated budget.
- **Companion code:** commit [14e932353b8c242704d6a52c8eb5774a54cdef6e](https://github.com/paulbado/Goldbachproof/commit/14e932353b8c242704d6a52c8eb5774a54cdef6e), standalone successor to the optimal-gap-cone companion, original unchanged.

## Statement

Set n=N-ell for prime ell<=P, with N in the project's bounded-height range. Normalize by pi(P), exclude ell|N (negligible), and fix a box of distinct-prime tuples d|n with each prime exponent >eta, t=log_P d in [t0,t1]. T counts the eligible tuple choices, mu is its reciprocal-prime main mass including multiplicity factorials. Define X=eta^(-1) sum_{p|n, p<=P^eta} log_P p, counting distinct primes. The identical upper bounds hold for the tiny log counting multiplicities, since it is at least X.

For selected rows with a distinct high pair q,r>sqrt(P), let v=n/(qr) and w=log_P v. A fixed prefix w<=y has no extra prime (outside d) of exponent in G=(a,b] with a=y-t0>0, provided d is drawn from v and b<h. Use the same selected factorial measure T as in the previous notes. The null boundary t0>=y has zero limiting selected mass. For the unselected/all-row CDF there is no gap. Write M for the weighted mass of X<=delta (and w<=y on selected rows); throughout delta is fixed in (0,1) before P tends to infinity.

**A. Disjoint count-square caps.** Define F_k(lambda)=1/(sum_{j=0}^k lambda^j/j!). If t1+2k eta+2l b<h, then

    M <= mu F_k(lambda_s) F_l(lambda_g) + o(1),           (1)

where lambda_s = log(1/delta) + [log(min(delta eta,b)/a)]_+ from the union of (delta eta,eta] with G intersect (0,eta], and lambda_g = [log(b/max(a,eta))]_+. The convention [log(u)]_+ = max(0,log(u)). For all rows omit G and take l=0. All terms depend on fixed parameters, not P or N. If only the first interval is used, t1+2k eta<h suffices.

**B. Selberg exponent-budget cap.** Choose 0<L<(h-t1)/2 and delta eta<U<=min(eta,L). Let I=(delta eta,U] optionally union a selected forbidden gap (a,b] with b<=L. Merge overlapping intervals, write I as a disjoint union (a_i,b_i], put len(I)=sum_i(b_i-a_i). If len(I)<L, then

    M <= mu * prod_i(a_i/b_i) / (1-len(I)/L) + o(1).      (2)

Take the minimum with 1 and every available count-square cap. In particular for all rows and every fixed t1<h choose U=min(eta,L/2). For delta eta<U, (2) gives the stronger endpoint estimate

    M/mu <= delta eta / [U(1-(U-delta eta)/L)] + o(1)
          <= delta * eta/[U(1-U/L)] + o(1)                (3)

when mu>0. Thus every weak limiting tuple-weighted distribution with positive mass under these hypotheses has no atom at X=0 and is O(delta) near zero, not merely O(1/log^k(1/delta)). This last conclusion takes P to infinity first, then delta down to zero; it does not assert a finite-P bound uniform in arbitrarily tiny delta.

## Proof or derivation

### 1. Event containment and factorial moments

If X<=delta, not one distinct tiny prime of exponent strictly larger than delta eta divides n. For the selected prefix, if an extra prime outside d divided v with exponent >y-t0, then log_P v>=log_P d+log_P p>y. Every prime of exponent <h dividing n is a divisor of v, other than none of the two high pair primes. Excluding d and N from the sieve prime sets therefore yields the required absence. If t0=y, only the limiting zero-boundary tuple hyperplane contributes; for a fixed positive-dimensional box its reciprocal-prime measure is zero. (With no selected prefix, no such convention is needed.)

For each fixed tuple and disjoint sets of primes outside dN, the reduced residue is ell=N mod d times the extra squarefree divisor. The formal main-term probability for an extra prime p is g_p=1/(p-1). In both proofs only moduli with product exponent at most t1+2k eta+2l b or t1+2L occur, hence below h by a fixed margin. All constituent primes have positive lower exponent bounded away from zero (tuple primes >eta, sieve primes >min(delta eta,a)). Thus the number of presentations of a given modulus as a tuple and one or two sieve divisors is bounded by a constant depending on the fixed parameters. The coefficients used below are uniformly bounded for each such choice. Summing the absolute AP errors with classical max-residue BV gives o(pi(P)), uniformly in the project's heights. The number of excluded rows ell|N is O(log P), with T bounded at fixed eta. The corresponding main-term exclusions of primes dividing d or N are o(1) in positive exponent intervals: at most O(1/min exponent) such primes divide either integer, each reciprocal term tends uniformly to zero. No Poisson independence is assumed for actual prime-indexed rows.

### 2. Charlier optimal count square and product

In the independent-insertion main terms, the finite factorial moments up to any fixed degree of a count on a positive exponent interval converge to those of a Poisson variable with mean the interval's reciprocal-prime mass. This follows by expanding distinct prime insertions, with all repeated-prime errors o(1) since the maximum g_p tends to zero and the sum of g_p is bounded. Disjoint categories have product moments in this algebra. For lambda>=0 expand

    exp(-lambda z)(1+z)^n = sum_{j>=0} P_j(n) z^j.

For a formal Poisson count Z, taking the expectation of the product of two generating functions gives exp(lambda z w). Therefore E[P_i(Z)P_j(Z)]=1_{i=j} lambda^j/j!, and P_j(0)=(-lambda)^j/j!. On polynomials of degree at most k, Cauchy–Schwarz implies that the smallest E[Q(Z)^2] with Q(0)=1 is F_k(lambda), with equality for the normalized reproducing kernel (the sum of P_j(0)P_j(Z)/(lambda^j/j!) divided by sum lambda^j/j!). The case lambda=0 uses Q=1.

Let Z_s count primes in the union of the tiny forbidden interval with the portion of G below eta, and let Z_g count the portion above eta. On the selected CDF event Z_s=Z_g=0, so Q_k(Z_s)^2 Q_l(Z_g)^2=1. Elsewhere it is nonnegative. In the squared expansion each distinct prime contributes at most once; there are at most 2k tiny and 2l larger added primes and the stated BV level applies. Expectations tend to the product of the two norms by the factorial-moment calculation. This proves (1) with the precise logarithmic union masses, even when the first interval overlaps G. It is the optimal product of separate degree-bounded count scores, not claimed optimal over all bivariate polynomials or product-modulus sieves.

### 3. Product-level Selberg score, bounded coefficients, and the linear endpoint

For a fixed tuple d and N let S be the eligible finite set of primes in I. In the formal Bernoulli product algebra let xi_p be the divisibility indicator, with mean g_p=1/(p-1). Define the downward-closed family D of squarefree divisors supported on S with log_P e<=L. The orthogonal centered basis indexed by e in D has products of (xi_p-g_p)/sqrt(g_p(1-g_p)). Reproduction at the all-zero vector gives the explicit normalized polynomial

    Q(xi) = [sum_{e in D} prod_{p|e}(g_p-xi_p)/(1-g_p)] / G_L,
    G_L   = sum_{e in D} prod_{p|e} g_p/(1-g_p).

Every term takes its odds weight at xi=0, so Q(0)=1. Orthogonality of different centered subsets and E[(g_p-xi_p)^2]/(1-g_p)^2=g_p/(1-g_p) give exactly E Q²=1/G_L. This construction uses no approximation for its formal norm. It can also be checked by direct algebra (companion's rational 4-variable toy: 9 allowed subsets, norm 96/169, all monomial coefficient magnitudes <=1).

For a monomial xi_f the magnitude of its coefficient is

    prod_{p|f}(1-g_p)^(-1)
      * sum_{e in D, f|e} prod_{p|e/f}g_p/(1-g_p) / G_L.

This is <=1: expand the first product as a sum over all divisors of f of the odds weights; their products with e/f belong to D by downward closure and are distinct. Consequently even the P-dependent coefficients obey the bounded presentation argument of §1. In Q² the product of any two supported moduli has exponent <=2L. This uses the exponent budget rather than bounding the number of primes by their maximal size. Q² majorizes the CDF event.

For the denominator write G_all=prod_{p in S}(1-g_p)^(-1). The ratio G_L/G_all is exactly the probability that sum_{p in S} log_P(p) xi_p<=L under the *formal* Bernoulli product, since the odds weights normalized over all subsets produce inclusion g_p. The formal mean of this sum is len(I)+o(1) by Mertens partial summation, and G_all=prod_i(b_i/a_i)+o(1) by Mertens and sum g_p²=o(1). Markov therefore gives

    G_L >= G_all (1-len(I)/L-o(1)).

Since the parenthesis has a fixed positive limit, insertion via BV of the finite square gives (2), with uniform o(1) at fixed parameters even if d,N vary. This proves (3) by choosing U as stated. For fixed delta the cap can be tightened by choosing U=min(eta,(L+delta eta)/2), the maximizer of U(1-(U-delta eta)/L) on the allowed interval when delta eta<L. The code evaluates this choice and a small set of additional joint-gap cutoffs. To pass to a weak limiting measure and bound the mass of X=0 (or X<=delta), use open neighborhoods with threshold delta'>delta followed by delta' decreasing; all bounds invoked for fixed delta' under the same strict exponents, and (3) is continuous. In particular a positive atom at zero is impossible, though not a new proof of the Hilbert infinite-degree implication.

## First unsupported estimate / gaps

The new CDF family is mathematically stronger locally, but the inherited coarse outer relaxation remains exactly compatible even when the CDF rows and global/tuple actual tiny-log second moments are imposed on the same finite support. The global J>=2 Hilbert observable system of #158 is NOT implemented in this witness; only the local rank-one comparison below uses J=2. No fine-scale certificate for this expanded model was attempted this cycle. Remaining first unsupported uniform estimate: V_(16,rest)^+<=.296 (S=1.10, delta=1/3000 in the project's different parameter notation). Inherited MV+H++ cost 3.244 (3.121), F=3.008 versus 7/6. Neither a uniform deterministic contradiction nor an effective P0 follows. No closure of Mur II, Lemma Omega, or Goldbach.

## Quantitative gain (or quantified obstruction)

**Strict local separation from the two-observable Hilbert cone.** At eta=.04, t0=.300, t1=.301, y=.350, evaluate a local abstract selected mass m=.20 at exactly one positive tiny log exponent ratio x=.10 (X1=.1, X2=.01). With centered Y=(.1-1,.01-1/2), C_ij=1/(i+j), and disjoint gap (a,b]=(.05,.05946], the rank-one J=2 cone permits

    m <= [1/(1+log(b/a))]/[1+Y^T C^(-1)Y] > .27893404.

The tested old scalar count cap exceeds .30830 and weighted first cap exceeds .38537 (m*x=.02). But at t1+4eta=.461<h, the pure tiny degree-2 square gives m<=.167967459, violated by >.03203254. Selberg with L=(h-t1)/2-eta/1000=.09946 and U=.04 improves this to m<=.156728648, violated by >.04327135. All these local comparisons have rational or rational-log-enclosed margins. This is a local abstract row mass, not a counterexample made of actual primes or a globally compatible pattern for J=2.

| Tiny threshold delta | Charlier k=2 upper cap | Selberg (pure tiny interval) cap |
|---:|---:|---:|
| .1 | .167967459 | .156728648 |
| .01 | .061694249 | .016615437 |
| .001 | .031479905 | .001671597 |

The linear asymptotic coefficient for this fixed L,U is L/(L-U)<1.673. Thus the ratio in (3) tends to at most 1.673 delta from below. No arbitrarily high moment order at fixed eta has been used.

The genuinely joint product also helps: for eta=.04, t in [.200,.201], y=.260, delta=.4, take k=l=1, a=.06, b=.10946. Disjoint intervals yield the upper bound

    1/[(1+log(2.5))(1+log(.10946/.06))] < .325904.

This is smaller than the independently tested pure tiny CDF cap .40579426 and the inherited scalar gap envelope .419090481. The strict budget is .201+.08+.21892=.49992<h.

**Numerical witness (not arithmetic feasibility).** Remove all zero-tiny-log columns, discretize the support with five additional CDF thresholds (1/20,1/10,1/5,2/5,4/5) and a small positive knot eta/40, and retain the previous mass/mean/factorial/completion, weighted-first, stop-loss, and full second-moment constraints. Add global CDF rows and conditional all-row/prefix CDF rows, integrating lower caps on fixed refined tuple boxes. We use conservative *lower* cap enclosures (upper logs in the positive denominator, lower subbox masses; rational lower rounding); hence feasibility certifies compatibility with the actual larger caps. Infeasibility of this restricted support or lower-cap system would not certify arithmetic exclusion. The integer choices k,l and finite Selberg cutoff options are fixed for each subbox. No probability distribution on actual primes is constructed.

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-tiny-log-cdf.py .05 5 8 8 20000 15 1 1 0 1

| Quantity | New combined CDF model |
|---|---:|
| Full candidate columns | 283,327 |
| Sampled candidate columns | 21,845 |
| Exact analytic equality rows | 97 |
| Linear inequalities | 1,868 |
| Extra CDF rows relative to prior coarse 1,123 | 745 |
| Full selected actual-second-moment cones | 83 |
| Positive support | 160 |
| Exact positivity margin | >2.49e-8 |
| Exact all-linear minimum slack | >8.82e-11 |
| Exact legacy count-row minimum slack | >.00085970 |
| Exact normalized full-cone margin | >.00540463 |

LP floating results guide a rational interval-corrected feasible basis, but all reported certificate assertions use exact rational arithmetic (all analytic target intervals, all linear bounds, and all 83 nonlinear lower-cone residuals, as in d3cf63c). An initial Charlier-only run without the Selberg addition was also certified (167 support, positivity >3.92e-7, 1,868 linear inequalities, cone margin >.00540463). Both the finite Selberg toy and local strict cone comparison were checked independently of the LP. Lean/lake are not installed in the execution environment; no Lean certification is claimed. The finite tests are a check of the strength of the model, not a Goldbach verification or proof.

## Next action

1. Upgrade the coarse witness to simultaneous CDF constraints and the J=2 and higher tiny-observable Hilbert matrices, enforcing the actual mixed moments on the same support (with the deterministic constraint X_j<=X_1^j for j>=1 and 0<=X_j<=X_1). Do not claim compatibility with those additional global constraints before a certificate.
2. Replace the Markov lower bound for the truncated Selberg denominator by rigorously integrated compound-Poisson exponent-sum CDFs (or upper tail majorants) at fixed positive exponent intervals, with strict product-level BV. This can improve the linear endpoint constant and joint-gap cutoffs without increasing the maximum modulus. Prove the required integral inequality first, then test whether it changes the global model.
3. Complete the exact fine-resolution feasibility/exclusion analysis; distinguish lower-cap restricted-support incompatibility from valid arithmetic upper-envelope contradiction.

## Campaign check (30 Dec, at 13:15 UTC)

The current main schedule and repository artifact listing show AM run 52698867986, success; artifact 18219693501 (previously SHA256-verified b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478). Structure/deficits/referee already separately audited at f948a53 / #159; cycle.json errors empty. The AM file list does not contain analytic.md or transfer.md, which belong to a future/different slot; no certification of those lanes. The AM cost estimate is .647192+.682728+.133398=1.463318 USD, 95,923 tokens, 3 calls, below the slot guard 3.636 and campaign cap 50.904 USD (42 calls). The 12:27 scheduled PM run has not appeared in the available schedule or artifact listing, so it may be delayed by GitHub (AM artifact arrived only at 07:10). No terminal PM failure is visible; monitor, do not rerun. No paid API calls, no paid reruns, no budget modification, no main modification or merge by this cycle.

# Wall II: largest-prime stratification below 5/24 and exact third Dickman band

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / transfer, independent of paid specialist lanes).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** 9569f4fe106c355689479adb5635ec34f3acb68d (PR #121).
- **Task ID:** issue #1 / Mur II / complementary cofactors and joint conditional deficits.
- **Status:** proposed uniform asymptotic inequality with classical BV and inherited switched square; independent review pending. Separate, explicitly hypothetical higher-level criterion for the I-band, NOT for the full Wall II. Neither Omega nor Goldbach closed.
- **Assumptions:** ordinary prime-count Bombieri--Vinogradov (Evertse, [MasterMath Analytic Number Theory Ch. 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf), verified prime-count form with Li and max over reduced residues to sqrt(P)/log^B P); PNT, reciprocal-prime and logarithmic Mertens; the uniform singular harmonic normalization and arbitrary-subset switched upper square of 546c4e6. The separate conditional comparison assumes a stronger switched envelope on smooth cofactors. For the function rho see [Encyclopedia of Mathematics, Dickman function](https://encyclopediaofmath.org/wiki/Dickman_function); the weighted identity needed here is derived directly below rather than importing an unweighted smooth-number asymptotic.
- **Dependencies:** [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform normalization), [539a996](https://github.com/paulbado/Goldbachproof/commit/539a996edb3cd3de2717603711068b054a83b265) (prime log debit), [ed1bb88](https://github.com/paulbado/Goldbachproof/commit/ed1bb88469aef1c33850a5b66f82f90424321e68) (gap quadratic majorant; old large-prime cap and conditional comparison), [969ce7f](https://github.com/paulbado/Goldbachproof/commit/969ce7fc52e47c94c2c5eef1ccc5d4a1e3939f15) (two-prime canonical marks and first residual Dickman band). Claude #154 still at abb1df48b9654af53c0a3828872fd07f86dde005, independent audit of these recent marked results pending.

## Statement

P prime, N even, K=log_P N in [5/3,42/25], L=log P, m=pi(P)-1. A row is an odd prime ell<=P and n=N-ell. An I-pair is a distinct unordered pair of high primes sqrt(P)<q<r<=P, qr|n, s=log_P(qr) in I=[s0,s1]=[1.295,1.414]. There can be at most one such pair per row because 1.295+.5>1.68. Set v=n/(qr), w=log_P v, a=K-s1, b=K-s0, c=5/24 and c0=13/100.

The old smooth class consists of v whose largest prime factor is <=P^c. The preceding two-prime method gives a uniform leading upper coefficient .890710657369 for its weighted pair mass. We now use a different disjoint partition of the same class:

1. v with largest prime at most P^c0 (very smooth);
2. v with largest prime p=P^t for c0<t<=c (middle-largest-prime class).

On class 2, p is chosen by its unique value, even if p^2 divides v. No assumption that p is greater than sqrt(v) is made. In this range w<=.385<3*c0, so v=p*e with e<=p^2 and P^+(e)<=p, and the forbidden gap excludes all primes above p even when e exceeds p. This extends the prime-only marking below the previous cutoff c without overcounting. Class 1 requires the third Dickman band (two simultaneous large divisors).

Define rho(z) for 0<=z<=3 by
    rho(z)=1                              (0<=z<=1),
    rho(z)=1-log z                        (1<=z<=2),
    rho(z)=1-log z+integral_2^z log(u-1)/u du (2<=z<=3).

The following is the new uniform upper coefficient (rational certificate below):

    (1/m) sum_(smooth I-pairs) s <= .822407923836+o(1).

This decreases the previous .890710657369 by .068302733533. The method is an alternative bound for the same smooth class; do not add both gains.

## Proof and hypothesis audit

### 1. Third band for the singular harmonic measure

Write mu_N(v)=S(N)/v times prod_(odd p|v)(p-1)/(p-2), zero when (v,N)>1, with S(N) as in 546c4e6. The inherited uniform formula is sum_(v<=Y)mu_N(v)=log Y+O((1+log L)^3) for Y>=1. Each fixed collection of at most two distinct primes >P^c0 that are coprime to N satisfies mu_N(d*h)=(mu_N(h)/d)(1+O(P^-c0)); even if h shares a factor with d, the new local factors differ from 1 by O(P^-c0). Conversely, primes dividing N have negligible reciprocal mass in this fixed exponent range.

For w<=b<=.385<3*c0, at most two distinct primes >P^c0 divide v. Exact inclusion-exclusion gives the indicator of P^+(v)<=P^c0 as one minus the sum of large prime divisor indicators plus the sum of indicators of products of two distinct such primes, unordered. No term of order three can be nonzero. The harmonic cumulative (divide by L) at P^w therefore converges to

    C(w)=w-int_(c0)^w (w-t) dt/t
              +(1/2)*int_(t1,t2>=c0,t1+t2<=w)
                     (w-t1-t2) dt1 dt2/(t1*t2),

where integrals over empty regions are zero. To justify applying the inherited harmonic formula uniformly to residual v/d, its normalized error is O((1+log L)^3/L), then summed with the bounded reciprocal mass of at most two marks in [c0,.385]. The diagonal primes have reciprocal-square mass o(1), so replacing unordered distinct pairs by half the two-dimensional rectangle integral is valid. Moving limits follow by bracketing rectangles; all coordinates of large primes are bounded away from zero, their main measure has bounded continuous density, and all boundary lines have zero two-dimensional measure. This holds uniformly in N, not merely at fixed w or generic N.

Differentiate the cumulative expression. With z=w/c0, the derivative of the second-order cumulative term is half the integral of 1/(x*y) over x,y>=1, x+y<=z. This term vanishes at z=2 and its derivative with respect to z is (1/2)*int_1^(z-1) dx/(x*(z-x))=log(z-1)/z. Hence C'(w)=rho(w/c0), exactly as stated. In particular rho is continuous, nonnegative (it is the density of a positive limiting measure), and nonincreasing on [0,3]: derivative -1/z on (1,2), and -(1-log(z-1))/z on (2,3). This is a harmonic singular-factor identity, not a probabilistic law for actual prime-labelled rows.

For the middle-largest-prime class, fix p>=P^c0 and write v=p*e. Since w<=.385<3t, e<=p^2. The condition P^+(e)<=p is now exactly an inclusion-exclusion with only one prime exceeding p, as in 969ce7f. The same uniform harmonic argument gives density rho((w-t)/t) after scaling by 1/p. The largest prime value uniquely determines p regardless of multiplicity; the possible repeated p in e does not require an extra mark. Sum over p by reciprocal Mertens to obtain joint singular harmonic measure rho((w-t)/t) dw dt/t on c0<=t<=c, a<=w<=b. The inequality a>c holds throughout the entire K band, so this support has no t-dependent lower w endpoint. The tiny error w=K-s+O(P/N/L) contributes o(1) by absolute continuity and bounded densities.

The switched-square upper bound from 546c4e6, valid over arbitrary subsets of cofactors, gives actual count envelopes respectively
    2 rho(w/c0)/(.5-w) dw,
    2 rho((w-t)/t)/(.5-w) dw dt/t.
Both are for actual pairs, not a lower bound; their union is the original smooth class. If an improved level theta>.5 were genuinely transferred on this smooth class, the same derivation would replace .5 in the denominators by theta. No such replacement is asserted unconditionally.

### 2. Conditional BV constraints on the middle class

For fixed p, discard ell|N (at most O(L) rows, negligible normalized cost). The mark p, any other distinct prime j<=sqrt P dividing n, and high primes q,r are all disjoint except that j=p is expressly excluded. If the row has this largest-prime mark, every such j divides e. Thus j>p is forbidden by smoothness, and p*j>P^b is forbidden by magnitude. Put

    alpha=min(t,b-t), beta=(.5-t)/2,
    R_p={prime j: P^alpha<j<=P^beta/L^C, j not dividing pN}.

All R_p are absent from the marked row. Note that this does NOT require p to be the largest prime of the entire residue n (q and r are much larger), just of v. The key new threshold is alpha=min(t,b-t), not b-t alone.

The exact finite square from ed1bb88, with A_j=1/(j-1), G=1+sum_(R_p) A_j/(1-A_j), and lambda_j=1/((1-A_j)G), majorizes the avoidance indicator by (1-sum lambda_j 1_(j|n))^2. For main terms of the prime-label counts conditioned on p|n, its normalized expectation is 1/((p-1)*G) by direct expansion and multiplicativity of phi. All moduli p,p*j,p*j*j' are within the shortened BV level; if a modulus has p not uniquely largest, it still has at most three distinct prime factors, hence at most six presentations (choose which factor is p and order the other two). Coefficients are bounded. This removes the larger-mark hypothesis from the prior multiplicity argument. Summing over p in any fixed interval and applying BV therefore gives o(1) normalized error. Uniform Mertens yields count cap per reciprocal-prime mark
    F_K(t)=1/(1+log_+(beta/alpha)).
Here alpha is uniformly positive on [c0,c], as b>=.37166...; all excluded reciprocal masses for factors of N are negligible. No boundary singularity in this interval.

The log debit of 539a996 applies independently: on ALL rows with p|n, sum distinct log factors j not dividing pN up to sqrt(P)/(p L^C). The pointwise total, plus log_P p and the selected pair weight s if present, never exceeds K. This holds even if p^2 divides n. BV on p and p*j gives conditional mean small log exponent .5-t+o(1), uniformly in t. Thus the weighted marked marginal is at most K-.5 per reciprocal-prime mark, just as for p>c, again with bounded representation multiplicity.

### 3. Local optimization and non-overlapping union

Subsequential limiting actual joint measures are absolutely continuous against the harmonic envelopes. The rectangle constraints in section 2 imply for almost every t that the density g(w) satisfies
    g(w)>=0,
    g(w)<=2 rho((w-t)/t)/(theta-w),
    integral_a^b g<=F_K(t),
    integral_a^b (K-w)g<=K-.5.
Here theta=.5 unconditionally. The formal conditional case uses exactly the same ordinary BV restrictions, plus the hypothesized smooth-only level theta. No strengthened BV for the conditional marks is required.

Maximize the weighted mass with the first two constraints by filling the highest weights K-w first, respecting the density cap and the count budget; take the minimum with K-.5. Equivalently in s=K-w coordinates, fill from s1 down to s0. The very smooth piece is bounded separately by its weighted envelope, irrespective of any other constraints. On p>c, keep the previous ed1bb88 bound D_large(K). These are disjoint classes, hence one may sum their upper coefficients. In particular no gain is counted twice against the previous composite-mark bound, nor against the existing global log budget.

Uniformity: take any sequence of admissible N,P, pass to a subsequence along which K converges in the compact interval, and use the uniform normalization, rectangle moment inequalities and weak limiting envelopes above. The grid certificate bounds each limiting height, including endpoints, with fixed rational gaps. This proves a uniform little-o without supplying a finite effective P0. Prime 2 or ell|N affects O(L/m) pair mass. No use is made of a bad-family hypothesis or of a conjectural distribution of labels.

### 4. Exact rational certificate

Use K subintervals of width (K1-K0)/20, t and s mesh at most .00025. Work in s coordinates, for which support is fixed. Put w_min=K_min-s_max, w_max=K_max-s_min. For a t-cell [tl,th], upper alpha=min(K_max-s0-tl,th), lower beta=(.5-th)/2. Thus the maximal conditional count budget on the cell is bounded above by the expression for F with these endpoints. On each s-cell upper bound the count density with rho((w_min-th)/th) and denominator theta-w_max. Since rho decreases and all denominators are positive, this is a valid upper on the full t,s,K cell. Fill these panel capacities greedily from highest s, charging the upper s endpoint and rounding the capacity, count budget and weighted contribution upward. It gives an upper bound even if the continuous optimum lies inside a cell. Minimize with K_max-.5; multiply by upper reciprocal mark cell mass (th-tl)/tl. On the very smooth class apply the same envelope, replacing rho argument by w_min/c0, and no count budget. This proves a uniform computation rather than relying on an endpoint guess for the new envelopes.

For rho(z), use a 1/1000 grid from 1 to 3. The upper enclosure is 1-minus-lower-log plus an upper right Riemann sum for the third-band integral. The derivative of log(u-1)/u is [u/(u-1)-log(u-1)]/u^2>0 for 2<=u<=3, so the right rectangles are valid. For non-grid z evaluate at the grid point below z, using monotonicity. Logs from the positive atanh series with geometric remainder, after powers-of-two reduction, are rounded outward to 10^-12. All capacities and weighted cell integrals are computed with integer arithmetic on common denominator 6000000 for exponents. D_large is bounded at each K subinterval's upper endpoint by its known monotonicity in K, with a fresh rational Riemann sum, step .0005 in t, using the old closed-form bathtub and alternating Taylor lower exponential. Thus the simultaneous K bounds do not combine unrelated worst heights. The previous proof used a finer .00005 large-mark mesh at the endpoint; the coarser mesh here remains an upper bound.

| Smooth-only switched level theta | Uniform upper coefficient, smooth contribution | Uniform upper coefficient including large-mark contribution |
|---|---:|---:|
| .500 (classical BV) | .822407923836 | 1.413578264040 |
| .655 (hypothetical) | .564803904675 | 1.161975545338 |
| .653 (hypothetical) | .568122966834 | 1.165315961417 |

The two hypothetical comparisons are strictly below 7/6, by .004691121328 and .001350705249 respectively (rounded down). Thus a uniform smooth-only switched level .653 is sufficient for the I-band benchmark under its stated transfer hypothesis, instead of the previous .662. The classical-BV combined bound is still weaker than the independent global log budget K-.5; no claim of a global improvement follows from the last column at theta=.5. The first column's unconditional smooth improvement is genuine and can be used in a finer joint constrained optimization.

For example on the bottom K cell at theta=.5 the middle and very smooth upper coefficients are .540243467140 and .282164456696. On the top K cell at theta=.653 the respective upper coefficients are .412618619802 and .137875180243. This demonstrates that the estimates follow the actual changing height, rather than subtracting incompatible endpoint bounds.

**Finite checks.** The rational enclosures completed locally. At P=nextprime(10^8), 114 constructed actual prime-labelled rows in the newly marked range passed the exact largest-prime and exponent tests, 78 with nonempty forbidden gaps at the unshortened cutoff, 16 with repeated largest prime in the residual; no forbidden divisor appeared. Also 19,056 exact integers across three finite smooth cutoffs verified the two-distinct-prime inclusion-exclusion identity. These tests concern the finite identities, not the asymptotic or the hypothetical transfer. Lean/lake were not available.

## Quantitative gain

The first remaining smooth-only oracle benchmark for this I-strip drops from .662 to .653, using ordinary BV constraints and an exact leading singular harmonic measure in the previously omitted third Dickman band. Unconditionally the uniform smooth class cap decreases by .068302733533, without reusing or adding the nested composite gain.

## First unsupported estimate / gaps

The unconditional smooth-cofactor bound is improved; it is not a new bound on the total pair weight below K-.5. Nor does the hypothetical I-band estimate imply the full Lemma Omega or the uniform rest discrepancy V_(16,rest)^+<=.296 (S=1.10, delta=1/3000). The first remaining analytic obstruction for this comparison is a genuinely justified smooth-cofactor switched envelope at the indicated theta, with summed error o(m) uniformly at the single exceptional N. Smoothness alone does not imply well factorability of raw coefficients or arbitrary-large-residue distribution. The existing 5/8 raw transfer obstruction is not invalidated. For the full Wall II, joint band/row constraints remain indispensable.

## Next action

Use the exact third-band measure in a joint largest-prime / second-prime LP, with a single row log budget. Seek an actual high-level reduction on restricted smooth subclasses or a signed cancellation estimate, rather than assuming oracle transfer. Continue to audit the paid lane artifacts separately when visible.

**Campaign status:** main still 715bb7a; #121 head 9569f4f before this work, #154 unchanged, #157 remains open/unmerged. Issue #1 latest comment remained 8207163083 at 02:17 UTC. At 04:08 UTC the schedule query attached to main was still empty, following the earlier direct workflow page observation of 0 runs. No sprint artifact, cost JSON or provider key/billing error visible. Prior legacy run 52603223488 completed successfully with previously estimated USD 1.656608 (not part of sprint). No paid call, dispatch, rerun, limit modification or main modification performed.

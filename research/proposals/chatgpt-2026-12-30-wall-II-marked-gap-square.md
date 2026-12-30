# Wall II: a forbidden divisor gap conditioned on a short-cofactor prime, and a sharper marked bathtub bound

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / transfer, separate from paid specialist lanes).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** ed8f161ca5743fa49d26533ab0389298bc14fb27 (PR #121).
- **Task ID:** issue #1 / Mur II / joint deficits, conditional small-factor budget.
- **Status:** proposal; unconditional asymptotic upper bound for actual marked pairs, uniform in even N. Independent review pending. The optional smooth-cofactor transfer remains explicitly conditional. Neither Wall II nor Goldbach is closed.
- **Assumptions:** classical Bombieri–Vinogradov (BV), prime-count form with logarithmically shortened square-root level and maximum over reduced residues (J.-H. Evertse, [MasterMath Analytic Number Theory, Chapter 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf)); ordinary PNT and Mertens; the two inherited local upper estimates of 539a996 (with proofs there). The finite quadratic majorant below is derived directly, not a further distribution theorem.
- **Dependencies:** [539a996](https://github.com/paulbado/Goldbachproof/commit/539a996edb3cd3de2717603711068b054a83b265), conditional log debit and the joint switched BV upper harmonic measure; [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7), uniform singular harmonic normalization; [06834b7](https://github.com/paulbado/Goldbachproof/commit/06834b7f5d9f3311852b97f2cd101d49e1653a98), cofactor switch. Claude #154 head abb1df48b9654af53c0a3828872fd07f86dde005, Addenda 13–16, provides the relaxed benchmark, not a proof of the new claim. No inference from model agreement.

## Statement

Use the exact notation of 539a996. P prime, even N with K=log_P N in [5/3,1.68], L=log P, m=pi(P)-1. A row is an odd prime ell<=P. Put n=N-ell. An I-pair consists of distinct primes sqrt(P)<q<r<=P, qr|n, s=log_P(qr) in I=[s0,s1]=[1.295,1.414]. Its cofactor v=n/(qr) has w=log_P v=K-s+o(1), with w<=b=K-s0. Write a=K-s1, c=5/24. The pair is marked if v has a prime p>P^c; p is unique because b<=.385<2c. Each row has at most one I-pair since s+.5>K. Set t=log_P p.

For t in [c,b], define x=max(a,t) and

    alpha=b-t, beta=(.5-t)/2,
    F_K(t)=1                          if alpha>=beta,
           1/(1+log(beta/alpha))      if 0<alpha<beta,
           0                          if alpha=0,
    A_K(t)=2 log((.5-x)/(.5-b)),
    u_K(t)=min(F_K(t),A_K(t)),
    B_K(t)=(K-.5)u_K(t)+2(.5-x)(1-exp(-u_K(t)/2)),
    D_K(t)=min(K-.5,B_K(t)).

All these functions refer to leading coefficients, not literal per-prime error-free bounds. Then, for every fixed interval J, uniformly in N as P increases,

    (1/m) # {marked I-pairs with t in J}
         <= integral_(J intersect [c,b]) u_K(t) dt/t +o(1),       (1)

    (1/m) sum_(marked I-pairs with t in J) s
         <= integral_(J intersect [c,b]) D_K(t) dt/t +o(1).       (2)

The latter is stronger than equation (1) of 539a996: B_K(t)<=H_K(t), and the additional restriction on F_K yields a provable positive improvement at both height endpoints. The companion gives leading coefficient at K=1.68 in [.613267104327,.613550275359], compared to the old [.626699020042,.626982191076]. At K=5/3 the new interval is [.549659164991,.549939138088], compared to [.564134984547,.564414957644].

## Proof or derivation

### 1. An exclusion constraint, not just a log debit

Discard ell|N, changing the normalized incidence count or weight by O(L/m). For the remaining rows every factor of n is coprime to N. Suppose a marked I-pair exists with mark p. The high pair primes are >sqrt(P); the cofactor is <=P^b. Consequently

    r0 | n, r0 prime, r0<sqrt(P), r0!=p
    implies p*r0 | v whenever p|v.

It is impossible that p*r0>P^b. In particular the marked row avoids every prime in the following gap, where B is fixed large:

    R_p = {r0 prime: P^(b-t)<r0<=Z_p=P^((.5-t)/2)/L^B,
                          r0 not dividing N}.

All r0<p for large P since t>=5/24>(.5-t)/2. The gap is empty when the upper cutoff is below the lower cutoff; no roughness of v outside this gap is assumed. This exact obstruction is not implied by counting each small factor with a logarithmic weight alone.

### 2. Conditional quadratic majorant below BV

For a fixed p prime in the mark range, p not dividing N, let

    a_j=1/(j-1) (j in R_p),
    G_p=1+sum_(j in R_p) a_j/(1-a_j)=1+sum_(j in R_p) 1/(j-2),
    lambda_j=1/((1-a_j)G_p).

All j>=3 since N even; 0<lambda_j<=2. For any integer n the indicator of avoiding the gap is bounded by the real square

    1_(no j in R_p divides n) <= (1-sum_(j in R_p) lambda_j 1_(j|n))^2.

Indeed the square is 1 when the gap is avoided and nonnegative otherwise. Restrict to labels with p|n, expand the square, and use the prime progression counts modulo p, p*j and p*j*k (j!=k). All are reduced moduli <=P^.5/L^(2B) for sufficiently large P (including the singles and p). In summing over p on any specified t-interval J, each modulus has bounded multiplicity: p is its uniquely largest prime and j,k are determined up to order; collect diagonal terms into the single-prime coefficient. The coefficients are bounded independently of P,N. Thus one application of ordinary BV with sufficiently large B replaces their total normalized counts by the corresponding main terms, with error o(1) uniformly in N,J. Using all prime labels in this positive majorant includes the extra label 2 harmlessly. Coprime prime labels removed at the start are irrelevant to the upper bound.

The main expression given p is algebraically

    1/(p-1) * [ (1-sum_j lambda_j a_j)^2
                  +sum_j lambda_j^2 a_j(1-a_j) ]
      = 1/((p-1) G_p).                                        (3)

This follows because phi(pjk)=(p-1)(j-1)(k-1) for the distinct primes. In detail, sum(lambda_j a_j)=(G_p-1)/G_p, and the second sum is (G_p-1)/G_p^2. This computation is a main-term factorization arising from BV, not a probabilistic assumption about actual divisibility.

For t<=b-epsilon at fixed epsilon>0, Mertens gives

    G_p=1+max(0,log(beta/(b-t)))+o_epsilon(1)

uniformly in t,N. The logarithmic shortening of Z_p shifts its exponent by O_B(log L/L); both exponents are bounded away from zero in the nonempty gap. Replacing 1/(j-2) by 1/j costs o(1), and excluding j|N costs O(L P^-epsilon). The transition alpha=beta is continuous, including the case of an empty shortened gap. Summing (3) against 1/(p-1), and using Mertens again on the compact mark exponent range, bounds the marked *count* on each such J by

    integral_(J intersect [c,b-epsilon]) F_K(t) dt/t +o_epsilon(1).

For t in [b-epsilon,b], the independent switched BV bound of 539a996 gives a total marked count O(epsilon^2)+o(1): integrate 2/(.5-w) over t<=w<=b, with dt/t. Taking first P to infinity and then epsilon down to zero yields the count marginal bound with F_K(t) on the whole [c,b]. No assertion of uniform Mertens down to alpha=0 was needed.

### 3. Enforce all three upper constraints jointly

The source 539a996 proved two independent bounds:

- Actual joint (w,t) count measure is bounded asymptotically by the switched BV harmonic envelope 2/(.5-w) dw dt/t on c<=t<=w, a<=w<=b.
- The marked *weighted* marginal on a t-interval J is bounded by (K-.5) integral_J dt/t+o(1), by the exact log-factor argument and usual BV on p and p*r0.

We combine these with the new count constraint above. To justify the statement without assuming a continuous density of actual finite data, take an arbitrary sequence P→infinity, N in the prescribed range, extract a subsequence with K→K_* and weakly convergent actual marked count measures on the fixed compact (w,t) rectangle (mass<=1). The inherited switched bound on rectangles, using arbitrary fixed mesh and then refining it, gives domination of the limiting measure by the continuous envelope on the limiting triangular band. Moving boundary strips are negligible under the envelope. The count and weighted marginal inequalities on intervals pass to the limit: endpoints have zero mass because of the envelope, and s differs uniformly from K-w by o(1). The limiting measure has a density g(w,t) with respect to dw dt/t, with 0<=g<=2/(.5-w); Fubini and interval inequalities imply, for almost every t,

    integral_x^b g(w,t) dw <= F_K(t),
    integral_x^b (K-w)g(w,t) dw <= K-.5.                      (4)

Here and in the remaining limit argument K=K_*. The first integral is also <=A_K(t) by the envelope. Thus it is <=u_K(t). For each such t, among all nonnegative functions g dominated by f(w)=2/(.5-w) and having mass <=u_K(t), the integral against the strictly positive decreasing weight K-w is maximized by filling the lowest w first. This elementary bathtub statement follows by integrating (K-w)-(K-z)=z-w against the difference of g and f 1_(w<=z); the pointwise integrand is nonpositive and the mass difference is nonpositive.

The filling threshold z in [x,b] satisfies 2 log((.5-x)/(.5-z))=u_K(t), hence z=.5-(.5-x)exp(-u_K(t)/2). The maximal weighted sum is

    integral_x^z 2(K-w)/(.5-w) dw
       = (K-.5)u_K(t)+2(z-x)=B_K(t).

Intersect with the second bound in (4). This proves (1) and (2) on all subsequential limits. The leading integrals depend continuously on K (extend the integrands by zero for t>b and use dominated convergence at the zero-width endpoint). The subsequence argument gives the advertised uniform o(1) in N, without an explicit P0. Nothing has been proved about an abstract relaxed field that does not keep the actual cofactor and conditional-gap information.

### 4. Exact numerical enclosures

For fixed K, F_K(t) is nonincreasing on [c,b], since beta/alpha=(.5-t)/(2(b-t)) is increasing where alpha>0. A_K(t) and u_K(t) are nonincreasing, as are .5-x and B_K(t). Thus D_K(t)/t is nonincreasing. The companion encloses endpoint logs by a geometric-tail atanh series (reduce arguments by powers of two to [1,2], sixteen terms), the exponential by alternating rational Taylor sums at x<=1, and outward-rounds each Riemann cell of width <=1/20000. Results:

| K | Previous marked weighted cap | New marked weighted cap | Certified additional decrease |
|---|---:|---:|---:|
| 5/3 | [.564134984547,.564414957644] | [.549659164991,.549939138088] | >.0141958 |
| 1.68 | [.626699020042,.626982191076] | [.613267104327,.613550275359] | >.0131487 |

These are leading *upper coefficients*. The gains are not claims about a measured difference of two actual counts. This method uses neither the old raw-coefficient route nor higher-level progression estimates.

### 5. Conditional comparison with the shape-independent target

For fixed t, increasing K expands the allowed set in s coordinates and increases the density 2/(.5+s-K), as in 539a996. It also increases F_K(t) because b increases. In those coordinates the objective s is unchanged, so the maximum B_K(t) over measures with the same count restriction cannot decrease. The cutoff t<=b expands and K-.5 increases, proving the new integral D(K)=integral_c^b D_K(t)dt/t is nondecreasing in K.

Call the complement smooth if every prime divisor of v is <=P^c. The source establishes its singular harmonic fraction 1-log(w/c) on the band. If, hypothetically, the actual smooth-v coefficients admitted a uniform higher level theta and negligible summed remainder with main term 2/(theta-w), then the full I-band weighted pair mass would be <=D(K)+S_theta(K)+o(1), where

    S_theta(K)=integral_a^b 2(K-w)/(theta-w) (1-log(w/c)) dw.

For theta=.662=331/500 this upper bound is **uniformly** below 7/6. In the s coordinate the derivative of the w-dependent factor has sign of 2-theta/w-log(w/c). That expression is increasing when w<theta, and its upper value at w=.385 is strictly negative (rational certificate). Thus S_theta is nonincreasing in K; use the two worst endpoints D(1.68)+S_theta(5/3). The exact enclosure is <=1.164659389419, less than 7/6 by >.00200727. The previous separate-endpoint construction of 539a996 used theta=.67 with a smaller margin. This is an improved **conditional target only**, for the specified I-band. No transfer at .662 has been proved, even on smooth v; smoothness does not establish well factorability or large-residue uniformity. No conclusion on other bands or the global discrepancy certificate follows.

### 6. Checks

The companion verifies the exact finite square expectation (3) on five different finite prime sets by enumerating every 0/1 vector in the auxiliary product law for the main terms. It independently constructs 420 finite actual high-pair rows N-ell at P=nextprime(10^8), of which 114 have nonempty gaps at the unshortened cutoff. Integer-power comparisons check the defining exponent inequalities, and no forbidden divisor occurs. This is a counterexample search for the finite exclusion, not an experiment establishing any analytic uniformity. Lean/lake unavailable in the execution environment.

## First unsupported estimate / gaps

The first global rest-discrepancy estimate remains V_(16,rest)^+<=.296 at every N, S=1.10 and delta=1/3000 (adaptive certificate, source and #154); neither the joint marked bound nor the hypothetical improved smooth-only level certifies it. The cap-26 or translated fields must be augmented with actual marked/gap incidence constraints before any elimination claim; proving a density bound only on the marked class is insufficient. There is no explicit effective threshold P0.

## Quantitative gain (or quantified obstruction)

- Additional proved marked log-cap decrease >.01314 at K=1.68 and >.01419 at K=5/3 compared to the last BV conditional debit.
- New count restriction on every mark stratum comes from exact forbidden-factor exclusion. Together with the envelope, it enforces the distribution of weights, not only a scalar count or additive log constraint.
- Conditional smooth-only level target drops from .67 to .662 in the previous two-endpoint certificate, with verified gap >.00200727 for the I-band alone.

## Next action

Add the count marginal F_K(t) to the marked extension of the relaxed cap-field, and test whether a feasible joint field D(w,t) remains after also enforcing the global small-factor budget and all existing pair constraints. Consider more than one disjoint conditional forbidden range using moduli within BV; do not enlarge the level without proving the new remainder. For the paid campaign: PR #155 merged in main at the source SHA; the first planned 00:27 UTC run on Dec 30 was still absent at 01:09–01:20 UTC (GitHub workflow page displayed 0 runs, commit-specific schedule list empty). No artefacts, cost metadata, or API failure were visible, so the reason and actual spend are not inferable. GitHub documents that scheduled jobs can be delayed or dropped; [troubleshooting workflows](https://docs.github.com/en/actions/how-tos/troubleshoot-workflows). PR #156 audit and #157 fixes remain open and unmerged; no paid rerun, dispatch, budget, key, or main modification was made. Check the next available artefact separately and preserve the lane distinction.

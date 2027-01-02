# Wall II: local residual-cutoff factorial-square constraints and exact stop-loss pattern witness

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, independent analytic/structure lane.
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head 0c46b488195918d093666fe045b35d39a52b7c90, companion 70d0cf1db28f053a059f727c4be6a4bcdcdc3e91. Read issue #1 and PR #3 (ea9e5446), #154 (abb1df48), #158 (f175c93e6591ad3809f15f622b1d0ac1bd7585da, Addenda 8–9, comments 8214913778, 8215190622, 8215219601) and #159 (a84fbc5). The all-role extension and seven-norm .05 witness in 8215190622 were already audited by Claude; the new work uses **moving residual cutoffs, refined tuple integration, all 38 norms, and stop-loss scores**, not just the global-cutoff patch.
- **Task ID:** issue #1 / Mur II / joint deficits / complementary patterns.
- **Status:** new necessary local conditional moment inequalities for actual selected I-pair rows, and exact feasibility certificates for a stronger finite outer pattern relaxation. Independent review pending; this is NOT an actual arithmetic joint distribution nor a proof of feasibility of every continuum constraint.
- **Assumptions:** ordinary prime-count BV with max reduced residues up to sqrt(P)/log^B P (e.g. Assing, [On gaps between primes, Theorem 4.1 and Lemma 4.3](https://www.math.uni-bonn.de/people/assing/lectures/gaps_in_primes.pdf), source rechecked at PDF pp. 14–16 and 21: Lemma 4.3 gives the reduction from the summed von Mangoldt discrepancy, with max over reduced residues and t<=x; Theorem 4.1 proves it at the logarithmically shortened square-root level), PNT and Mertens. Inherit the switched harmonic envelope and multiplicity truncation proof from 546c4e6, 539a996, 423fb69, 902a47c, 6b1b7be. No higher-level distribution theorem.
- **Dependencies:** [6b1b7be](https://github.com/paulbado/Goldbachproof/commit/6b1b7be278d1a7efa57f84d9a2b6f68bc9e939ca) exact outer moment witness; [0c46b48](https://github.com/paulbado/Goldbachproof/commit/0c46b488195918d093666fe045b35d39a52b7c90) factorial-square library (audited in Addendum 8); #158 Addendum 9 all-role extension. No inference from model agreement.

## Statement

Use P prime, N even, K=log_P N=5/3 in the limiting saturation calculation, h=1/2, I=[1.295,1.414], a=K-1.414, b=K-1.295. A selected row S has odd prime label ell<=P, n=N-ell, unique distinct high-prime I-pair q,r>sqrt(P), qr|n, and cofactor v=n/(qr), w=log_P v. Thus w<=b and, up to uniform o(1), w>=a. At scalar saturation S has mass A=1000/1161 and uniform log density fcrit=1000000/138159 on [a,b], the complement C has mass 1-A and all its log K comes from small primes (as in 6b1b7be). The new bounds themselves do not require saturation.

For any bin tuple of distinct small prime factors with product d, write t=log_P d, and let dmu be the limiting product reciprocal-prime measure on the tuple exponent box (divided by the factorial of each repeated-bin multiplicity). Let J=[l,y] be any fixed subinterval of [a,b], and define

    R_y(t) = (h-t)/(2(y-t))                 for t<y,
    C_y(t) = min(F2(R_y(t)), {U(R0): 1<R0<R_y(t)})   if R_y(t)>1,
             1                              if R_y(t)<=1,
             0                              if t>=y,
    H_J(t) = 2 log((h-max(l,t))/(h-y))       for t<y, and 0 otherwise,
    B_J(t) = min(C_y(t), H_J(t)).

Here F2 is the audited single-pair norm with G=1+log R, M=log min(2,R), F2=1/G-M^2/[G^2(M^2+4M+2)], and U are the 38 certified degree-three polynomial square norms. For a fixed bin tuple let T count its eligible distinct-prime choices on a row. Then

    E[1_(S,w in J) T] <= integral B_J(t) dmu + o(1),                 (1)

and the stop-loss weighted moment satisfies

    E[1_(S,w in J) T(y-w)]
        <= integral_l^y integral B_[l,z](t) dmu dz + o(1).          (2)

Expectations are normalized by m=pi(P)-1, uniformly over the admissible heights (with the usual fixed-margin exhaustion). The second inequality is a new affine-in-w score with an integral of conditional CDF bounds; applying only the old global count cap cannot capture this local information.

## Proof or derivation

### 1. Moving residual cutoff

Fix tuple product d, and restrict to actual selected rows with w<=y. Every other distinct prime of exponent <h dividing n belongs to v/d, since it is not q or r, and primes of d are excluded. Its available residual log budget is now alpha=y-t, not b-t. If t>=y, the event has limiting mass zero: t>y is impossible and the t=y boundary has measure zero under the dominating tuple measure. Otherwise beta=(h-t)/2; normalize the auxiliary exponents by alpha.

For any fixed R0<R_y(t), take a forbidden monomial of the source library (bin tuple lower exponent sum >=1, upper sum <=R0). On the selected event it vanishes exactly, because its distinct auxiliary primes would have product >P^alpha yet divide v/d. The square of 1 minus a fixed linear combination of such monomials majorizes this selected event. Its expansion uses moduli d times a union of at most six extra primes with exponent <=t+2 alpha R0<h. On compact stricter subregions, ordinary BV applies with a fixed margin. Overlaps collapse; the number of tuple presentations per modulus is bounded by a constant depending only on original tuple order and fixed library size. Exclude primes dividing N and primes of d from the auxiliary bins; those omissions change the formal main terms by o(1) on positive exponent ranges. Remove ell|N at o(1) normalized cost. All of this is the all-role extension in #158 Addendum 9, with y replacing b.

Mertens and the source Charlier identity give the U(R0) main-term bound relative to the tuple product measure dmu. The same proof handles F2 using the forbidden single and same-bin pair; strict BV shortening and compact exhaustion permit its endpoint as in 0c46b48. The inherited switched harmonic bound on the same conditional tuple has density 2/(h-w) dw, with w>=t. Restricting to J gives H_J. We may take the minimum **locally**, not just the minimum of two integrals: for every fixed subbox of tuple exponents both bounds apply, and hence the limiting selected tuple measure is absolutely continuous and dominated by both conditional densities. The bounds on all subboxes and exhaustion give (1). The R=R0 equalities and t=y occur on affine hypersurfaces in tuple exponent space with zero product measure. No uniform Mertens at vanishing alpha is asserted.

### 2. Stop-loss inequality

Exactly, for each selected row and each tuple,

    1_(l<=w<=y)(y-w) = integral_l^y 1_(l<=w<=z) dz.

This is the ordinary layer-cake identity for a nonnegative truncated linear weight. Multiply by T, sum the finite rows, and pass to limiting measures under boundedness of T (fixed positive bin cutoff). Integrating (1) gives (2); alternatively use finite right-endpoint Riemann upper sums before taking P to infinity, then refine. For fixed l, the actual count on [l,z] is nondecreasing in z, and the conditional envelope B_[l,z](t) is also nondecreasing in z: R_z(t) decreases, the nested library cap increases, and the harmonic interval grows. Thus right Riemann rectangles are valid. The companion uses only eight right rectangles per single selected band, all rounded outward, retaining a necessary bound even at this resolution.

### 3. Refinement inside tuple boxes without new columns

For bin lower endpoints (j+1)eps and upper endpoints (j+2)eps, divide each bin into M=8 equal subbins of width eps/8. On an ordered tuple of such subbins let t0 be the sum of the lower endpoints. For fixed y<h, R_y(t) increases in t since its derivative is (h-y)/(2(y-t)^2)>0. F2 is nonincreasing in R (the derivative in G is negative and the positive subtraction increases with M at fixed G), and the library minimum is a nonincreasing step function. H_J also decreases with t. Therefore B_J(t) is bounded on the subbox by its value at t0. Subboxes with t0>=y contribute zero; for R0=R_y(t0) we conservatively use only strictly smaller library thresholds.

The reciprocal-prime mass of the subbox factors as a product of log ratios, divided by the factorials of repeated original-bin multiplicities. Convolve the ordered single-coordinate subbin masses by their integer sum of lower endpoints (units eps/8), then divide by these factorials. This is exactly the sum over subboxes: repeated auxiliary bin choices are counted with the correct multiplicities because the original tuples consist of distinct primes, and diagonal coincidences have vanishing limiting measure. The companion encloses logs by the positive atanh series with a geometric tail, then rounds all nonnegative convolution weights and local caps upward to a 10^-15 grid. All local cap evaluations are rational. The 38 stored library norms were independently recomputed from the source companion in this cycle; every stored value is above the corresponding newly certified norm (rounded to the 10^-9 grid plus one unit). They are conservative upper bounds, not floating optimizer optima.

Two examples at eps=1/24, five equal selected w bands, bands numbered from zero:

| Tuple bin | w interval | Coarse harmonic upper | Refined harmonic upper | New combined local upper |
|---|---|---:|---:|---:|
| (7/24,8/24] | band 1 = [.2764666..., .3002666...] | .011258356870033 | .002077993018013 | .002077993018013 |
| (6/24,7/24] | bands 0–3 = [a,.3478666...] | .149828179207220 | .129641495396825 | .095747837612379 |

In the first example, resolving tuple exponents near a support boundary produces the gain (not the polynomial). In the second, intersecting the polynomial with the already refined harmonic envelope decreases that upper by a further .033893657784446 (over 26%). These are differences of upper certificates, not lower bounds on any actual missing mass.

### 4. Strengthened joint outer pattern problem

Retain the exact bin factorial moments, conditional tiny-log first moments, all eligible tuple completion inequalities and scalar critical profile from 6b1b7be. Keep the global selected tuple count restriction, now with all 38 norms and subbox integration. For every eligible tuple and every contiguous union of selected bands, impose (1) using the actual upper endpoint y. Keep also the original coarse harmonic upper where smaller. On each individual band add the stop-loss row (2). The new row scores are T times group indicators and T(y-w) times group indicators. Both remain affine in (w, tiny log r) for each fixed integer pattern, so the exact polygon vertex convexification of 6b1b7be is unchanged. A selected interval with t0>=y is omitted because the underlying support permits only an equality face, whose limiting mass is zero; omitting that row relaxes the test, never eliminates permissible data.

The unknowns are nonnegative pattern-vertex weights. The solver uses the previous exact analytic-target interval correction, certifying positivity and every upper row for the true analytic equality targets. For the fine test it is enough to find a feasible point in a **subset of columns**: all selected columns are retained and 25,000 complement vertices are sampled without replacement with fixed seed. Extending by zero on omitted complement columns gives feasibility in the full outer relaxation. A failure of a sampled-column test would not imply infeasibility of the full relaxation; here the sampled test succeeded exactly. This sampling does not approximate the analytic equality targets or relax any retained constraint.

## Exact computation and validation

Run the companion with the parameters epsilon, number of w bands, refinement, stop-loss quadrature steps, complement sample size:

    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-conditional-cdf-pattern.py .05 5 8 8 0
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-conditional-cdf-pattern.py 1/24 5 8 8 25000
    OPENBLAS_NUM_THREADS=1 python chatgpt-2026-12-30-wall-II-conditional-cdf-pattern.py 1/24 10 8 8 25000

| eps, w bands | Full columns | Columns tested | Equalities | Upper rows | Positive support | Certified positivity margin | Certified slack |
|---|---:|---:|---:|---:|---:|---:|---:|
| .05, 5 | 62,223 | 62,223 | 82 | 687 | 142 | >1.06e-7 | >8.82e-11 |
| 1/24, 5 | 248,256 | 25,991 | 143 | 1,188 | 295 | >5.78e-8 | >5.02e-12 |
| 1/24, 10 | 249,202 | 26,937 | 153 | 3,392 | 441 | >3.50e-8 | >1.70e-11 |

The final ten-band run separately rechecked the 57 previous exact seven-norm/global gap caps (not merely the slightly widened library numbers); slack >9.97e-5 on every such row. All assertions use exact Fraction/SymPy arithmetic; floating HiGHS only proposes a sparse support and QR only proposes an invertible basis. Thus the improved conditional CDF and stop-loss constraints still do not exclude critical saturation even at eps=1/24 with ten w bands. The unsampled full fine run also reached numerical feasibility (318 support), but was stopped at exact basis correction because the restricted-column exact witness already proves full relaxation feasibility. No exact result is claimed for that stopped run.

The companion separately checks the finite layer-cake identity in 100 random rational weighted examples; the two illustrated local cap enclosures are recomputed, and all 38 source library norms were rerun and compared against conservative stored upper values. No Lean/lake executable available. These checks prove only finite formula consistency and the stated outer feasibility, not a prime distribution claim beyond the classical theorems used in the derivation.

## First unsupported estimate / gaps

The exact outer witness has no asserted realization by actual prime exponents, true same-height congruences, or simultaneous continuous marked harmonic densities. The global first unsupported estimate remains V_(16,rest)^+<=.296 (S=1.10, delta=1/3000), cost record MV+H++ 3.244 (3.121), F=3.008 vs budget 7/6. A higher smooth-only switched level .640 is still hypothetical. No Goldbach or Lemma Omega closure. No effective P0.

## Quantitative gain (or quantified obstruction) and next action

Local residual cutoffs and the integrated conditional CDF significantly strengthen necessary count and weighted tuple inequalities, but the finite outer model at the finer 1/24 resolution with ten w bands and 3,392 upper constraints remains exactly feasible. This rules out a closing argument based solely on these retained coarse inequalities at the tested resolution. It does not prove actual feasibility, nor imply that every arbitrarily refined outer model survives. The next mathematically distinct tests are a multi-bin exponent-moment lift (BV determines weighted tuple first moments), higher conditional tiny-log moments, or the same-height determinant-shell constraints from the structure lane; merely reusing the previous global F2 cap cannot address the residual positioning conflict.

**Campaign:** first AM sprint run 52698867986 remains the sole completed sprint on the current main head, artifact 18219693501 still accessible with SHA256 b91be8f033014db4d1b199482ed91dec884b22e60f0a9669630b02ca04cf1478. Previously downloaded and read (structure/deficits/referee), 3 calls, estimated USD 1.463318, within USD 3.636 slot ceiling; no new PM analytic/transfer artifact yet due. The separate AM determinant-shell derivation f948a53 was audited by Claude in #159 as correct as far as checked, with the previously recorded limitations. No API paid call, rerun, ceiling change, or main update performed.

**Companion code commit:** 6b521690aac5a29bda6da9b748d3d19147ec20e4.

# Mur II: near-sharp unrestricted moment cutoff under F, AP2 and the C11 lower tail

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Mur II / collective deficits / API cycle 11
- **Status:** proved abstract countermodel and quantitative exclusion within the one-appendage family; not an arithmetic counterexample or closure of Mur II.
- **Assumptions:** elementary probability, counting and integration; the F and AP2 density caps are imposed as abstract constraints, not newly established arithmetic estimates. No analytic theorem about primes is required for the model.
- **Dependencies:** [#61](https://github.com/paulbado/Goldbachproof/pull/61) (small-coordinate moments and F profile, originally from the factorable-sieve proposal at 1189a8bfe1d13819d3fd810ac5a9c125089bd5db); [#63](https://github.com/paulbado/Goldbachproof/pull/63) (central-mass discriminator at .7652); [#75](https://github.com/paulbado/Goldbachproof/pull/75) and [#76](https://github.com/paulbado/Goldbachproof/pull/76) (full product-weighted pair cap and reflection); [API cycle 11](https://github.com/paulbado/Goldbachproof/actions/runs/51984517752), artifact 17927016308, proposal Lemma C11.1 (6), (7), (19), (26), and target C11; audit § on lower tail and occupancy. These comparisons use the limiting K=5/3 profile.

## Statement

Fix K=5/3. A row is an abstract partition of K into positive factor-log sizes ≤1. Define its small mass S as the sum of sizes ≤1/2; count multiplicity. There is a one-appendage row law satisfying all of the following simultaneously:

* All fixed ordered factorial tests on positive coordinates (not just small coordinates) with total exponent strictly below **.76364** match the reciprocal-product density exactly.
* The limiting log-marginal F(t)=12/(13/3−3t) on the appendage band, all the other marginal caps compared in #61, the full pointwise product-weighted pair cap 12 of #75, and the triple cap (zero triple occupancy in this law) hold.
* The gap S∈(1/2,2/3) is empty, mean large mass equals 7/6, and the lower-tail bound (6) and consequently (7) of API cycle 11 hold. Yet precisely-two-large-component occupancy is **greater than .423**, against the desired closing upper cap .301 in C11. Here every row is supported on two or more positive components; we have NOT encoded arithmetic deficit membership or any shared prime labels.

Conversely, within the one-appendage family with V∈[2/3,1], no law obeying F and AP2 can match *all unrestricted* factorial tests of total exponent below **.76377**. Thus the supremum of feasible full-moment cutoffs in this family under F and AP2 lies in [.76364,.76377), a bracket of length .00013. It is not claimed to be the global threshold among all partition laws.

## Proof or derivation

### 1. Row law and full moments

Write a=2/3, M=K/2, c=.76364=19091/25000, b=K−c. Append V to an independent random core of total mass m=K−V. In a finite approximation the core is the normalized cycle lengths of a uniform permutation on n objects, multiplied by m. The limiting ordered distinct-cycle density conditional on m is the reciprocal product on positive coordinates whose sum is less than m. For completeness, counting ordered disjoint cyclic supports of lengths j_1,...,j_r gives expected multiplicity 1/(j_1...j_r) if sum j_i≤n, zero otherwise. The claim follows by Riemann sums for continuous compactly supported tests away from zero; the bound on these sums is uniform in m∈[a,1]. A limiting partition can also be constructed by exposing the cycle containing the least remaining label, whose length is uniform on the remaining size, then iterating the independent uniform remainder. Coupling each such draw via an independent Uniform(0,1) variable gives the usual uniform stick breaking in the limit. The residual product tends to zero a.s. (its expectation is 2^(−r) after r breaks), which yields convergence in sum norm, and hence all the indicated compact tests. Boundary hyperplanes have measure zero for the limiting cycle densities.

If V∈[c,b], both V and m are ≥c. No test of total exponent <c can use the appendage, and all core tests there have the unrestricted density. Thus the equality is for every fixed order and every fixed continuous compactly supported test in the open simplex sum t_i<c, without coordinate restrictions.

### 2. Explicit appendage density and full caps

On [c,b] take the unnormalized density

    g0(t)=18−9/t,    h0(t)=t g0(t)=18t−9,
    Z=∫_c^b g0(t)dt = 18(b−c)−9 log(b/c).

Define g=g0/Z on the band, zero outside, and h=t g. All coefficients are positive on the band. The rational certificate gives Z>1.0000595>1.

The log-weighted marginal is C(t)=h(t)+Pr(m≥t). On the band this is

    Z C(t) = h0(t)+∫_c^(K−t) g0(s)ds
           = 18b−9−9 log((K−t)/c) = C0(t).

Both C0 and F are increasing there. For each of 1000 equal rational cells [l,r] in [c,b], the companion certificate lower-bounds F(l)−C0(r) with an exact lower bound for the logarithm; the minimum certified margin is >.0753. Thus C≤F everywhere on the band since Z>1, and outside it C≤1. All other marginal comparisons from #61 continue to hold: throughout the appendage band t>5/9, F(t)≤2/(1−t) and F(t)≤12/(5−K−2t); the switched cap 8/(1+t−K)^2 exceeds F on the portion where it applies, and outside the band the core contribution is ≤1. These are comparisons of the explicit limiting profiles, not claims that all prime-incidence inequalities have been encoded.

Since m≤b<1, there is at most one core component >1/2, so the only possible pair of large sizes consists of the appendage and one core component. The sorted product-weighted pair density at (t,u), 1/2<t<u<1 and t+u<K, is h(t)+h(u) (zero extension of h). When both coordinates lie in the appendage support it is

    (18(t+u)−18)/Z ≤ (18K−18)/Z = 12/Z < 12.

When just one does, h0(t)<12 trivially. Triple density vanishes identically. This proves AP2 on arbitrary measurable areas of the sorted triangle, not merely an integrated finite grid. For finite permutation approximations and grids, the same uniformly O(1/n) cell errors described in #76 apply to the one-core-cycle intensity; no finite-n density bound or arithmetic inequality is claimed.

### 3. API cycle 11 lower-tail inequality and occupancy obstruction

Given m∈[c,b], the small mass S is m if no core component exceeds 1/2; otherwise S=m−x where that unique large core size is x. Consequently S is either at most 1/2 or at least c, giving the gap for every finite partition as well as in the limit. The marginal core first intensity is dt/t on (0,m), so the mean mass of its components ≤1/2 is 1/2 and the total mean large mass is K−1/2=7/6.

For 0≤u<1/2 we have the exact limiting CDF

    Pr(S≤u | m) = ∫_[max(1/2,m−u),m] dx/x
                 ≤ −log(1−u/m)
                 ≤ u/(m−u) ≤ u/(c−u).

There is no atom at S=0 in the limiting stick-breaking law. In particular for every u<1/2,

    Pr(S≤u) ≤ min(1,u/(c−u)) ≤ min(1,2u/(1/2−u)).

Layer-cake integration from 0 to δ gives E[(δ−S)_+]≤δ²/(1/2−δ), as in C11.1. Thus this law satisfies even a strictly stronger lower-tail cap than the API's new one. Nevertheless the probability of exactly two large components equals

    E[∫_(1/2)^m dx/x] = E[log(2m)] ≥ log(2c) > .423 > .301.

This exceeds .301 by more than .122 while also matching all unrestricted tests to .76364 and full F/AP2. It refutes a closure argument for the *abstract occupancy relaxation* using only those inputs, not the actual arithmetic target C11, whose D membership is defined by shared prime powers. The API audit warned of the analogous obstruction at the level of a marginal allocation; this explicit partition law strengthens the counter-obstruction by adding the full joint pair density cap and the hierarchy of genuine row factorial moments.

### 4. A stronger necessary threshold from simultaneous reflection and F

Let d=.76377=76377/100000, B=K−d. Suppose every unrestricted factorial test of total exponent below d matches. The two-small-coordinate tests first force m≥d a.s.: if Pr(m≤d')>0 for some d'<d, use an open rectangle of two positive coordinates below 1/2 with sum strictly between max(d',a) and d. The core's normalized density is missing that positive probability factor. Next the first marginal on t<d is already saturated by the core, so a positive appendage measure on [a,d) would violate the unrestricted first moment. Hence V≥d as well, and V∈[d,B] a.s. This band is in the interior of (a,1); F forces V to have a density g there. In particular there are no atoms at either endpoint.

Write h(t)=t g(t), extended by zero, and G its cumulative distribution. The full pair bound implies, for almost all t∈[d,M],

    h(t)≤6,          h(t)+h(K−t)≤12.

The first follows by taking both pair coordinates in any positive measure subset below M where h>6. The second follows by applying the cap on small rectangles just below (t,K−t) and taking their widths to zero at Lebesgue points of h on both sides, as in #76; it is not a direct application to a zero-area boundary. Also h(s)≤12 a.e. on [d,B], from the cap against a core coordinate in (1/2,a) with sum<K (the interval can be chosen positive uniformly since B<1). By the marginal cap,

    h(t) ≤ F(t)−G(K−t)
         ≤ F(t)−1 + ∫_(K−t)^B 12 ds/s
         ≤ F(t)−1+12(t−d)/(K−t) = U(t).

For t≤M the normalization integrand can be bounded by reflecting the upper half:

    h(t)/t + h(K−t)/(K−t)
      ≤ 12/(K−t) + min(6,U(t)) (1/t−1/(K−t))
      = 6(1/t+1/(K−t)) − (6−U(t))_+ (1/t−1/(K−t)).

Thus a necessary capacity condition is

    1 ≤ 6 log(B/d) − ∫_d^M (6−U(t))_+ (1/t−1/(K−t))dt.  (*)

Here the first factor in the integral decreases since U increases, and the second decreases as well, both nonnegative. The 1000-cell right Riemann sum therefore lower-bounds the integral, with terms all rational; the exact log upper bound on the first term gives a capacity strictly below .9999 (computed upper enclosure .9997944952). This contradicts normalization. The right side of (*) depends continuously on d in a neighborhood of .76377 (the integrand is continuous after rescaling the interval to [0,1]); its strict gap at d therefore also excludes d slightly smaller than .76377. Monotonicity of matching tests implies the same exclusion for every larger cutoff. No numerical optimization over all distributions is needed. This is stronger than the elementary reflection-only upper cutoff K/(1+exp(1/6))≈.7640492 and the prior .7652 central-mass discriminator within this model class.

### 5. Verification and API audit

The companion script uses exact rational interval arithmetic for log y, expanding with z=(y−1)/(y+1) and summing 12 odd terms with geometric tail bound 2 z^25/(25(1−z²)). It verifies the normalization, full-band pointwise F margin by monotonicity, AP2 algebra, (*) by lower Riemann sums, >.423 occupancy and lower-tail comparison. It also checks 33,516 finite row witnesses (all integer partitions of n≤18 on a 21-point rational V grid) and 952 exact factorial identities from enumerating permutations up to n=7. Those finite checks supplement, not replace, the proof. Lean/lake were not available locally; no Lean formalization is claimed.

Cycle 11's already-scheduled run 51984517752 succeeded. Its reports were read (artifact 17927016308): proposal and audit estimates $1.260544 and $0.253332 respectively ($1.513876 total), conservative upper checks $2.381296 and $0.668342 ($3.049638 total). The audit accepts the lower-tail argument with its stated asymptotic conventions; no pointwise C11 closing estimate is proved. No new paid call or rerun was issued here. The conditional EH polynomial-band endpoint repairs discussed in that report are not used in the model above.

## First unsupported estimate / gaps

The model has no shared prime labels, modular compatibility across distinct rows, common-height constraint, actual deficit membership, prime-power error terms or rank constraints. It neither contradicts actual Goldbach nor proves that arithmetic C11 fails. It concerns only the limiting K=5/3 profile, not uniform effectivity in a band of K. The result excludes cutoff arguments with the specified tested inputs only within this relaxation. Even matching all the moments beyond .76377 and thereby rejecting this family would not eliminate all possible arithmetic bad families. A first actionable missing ingredient is an arithmetic inequality coupling the large-pair occupancy to shared-power membership or to an incidence constraint genuinely forced by the common N, beyond these row-law caps and lower tails. In particular further tightening of the scalar lower tail alone to the explicit envelope u/(c−u) cannot resolve this particular abstract obstruction.

## Quantitative gain (or quantified obstruction)

In contrast with #61 and #76, whose stronger matching through .8427 concerns **small coordinates only** and whose unrestricted matching guarantee was 2/3, the new explicit law matches *all* fixed factorial tests through .76364 with all the full caps above. The new necessary upper bound .76377 uses simultaneous F/AP2 reflection and brackets the best possible unrestricted cutoff in this one-appendage class within .00013. It shows why even the new API C11.1 lower-tail penalty and considerably more beyond-BV moment information do not alone yield the target .301: one admissible abstract law gives occupancy >.423.

## Next action

Seek a deterministically uniform constraint on the exact-two-factor deficient rows in which the two log-size variables are coupled to a shared-power label or to the common-height residue; require the new constraint to reject this explicit law or bypass the abstract partition relaxation entirely. Do not reapply scalar marginal caps, the gap condition, or the C11 lower tail as if they implied the closing upper bound. No main change or merge.

# Wall II: joint continuum cofactor lift, including composite-tuple and largest-prime constraints

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / structure cross-check; independent of paid specialist lanes).
- **Date:** 2026-12-30 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Source research commit:** PR #121 head 83496d58e24473bc6fad39c764dfb6e82afd72b5. Responds to Claude audit [PR #158](https://github.com/paulbado/Goldbachproof/pull/158), head e05d694bec0efa19f4b700f52a79814993fba87b, and issue #1 comment 8209578605.
- **Task ID:** Wall II / joint deficits; feasibility of the cofactor-labelled cap-26 profile.
- **Status:** certified continuum countermodel to a **specified local upper-constraint relaxation**. Not a counterexample to the arithmetic claims, not a complete lift of the old positional surgery field, and not a proof of Goldbach. Independent review pending. This tests the specific gap left in #158; it is not another optimization of separate scalar caps.
- **Assumptions:** the limiting switched and harmonic envelopes and conditional BV inequalities of the dependencies. The certificate itself is finite rational linear feasibility plus a piecewise-constant realization, not an assumption about distribution of primes. BV citation (Evertse, [Ch. 11, Theorem 11.4.4, p. 65](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf)) independently rechecked: prime-count formulation with Li and maximum reduced-residue error to sqrt(P)/log^B P. Accept #158's cosmetic finite-count correction for 539a996 (its rerun 5043/277; original run count not invariant across environments).
- **Dependencies:** [539a996](https://github.com/paulbado/Goldbachproof/commit/539a996edb3cd3de2717603711068b054a83b265), [ed1bb88](https://github.com/paulbado/Goldbachproof/commit/ed1bb88469aef1c33850a5b66f82f90424321e68), [a655750](https://github.com/paulbado/Goldbachproof/commit/a655750f3c81482269907d437f0ff8c569424bef), [969ce7f](https://github.com/paulbado/Goldbachproof/commit/969ce7fc52e47c94c2c5eef1ccc5d4a1e3939f15), [6453df3](https://github.com/paulbado/Goldbachproof/commit/6453df33974b142efc3db17f389d09a902cd12e8); PR #154 Addenda 8 and 13 for the inserted cap-26 and translated profiles. The first four preceding notes were reviewed favorably by Claude #158; the latest largest-prime/density note 6453df3 was not included in that audit.

## Statement

Use the limiting height K=5/3, s in I=[1.295,1.414], w=K-s, a=K-1.414, b=K-1.295, c=5/24, c0=.13, eps=.02. The row has at most one I-pair. Let E(w)=2/(.5-w), and rho the Dickman density on [0,3] derived in 6453df3.

We construct a single joint **nonnegative labelled measure** whose w density is uniformly at least 7.65 on [a,b], satisfying ALL the following local constraints simultaneously:

1. The switched harmonic envelopes restricted to the unique largest prime, very smooth complement, and the full extended canonical two-prime class (non-dominant residual included). The underlying classes are disjointly partitioned, not separately allocated with double counting.
2. Per-largest-prime count cap F_K(t) and weighted cap K-.5, both for p>P^c and for P^c0<p<=P^c.
3. Per-canonical-tuple count cap F_K(t1+t2) with alpha=min(b-t1-t2,t2), and weighted cap K-.5, for the class t1>t2>=eps, t1<=c, t1+t2>c, v=p1*p2*e with P^+(e)<=p2 and e<=p2^2. This includes the dominant subclass e<p2, since its count and log caps are identical and all measures are nonnegative.
4. Consequently the scalar caps of the previous notes hold as well: they were derived from these same envelopes and marginal inequalities, and are redundant here.

Any nonnegative measurable density f(w)<=7.65 can be obtained by pointwise downscaling in w, preserving all upper constraints. In particular the **inserted component** of the cap-26 profile has constant density .875/.119=125/17=7.352941...; the translated inserted profile on its overlap with I has density .866/.1189=8660/1189=7.283431... . Both lift. For a fixed high-pair field, its conditional distribution of the two high exponents given w can be retained, by attaching these cofactor labels independently of those exponents at fixed w. This is a disintegration of a relaxed measure, not a divisibility construction.

The proof does NOT claim that the entire previous positional cap-26 field survives with its retained genuine I-pair contribution, which was bounded above by .6. A pointwise guaranteed spare capacity for that contribution here is only 7.65-125/17=.2970588... (for the original profile). No lower bound on the retained component is assumed. Nor do we lift all small-divisor incidences of the complementary rows.

A further exact consequence is that even adding total count <=1 and the global scalar log budget (weighted I mass <=K-.5) does not force a strict saving. Choose the constant density

    f_crit = (7/6) / integral_a^b (K-w)dw = 1000000/138159.

Its count is 1000/1161=.861326... and its weighted I mass is exactly 7/6. This limiting field can satisfy the scalar total log equation by giving the remaining 161/1161 fraction of rows no high marks and small-factor log mass K each: I-row cofactor log mass is 1873/6966, and the sum is .5. This last assignment is only a scalar consistency check, not a simultaneous realization of actual small prime factors, conditional distributions, or fixed-height CRT. A strict pointwise saving cannot be derived from the specified local inequalities plus those scalar restrictions alone.

## Proof: disjoint partition and pointwise inner boxes

### 1. Split off the full overlapping canonical class

The limiting singular harmonic measure on smooth cofactors has the following three disjoint largest-prime classes:

- large mark t>c: density 1_(t<=w) against dw dt/t (b<2c);
- middle mark c0<=t1<=c: density R1(w,t1)=rho((w-t1)/t1) against dw dt1/t1;
- very smooth: density R0(w)=rho(w/c0) against dw.

The extended canonical two-prime class lies in the latter two classes. Its harmonic density is R2(w,t1,t2)=rho((w-t1-t2)/t2) against dw dt1 dt2/(t1*t2) on
    eps<=t2<t1<=c, t1+t2>c, t1+t2<=w<=t1+3*t2.
The support inequalities encode e>=1 and e<=p2^2. The prime cutoffs and strict diagonal have null boundaries. Counted multiplicities in e are allowed as in 969ce7f; the two marked primes themselves are distinct. All these densities were obtained by exact singular harmonic inclusion-exclusion.

For a fixed (w,t1) put
    C(w,t1)=integral_(canonical t2 support) R2(w,t1,t2) dt2/t2.
This is the fraction of the largest-prime harmonic stratum occupied by the canonical class. The leftover middle envelope, per dt1/t1, is therefore E(w)[R1(w,t1)-C(w,t1)]. The leftover very smooth envelope is E(w)[R0(w)-integral_(t1<c0) C(w,t1) dt1/t1]. The subtracted measures are exactly those inside the canonical class, not just the boxes we choose to use later. These differences are nonnegative by the disjoint arithmetic partition of the harmonic measure. The overlapping p1 and composite constraints thus apply to one and the same measure.

### 2. Explicit lower envelopes on cells

For w interval [l,h], largest-prime interval [u,v] and second-prime interval [j,k], use absolute Lebesgue coordinates dw, dt1, dt2 (reciprocal weights are part of the densities below). All grid endpoints are rational, common denominator Q=6,000,000. Positive cell mass variables represent constant Lebesgue density on their whole cell.

Only include canonical boxes entirely in the canonical support, checking
    k<=u, u+j>c, v+k<=l, h<=u+3j.
The null equality boundaries do not matter. A rigorous LOWER density available on such a box is
    E(l) * rho_lower((h-u-j)/j) / (v*k).
This follows from increasing E, decreasing rho, and the denominator bounds. For large marks require v<=l, use E(l)/v. For middle noncanonical and very smooth noncanonical, use their envelope differences, lower-bounding R1 or R0 and upper-bounding the WHOLE canonical fraction C.

To obtain the latter, for fixed cells in w and t1, any allowed t2 lies in
    [ max(eps,c-v,(l-v)/3), min(v,h-u,c) ].
Round the lower endpoint **down** to the exponent grid, never up. Partition this interval by a finer t2 grid of half the cell mesh. For a subinterval [j,k], the true rho is at most rho_upper((l-v-k)/k) wherever the canonical support is nonempty. Thus
    C_U(l,h,u,v)=sum_(subintervals) rho_upper((l-v-k)/k)*(k-j)/j
is an upper bound for C on the entire w,t1 cell, rounded up termwise. The middle complement has available lower density
    E(l)/v * max(0, rho_lower((h-u)/u)-C_U).
For the very smooth complement sum C_U*(v-u)/u over t1 cells from c/2 to c0 (t1<=c/2 cannot cross c in two factors). Subtract this upper number from rho_lower(h/c0), take positive part, multiply by E(l). Noncanonical masses do not use any harmonic density reserved for unused canonical boxes.

The rho enclosures are as in 6453df3, with both upper and lower sums now: on [1,2] use 1-log z; on [2,3] bound integral_2^z log(x-1)/x dx by left/right rectangles with mesh .001 (integrand increasing since x/(x-1)>log(x-1) there). Logs are bounded by a 14-term positive atanh series and geometric remainder after powers-of-two reduction. For intermediate arguments use monotonicity and grid endpoints outward. If a canonical-support check fails, no canonical variable is introduced, but all potential canonical mass is still subtracted in the complement above. All lower masses are rounded down to 10^-12.

This is an INNER approximation to the continuous feasible cone, unlike a midpoint or outer LP. A feasible rational vector proves an actual continuous feasible field: the cell density is constant and no larger than the true envelope everywhere off null boundaries.

### 3. Stronger rectangular marginal constraints

Let t be a fixed largest prime or the sum of a tuple. The conditional count cap is
    F=1/(1+log_+(beta/alpha)), beta=(.5-t)/2.
For a large mark alpha=b-t; for a middle mark alpha=min(t,b-t); for a canonical tuple alpha=min(b-t,t2). Use the smallest possible alpha and largest beta on each full mark cell, obtaining F_lower. Then impose the mark-cell count bound F_lower*(v-u)/v for a single prime, and F_lower*(v-u)*(k-j)/(v*k) for tuples. Impose the weighted bounds with F_lower replaced by K-.5. As the densities on cells are constant in the mark coordinates, dividing by the geometric mark-cell lengths shows that these constraints imply the required pointwise almost-everywhere conditional marginal inequalities, not just their averages.

For a middle mark cell, sum BOTH its noncanonical variables and ALL its two-prime variables in the same marginal constraints. For a very smooth canonical tuple only the tuple constraints are required; no middle mark budget is assigned to it. In the dominant subset, dropping the non-dominant variables can only reduce both count and weighted log, and F is the same, so the earlier dominant constraints hold automatically.

The weighted coefficient on a w slab [l,h] is the exact mean K-(l+h)/2, because the density is constant on that slab. All count and weighted budgets are rational. No float coefficient is needed to verify feasibility.

### 4. Certificate and quantitative obstruction

The companion generates the inner boxes and their integer capacity and marginal constraints. It asks SciPy/HiGHS for a candidate mass vector maximizing the minimum total density of any w slab. Solver optimality is irrelevant. Round nonnegative candidate masses down after a .999 shrink, clip to the exact integer capacities, then, if a marginal is still too large, decrease the participating masses by the exact rational ratio of the right side to the row sum, rounding down. All such corrections are monotone and cannot break an earlier positive upper inequality. Finally check EVERY positive marginal and cell bound in exact integers (weight coefficients use denominator 2Q). Verify the minimum w density in exact Fraction arithmetic. Downscale on each w to the requested f(w). This step preserves every upper inequality, and it produces the given density exactly even if f varies inside a slab.

Observed independent mesh runs:

| max mesh | positive-capacity boxes | constraints including w slabs | exact minimum density in witness |
|---|---:|---:|---:|
| .002 | 103,065 | 5,302 | 7.282202250 |
| .0015 | 246,725 | 9,392 | 7.494556764 |
| .001 | 814,203 | 20,685 | 7.650778244 |

All exact upper inequalities passed after down-rounding; no tolerance repair was needed in these three runs. The .0015 mesh suffices to prove survival of both inserted profiles. The .001 mesh provides the advertised conservative 7.65 guarantee and handles any additional retained density up to its stated slack. The coarser .002 result is enough to saturate the scalar global log budget even though it is not enough for both inserted profiles. Thus no conclusion relies on an LP optimum or the numerical convergence of these mesh sizes. The script recomputes a witness using an LP solver and checks it rationally; it does not store the large numerical candidate vector in the repository. Independent reproduction uses Python/NumPy/SciPy with the optional mesh argument .001. Lean/lake unavailable.

## First unsupported estimate / gaps

The new local cofactor caps of 539a996..6453df3 are valid improvements on separate scalar envelopes, but the explicit joint lift prevents using them alone to prove a strict saving under the global budget. The actual full field still has constraints NOT imposed here: joint incidences of every small prime or composite divisor with all rows, exact positional congruences q*r|N-ell, further high-pair marginal constraints outside I, and uniform effects from the lower strips. The inserted cap-26 profiles survive the tested local constraints; the full retained component has not been shown to survive. A new constraint must use residual-factor information not determined by the largest-prime and canonical-prefix labels, or couple the I-band to the other bands. The pointwise target V_(16,rest)^+<=.296 (S=1.10, delta=1/3000), the larger Wall II, Lemma Omega and Goldbach remain open. The oracle theta=.653 of 6453df3 is not tested here and is unproved as a transfer.

## Next action

Stop treating ever sharper separate class caps as a sufficient global mechanism. Use the exact lift as a countermodel benchmark. Impose full residual prime-incidence budgets (including primes not selected as marks), coupled across I and the complementary rows, or a genuine large-residue signed cancellation constraint. Test their feasibility with a common row log budget. Keep the paid specialist reports separate from local reasoning.

**Campaign status:** 05:08 UTC Dec 30 schedule query for main 715bb7a still empty, following the earlier direct workflow-page check displaying zero runs. No new sprint artifact, cost JSON, API key or billing error was accessible; no inference about the cause of the missed record. Legacy run 52603223488 previously completed successfully (estimate USD 1.656608, not counted in sprint). #157 remains open; #158 is the new independent scientific audit. No paid dispatch, rerun, call, cap change or modification of main.

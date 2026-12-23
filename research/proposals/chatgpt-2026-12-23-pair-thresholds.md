# Mur II. Sharp pair-cap thresholds in the one-appendage family

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-23
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, obstruction to passing from AP2 to SP3
- **Status:** proved within an abstract family. No arithmetic counterexample.
- **Assumptions:** elementary counting, integration and the stated limiting constraints only.
- **Dependencies:** [#61](https://github.com/paulbado/Goldbachproof/pull/61) at a2e8415a56460b8482e7ddf0551bb2c4cd655292 for the model. The F profile at 1189a8bfe1d13819d3fd810ac5a9c125089bd5db and [#75](https://github.com/paulbado/Goldbachproof/pull/75) at e07b7dd149c037385aa99dbb774ceed12b1b4c73 are imposed as abstract constraints. Their analytic validity is not needed for this obstruction. SP3 is (30) in the [Cycle 3 report](https://github.com/paulbado/Goldbachproof/actions/runs/51148832790).

## Statement

Fix K=5/3, a=2/3. Append V in [a,1] to the normalized cycle lengths of a uniform permutation scaled to total mass m=K-V. Let n, the permutation size, tend to infinity. In the limiting model impose the F log-marginal cap, with no atom at 1. Impose also a product-weighted pair cap D on the sorted triangle (1/2<t<u<1, t+u<K), meaning that the expected measure of pairs multiplied by tu is bounded by D times area. Then the **least feasible D** in the entire family is

    D0 = 2/log(3/2) in (4.93260,4.93261).

If in addition every small-coordinate factorial test of total exponent below .8427 must match the unrestricted reciprocal-product law, the least feasible D rises to

    D1 in (10.708671875,10.70867431640625).

Both values are attained. In particular the proposed constant 12 from #75 admits even the second model. Every law in this family gives at least log(4/3)>.2876 pairs per row with smaller factor below .81, exceeding the SP3 target .235. Thus that implication fails at the level of these limiting constraints.

## Proof or derivation

For fixed inner cycle sizes j_1,...,j_r, counting ordered disjoint cycles gives expected multiplicity 1/(j_1...j_r) when the sum is at most n, zero otherwise. Conditional on V, passage to Riemann integrals for fixed continuous tests away from zero gives reciprocal-product density truncated by sum<=m. The inner log-weighted first marginal is Pr(m>=t). As V is interior except possibly at 1, the F constraint and no top atom imply that V has a density g. Write h(t)=t g(t), extended by zero off [a,1]. Its normalization is integral h(t)dt/t=1. On [a,1) the imposed marginal cap is

    h(t)+Pr(m>=t) <= F(t)=12/(13/3-3t).

Below a the marginal is at most one and respects F. There is at most one inner factor above 1/2 since m<=1. Hence the sorted product-weighted pair density is exactly h(t)+h(u) on the triangle. The inner log mass below 1/2 tends to 1/2, so the large log mass tends to 7/6. No component exceeds one. If the inner part has a factor above 1/2 its remaining mass is less than 1/2, otherwise all of m is small. In particular the gap (1/2,2/3) is empty. Unrestricted factorial tests of total exponent strictly below 2/3 automatically agree with the baseline since the appendage cannot enter them.

### 1. Reflection gives the exact unrestricted optimum

On [a,K/2) the pair cap implies h(t)<=D/2 almost everywhere. Otherwise a positive-measure set of violations gives a positive-measure set of ordered pairs violating the cap. Also h(t)+h(K-t)<=D for almost every a<t<K/2. This last statement requires care because the boundary itself has zero area. Choose t and K-t both Lebesgue points and average over (t-e,t) times (K-t-e,K-t) before letting e decrease to zero.

On the smaller coordinate 1/t>1/(K-t), so the reflected sum satisfies

    h(t)/t + h(K-t)/(K-t) <= (D/2)(1/t + 1/(K-t)).

Integration gives 1<=(D/2)log(1/a). At equality both pointwise inequalities must be equalities almost everywhere. Conversely constant h=1/log(1/a) on [a,1] works since 1+h<F(a) and F increases. Thus the optimal appendage is unique up to null sets. The constant product density on the subtriangle where both factors exceed a forces the bound to be sharp.

### 2. Additional small-coordinate matching

Set c=.8427, b=K-c<K/2. Matching all factorial tests with every coordinate below 1/2 and total below c is equivalent to m>=c almost surely. Indeed their relative density at total T is Pr(m>=T). If some positive mass has m<=d<c, take two small coordinates with sum between d and c and a small neighborhood entirely within the test region. The converse is immediate. Thus V lies in [a,b] and Pr(m>=t)=1 there. Put H(t)=F(t)-1. The exact capacity condition becomes

    M(D) = integral_a^b min(H(t),D/2) dt/t >= 1.

Necessity follows from §1. For sufficiency normalize the clipped density by dividing it by M(D), taking h=0 outside [a,b]. Both caps then hold everywhere almost surely. With x=max(a,min(b,(13/3-12/(1+D/2))/3)), integration gives

    M(D) = (23/13)log(x/a)+(36/13)log((13/3-3a)/(13/3-3x))
           + (D/2)log(b/x).

This increases continuously and strictly up to 2H(b) and is constant thereafter. The companion script uses the odd-power series of log with a rational geometric tail, proving M(137071/12800)<1<M(4386273/409600) and M(12)>1.0005. At the unique crossing the law is forced by saturation. The formulas extend to any c in [K/2,1) whenever the unclipped capacity is at least one.

### 3. The actual obstruction to the pair statistic

Conditionally on any V, every inner component in (1/2,2/3) forms a pair with V and is its smaller coordinate. Its expected count tends to the integral of dt/t there since m>=2/3. This already forces a contribution log(4/3) to the analogue of the normalized statistic in SP3. In fact the rectangle (1/2,2/3) times (2/3,1) has exactly that unweighted mass, independent of g. The product-weighted mass on this rectangle is E[V]/6>=1/9. These identities apply to the whole family, not only the two extremizers.

For the uniform-cell interpretation, conditional first-cycle counts on any interval above 1/2 have Riemann error O(1/n) uniformly in m and interval endpoints, also after weighting by the coordinate or cutting at V. Integrate the two possible orders against g. For a grid of mesh comparable to 1/L, n/L² tending to infinity suffices to sum these errors over arbitrary sets of cells. Thus adaptive cell selection in (1) of #75 does not evade the obstruction.

## First unsupported estimate / gaps

These models contain no prime labels, shared divisibility at different rows or congruences in N. They do not establish any arithmetic lower bound. They show why the pair cap even when combined with the F cap and the indicated small-factor tests does not imply SP3. Eliminating this family alone would still leave other possible limiting laws.

## Quantitative gain (or quantified obstruction)

A global coefficient strictly below 2/log(3/2) would rule out the entire family. Merely lowering 12 to 11 still permits the stronger law matching all the indicated small-factor tests through .8427. For comparison a targeted upper bound strictly below log(4/3) on the single rectangle in §3 would also rule out every law in this family, allowing much weaker bounds elsewhere.

## Next action

Seek a bound on that rectangle with an additional sharing or rank condition forced by actual bad families. Test whether such a condition is available before substituting a restricted count for the full rectangular statistic.

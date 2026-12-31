# Wall II — uniform signed-moment obstruction to one-threshold PD tilts

- Author/lane: ChatGPT coordinator for PI Idriss Olivier Bado.
- Date: 2026-12-31 UTC.
- Base main: 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- Source branch PR #121: da9b2cfaed760b9837c38264d1c5d33ade5c0805; 9110b2532b2a03907f58daf630a2c4a40ec434c9 introduced the explicit tilt.
- Dependencies: same-cycle specialist eba759e283af21a980509c7c54bf2b8a33ab2632, and 3896783c8955b0606fc5b27d35f0b12061252307 (fixed theta signed and integer moment obstruction). This note changes the quantifiers and gives a single test for a continuum of thresholds, not a reuse of the fixed-theta test.
- Status: proved uniform obstruction to the specified abstract family and its convex hull; no exclusion of all admissible selected laws, no arithmetic closure.
- Assumptions: strict unweighted BV factorial identities of orders 1 and 2 on sum < h, selected harmonic shape cap H(w)dw PD(w), and fixed marginal density g. The PD factorial density is derived in 919c549; primary Bharadwaj–Rodgers arXiv:2402.11884v4 Lemma 8 Eq.(7) (reopened in both prior tilt note and this cycle's specialist audit); no moving-N convergence transfer asserted here.

## Statement
K=5/3, h=1/2, a=379/1500, b=223/600, g=1000000/138159, c=161/1161; let selected W have subprobability density g dw on [a,b]. Write L_theta for the count of marks >theta in the PD(w) partition. For every theta in [1/4,b] (thus b<2theta), p_theta(w)=log_+(w/theta). Consider any genuine probability tilt of PD(w) with multiplier
    1+delta (L_theta-p_theta(w))
where delta is a real constant (either sign) and the selected law is dominated by H(w)dw PD(w), H(w)=2/(h-w). Then NO common C partition law can complete S to the strict BV hierarchy of orders 1,2. This also excludes convex mixtures of these admissible selected laws with mixture weights independent of w.

Define f constant on 24 equal subintervals of [.02,.2499], with values (in hundredths)
    -7,-12,-18,-24,-30,-36,-41,-46,-49,-52,-53,-53,
    -49,-43,-35,-24,-11,3,18,34,51,68,85,100,
and f=0 outside. For X=sum over row mark occurrences f(x), every such completion would satisfy
    E[1_C (X+.53)^2] < -.007.
The observed maximum numerical certificate upper is -0.00722047...; exact rational bound checked, with uniform theta mesh errors.

## Proof
All tuple members in this test have x<theta and sums <h. Factorial Palm insertion, as in 9110b25, gives selected factorial density (relative to prod dx_i/x_i) equal to g times the integral from l=max(a,min(s,b)) to b of
    1+delta [log_+((w-s)/theta)-log_+(w/theta)]
where s is the tuple sum, for s<=b (zero otherwise). Subtracting from the strict BV density 1 yields C density r0(s)+delta r1(s), where
    L_theta(x)=0 if x<=theta, x log(x/theta)-x+theta otherwise,
    r0(s)=1-g(b-l),
    r1(s)=g [L_theta(b)-L_theta(l)-L_theta(b-s)+L_theta(l-s)].
For every genuine common law the expansion of the nonnegative square gives
    E_C = c(.53)^2 + integral (f^2+1.06 f)(x) r(x) dx/x
           + double integral f(x) f(y) r(x+y) dx dy/(xy).
Distinct occurrence factorials are used, including for the same bin. No estimate at exponent sum >=h enters.

Uniform parameter range: if theta>=a and theta<b, the cap for configurations with L_theta=1, w approaching theta from above, necessarily implies delta<=2/[g(h-theta)]-1. If theta<a, take w approaching a from above and use p_theta(a)<=a/theta-1; thus delta<= (2/[g(h-a)]-1)/(2-a/theta) for delta>=0. Each event L_theta=1 has positive PD mass for w>theta; taking the limit is therefore valid under almost-everywhere measure domination. Positivity of the tilt on the same event gives delta>=-1 when theta>=a, and delta>=-1/(2-a/theta)>-51/50 when theta<a. At theta=b the tilt is identically one, regardless of delta. All nontrivial laws thus included in the certified rectangular intervals, with delta upper <6/5. No sufficient-only weighted bound is substituted for a necessary bound.

## Exact uniform certificate
Write Q0 for the untilted square identity and Q1(theta) for the coefficient of delta. Kernel bounds: 0<=r0<=1, 0<=r1<=g(b-a)log(b/theta)<1. The Lipschitz constants in s are g for r0, and g[(b-a)+(b-1/4)]/(1/4) for r1. Indeed the integrand in r1 is p_theta(w)-p_theta(w-s), with derivative in s bounded by 1/theta; the moving lower endpoint costs at most log(b/theta). The latter is bounded by (b-theta)/theta. In theta the difference of the two log-positive terms has derivative magnitude <=1/theta, so r1 is Lipschitz with constant Lt=g(b-a)/(1/4), also across clipping boundaries.

Subdivide each of the 24 intervals into 100 equal cells; step Hx=2299/24000000. Midpoint replacement of the kernels costs at most Ls Hx (W1/2+WV^2), where W1>=integral abs(f^2+1.06 f) dx/x and WV>=integral abs(f) dx/x. For each cell, compute log ratio by five positive atanh terms, exact rational, tail <1e-18. Floor the signed single weights (f^2+1.06f)log ratio and f log ratio at scale B=1e9; each signed weight error <2/B. The double weights are their exact integer convolution (equal spacing of midpoints), then floored at scale B. Their total l1 error is <=eps1(2 sum abs rounded f weights+eps1)+(2n-1)/B with eps1=2n/B, n=2400. This follows by expanding the convolution difference. The script checks absolute partial sums are within signed 64-bit ranges, includes both errors in the enclosure, and uses no floating-point certification.

All midpoint x and x+y and theta grid endpoints are exact at denominator D=48e6. Compute r0 by floors with error <10/B. For L_theta use z=(x-theta)/(x+theta) after clipping x>=theta. z<=.2; compute z and z^2 by integer floors at scale B, then p_j=floor(p_(j-1)*z2/B), j=1..7, starting p0=floor(B z). The error of scaled z is <1, that of scaled z2 <1.4, that of each scaled p_j <2 by recurrence .04*2+.2*1.4+1<2. Thus the summed eight divided terms with floors and multiplication by two have log error <50/B (the atanh tail <1/B). Since x<=b<.4, multiplying by x and subtracting x-theta gives L error <22/B. Combining four L values, multiplying by g and flooring gives r1 error <700/B, comfortably covered by 3000/B in the verifier. All integer products in these operations are bounded by B^2 or 4B*g.numerator, and the array dot products are explicitly bounded by absolute sums. Both actual kernel magnitudes <1, so signed weight errors are paid without sign assumptions.

The resulting exact enclosures have Q0 midpoint -0.012042629..., Q0 error <.000653, Q1 error <.000633. Split [1/4,a] and [a,b] into rational intervals of length <=.0001. For each use r1 at the exact midpoint on D (rounded by at most 1/D), pay Lt times maximum endpoint distance times (W1+WV^2). The necessary positive delta cap has an interval upper (right endpoint when theta>=a, left endpoint in denominator otherwise); negative delta cap is -51/50. Take the larger of positive and negative endpoint contributions, including zero. The maximum certified upper < -7/1000. This covers every real theta and delta in the declared family, not just mesh points. The same square has negative expectation for every component, hence also for convex mixtures (including arbitrary probabilistic mixtures of the admissible family).

## First unsupported estimate / gaps; quantitative gain
The one-threshold tilt may be altered by general conditional densities depending on w, on multiple marks, or on the full partition; these are not ruled out. Convex mixtures with components violating the harmonic cap individually are also not covered. The conclusion is for fixed selected W density g, not all critical W marginals. The former two-bin test can in fact be numerically repaired by shifting theta near .274 and larger delta; the new fixed 24-bin test rules out the whole harmonic-capped family even without BT, weighted factorial positivity, or single-path restrictions. Global Mur II, Lemma Omega, V_(16,rest)^+<=.296 and Goldbach remain open.

## Next action
Use signed second moment constraints jointly with all-row support functions to construct a continuum dual excluding broader selected-law families, instead of tuning one-mark tilts. Treat the signed moment as a linear functional on complete row laws. Companion Python exact fixed-point check passed (including all integer range bounds and log truncation); Lean/lake unavailable. No external paid API call, rerun, main or workflow changes.

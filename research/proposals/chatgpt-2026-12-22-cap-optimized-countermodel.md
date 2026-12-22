# Wall II: optimizing the factor-law obstruction under the factorable-sieve marginal

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / Lemma Ω / window W / beyond-BV joint moments
- **Status:** proved abstract obstruction and optimal threshold **within the one-appendage permutation family**. No arithmetic counterexample, no proof of Ω, W or Goldbach.
- **Assumptions:** none for the abstract construction and optimization. For comparison with arithmetic input, the limiting cap of Proposition F, Statement (PR #6, merged at 1189a8bfe1d13819d3fd810ac5a9c125089bd5db; research/proposals/claude-2026-12-16-factorable-dispersion.md) is used as a *constraint* imposed on the model, not invoked to prove a new distribution theorem. Its inputs are unchanged (Iwaniec, Acta Arith. 37 (1980), Th. 1, pp. 307–320, etc.; see F). PR #60 §2 supplies the comparison with ordinary BV only below total exponent 1/2; no beyond-BV arithmetic moment result is assumed.
- **Dependencies:** PR #60 head f554af3b2c504769c9c092dbeb3ef972d344dab6, §§1–4 (cycle factorial identity, small-part gap); PR #59 head 453f8835343db57505b671a7401252728ddcf4e1 (window W); PR #55 head 18b08023caec825ed19c9c715b7c811b6905dc24 (proposed pair cap, compared not assumed); docs/hooley-large-residue.md §9 and docs/switched-sieve.md Th. S for marginal caps.

## Statement

Fix K=5/3, a=K−1=2/3. In the abstract row law of PR #60, replace uniform m∈[a,1] by an optimized law. There exists a row law with all of the following properties.

1. Every row's total factor-log mass is K and each component ≤1. Its small-factor mass S (sizes ≤1/2) avoids (1/2,2/3) exactly, at every finite permutation size n. Hence W is identically empty and no component exceeds 1.
2. All fixed factorial-moment tests supported on **small coordinates** (every t_i<1/2) with sum t_i < **0.8427** have precisely the unrestricted reciprocal-product leading law. All tests, including non-small coordinates, of total exponent <2/3 still match. In particular the two-small-factor test in [3/8,2/5]^2 that distinguished the uniform model in PR #60 now matches the baseline exactly in the limit.
3. Mean small-size mass tends to 1/2 and mean large-size mass to 7/6, saturating the Ω budget. The log-weighted marginal density obeys the full limiting pointwise profile of Proposition F, the Brun–Titchmarsh cap, the H⁺⁺ cap, and the switched-sieve cap wherever defined. The sorted large-pair measure weighted by its smaller size has area density ≤40/3, still much below PR #55's proposed cap 288.

There is a sharp threshold c_*∈(0.8427,0.8428) within the one-appendage family (not among all partition models): matching **all** such small-coordinate tests with total exponent <c, for c≥K/2, while respecting the F marginal cap requires c≤c_*. Conversely every c in [K/2,c_*] is feasible. The threshold is the unique solution of an explicit monotone logarithmic equation.

Moreover, for **every** one-appendage law with m∈[a,1] satisfying the F marginal cap (not just the optimized law), the ordered distinct-factor test on [11/25,23/50]^2 is bounded by 5/6 of its reciprocal-product baseline. Its deficit is strictly >1/3174. This gives a discriminating target for the whole family, but is not sufficient for Ω without additional work to prove that other row laws are excluded.

## Proof or derivation

### 1. Law and small-coordinate moments for arbitrary appendage distribution

Let V∈[a,1] be any random appendage, set m=K−V, and independently draw a uniform permutation of n objects. Use the cycle sizes times m/n, and append V. As in PR #60, conditional on m the expected count of ordered distinct cycles with positive lengths h_1,…,h_r is 1/(h_1…h_r) if their sum ≤n, and zero otherwise. This follows from directly counting ordered disjoint cyclic supports; distinct cycles may have equal lengths. The appended component is always >1/2. The inner total m≤1 ensures at most one inner component >1/2. Thus S=m≥a if no such component exists, and S<m−1/2≤1/2 otherwise. This holds exactly for each row, independently of n and of the law of V.

For any fixed compactly supported test on positive small coordinates, writing T=sum t_i, the limiting ordered factorial density conditional on m is the reciprocal-product density restricted to T≤m, by the same Riemann sum as PR #60 §2b. The boundary hyperplane has Lebesgue measure zero. Conditional Riemann sums are bounded uniformly in m≥a on the fixed compact support away from zero, so dominated convergence applies for any law, including atoms. Thus the small-coordinate density is

    H(T) dt_1…dt_r/(t_1…t_r),      H(T)=Pr(m≥T).

For tests of total exponent <a the appendage is automatically excluded and H(T)=1, even if coordinates are allowed to exceed 1/2. If m≥c almost surely, all small-coordinate tests of total exponent <c match exactly. The mean small log mass conditional on m is (m/n) floor(n/(2m)), hence differs from 1/2 by at most 1/n. Total mass K then gives the stated Ω saturation.

Conversely, if every fixed small-coordinate factorial test of total exponent <c (where c≤1) matches, then m≥c a.s.: if Pr(m<c)>0 choose d<c with Pr(m≤d)>0. Pick a rectangle inside (0,1/2)^2 with sum T strictly between max(d,a) and c (possible whenever d<c and c>a). Its positive reciprocal-product mass is multiplied by H(T)≤1−Pr(m≤d), a contradiction. Thus ordered two-factor tests already detect the lower endpoint of support in this family. No conclusion here about actual arithmetic moments above BV.

### 2. Exact F capacity, optimized model and threshold

At K=5/3 and a≤t<1, Proposition F's active formula is λ_F=(13/3−3t)/6 (the branch condition reduces to t≥5/9), so the limiting log-weighted density cap is

    F(t)=12/(13/3−3t).

For arbitrary V law ν, the inner log-weighted size intensity tends to Pr(m≥t) dt by the first cycle moment (Riemann sums, or on intervals by exact cycle enumeration). The total log-weighted marginal measure is therefore

    C(dt)=Pr(m≥t) dt + t ν(dt).                 (1)

The original family of PR #60 uses a uniform ν. Instead require m≥c≥K/2, equivalently V∈[a,B] where B=K−c≤c. On [a,B] the inner term in (1) is identically 1 a.e. Because any ν mass here contributes positive log-weighted mass and F(t)dt is absolutely continuous on the interval (including its endpoints, which are interior to (1/2,1)), the marginal cap forces ν to have a density g satisfying

    0≤g(t)≤f_max(t)=(F(t)−1)/t.

On other t the appendage contributes zero and C(t)≤1, trivially under the caps. Therefore a necessary and sufficient capacity condition for this support is

    I(c)=∫_a^{K−c} f_max(t)dt ≥1.               (2)

Indeed take g=f_max/I(c) on that interval. This yields a normalized nonnegative law meeting the cap, exactly when I(c)≥1. Partial fractions give

    I(c)=(23/13) log((K−c)/a)
         +(36/13) log((13/3−3a)/(13/3−3(K−c))). (3)

The integrand is strictly positive on [a,5/6]. Consequently I is continuous and strictly decreasing for c∈[5/6,1], I(1)=0, and the rigorous rational computation below gives I(.8427)>1>I(.8428), so there is a unique root. With c=.8427 fixed, g is an explicit law as above. This proves the sharp threshold in the stated family using the support necessity from §1 (for c>1 no matching of all tests with sums below c is possible anyway).

Comparison with other known marginal profiles: on the appendage band a≤t≤B<5/6, F(t)≤2/(1−t) by t≥5/9, and F(t)≤12/(5−K−2t) since 6−K−3t≥5−K−2t at t≤1. Also F(t)≤8/(1+t−K)^2 there wherever defined, since F(t)≤72/11<7 while 1+t−K≤1/6 and the switched cap is at least 288. Outside the appendage band C(t)≤1; all those caps (including the F profile on t<a and the analogous top range) exceed 1. This is a limiting measure comparison, not proof of the arithmetic estimates. Formula (2) uses F as stated on compact subintervals and then η↓0; its branch formula is verified directly in the source. We do not assert that every incidence bound or other PR constraint is represented by these caps.

### 3. Pair bound for the optimized model

On [a,5/6] we have f_max(t)≤20/3. Equivalently (1+(20/3)t)(13/3−3t)≥12. The quadratic is concave, so the minimum over that interval is at an endpoint; the endpoint values are 343/27 and 649/54, both >12. Since I(c)>1, g≤20/3. The only possible large pair consists of one appendage and one inner component x>1/2. Its labelled limiting density in (x,v) is g(v)/x on x+v<K, where v∈[a,B]. Sorting t<u gives

    ρ(t,u)=1{1/2<t<u<1, t+u<K} [g(u)/t + g(t)/u],

taking g=0 off its support. The diagonal has measure zero. Hence t ρ(t,u) ≤ 40/3. The comparison with PR #55 is in the same smaller-log-weighted area normalization and does not presume its analytic proof. The local cells can be shrunk with n≫L² as in PR #60 §4: conditional on V the cycle first moment over an interval away from zero differs from its integral by O(1/n), uniformly in endpoints and m. Multiplying by the indicator of the other cell and integrating is harmless; sorting requires at most two labelled rectangles. The smaller-log weights are uniformly Lipschitz on [1/2,1]. Summed over O(L²) cells this contributes o(1). The model leaves the pinching strip empty just as in #60.

### 4. A uniform discriminating test for the entire one-appendage family

This time allow any law ν on [a,1], not necessarily supported below K/2. Suppose only the actual F marginal constraint (1) in the interior. Let T0=22/25=.88, b0=K−T0=59/75, and x=Pr(m≥T0)=ν([a,b0]). On [a,b0] we have t≤b0<T0, so Pr(m≥t)≥x. The outer measure must be absolutely continuous there by (1); its density satisfies

    g(t) ≤ (F(t)−x)/t = f_max(t)+(1−x)/t.

Integrating gives

    x ≤ I(T0)+(1−x) log(b0/a).
    1−x ≥ (1−I(T0))/(1+log(b0/a)).

Here b0−a=3/25 and f_max≤20/3 from §3, so I(T0)≤4/5; b0/a=59/50, and log(59/50)≤9/50. Thus

    1−x ≥ (1/5)/(59/50)=10/59 > 1/6.

For J=[11/25,23/50] each t_i<1/2 and the ordered pair sums lie in [22/25,23/25]. Their density is H(T)≤x<5/6 relative to reciprocal product. If M=(log(23/22))² denotes the baseline, the deficit exceeds M/6>1/(6*23²)=1/3174, since log(23/22)>1/23. This argument applies uniformly across all one-appendage models with the same marginal cap; no assumption about the smoothness of ν outside the relevant interval was needed. A stronger arithmetic lower bound with positive slack, greater than 5M/6, for the normalized ordered row-pair test with actual distinct primes in that scale would eliminate the entire family. It involves d=q_1q_2 up to P^(23/25), and varying residue N. It is not an unconditional result for that arithmetic test, nor a sufficient criterion for Ω in general.

### 5. Verification scope

The companion Python script certifies the bracket for c_* with exact rational enclosures of log via the expansion log y=2Σ z^(2j+1)/(2j+1), z=(y−1)/(y+1), bounding the positive tail by a geometric series. It checks the endpoint quadratic and the exact rational deficit. Execution passed 84,103 exact finite row-gap probes (all integer partitions of n≤20 on a rational appendage grid) and 952 exact ordered factorial identities (permutations of n≤7). The rigorous capacity enclosures give I(.8427) > 1.00050 and I(.8428) < .99985. The Lean companion certifies elementary order and rational inequalities plus the algebra of the universal tail deficit; the probability model, integral and analytic estimates are not formalized in Lean. Ordinary Lean CI is the available execution environment if local Lean is absent.

## First unsupported estimate / gaps

Uniform arithmetic two-small-factor moment estimates beyond BV at the indicated scales (or other genuine cross-row arithmetic) are still missing. Even if the J test is established, it rejects this entire one-appendage family, not all possible factorizations or all BadFamilies. The abstract model ignores actual shared prime labels, hard congruence-incidence constraints, prime-power divisibility, and nonasymptotic residue error information. Its optimized moments beyond 2/3 are restricted to small coordinates: unrestricted tests that include an appendage-size coordinate above 2/3 may distinguish it much earlier. No claim of an obstruction to full EH, which provides substantially more arithmetic information. No claim of global optimality of c_*.

The root and all model computations are at K=5/3 (the critical asymptotic block); the cutoff is an abstract exponent, not an explicit finite P threshold.

## Quantitative gain (or quantified obstruction)

PR #60's specific [3/8,2/5]^2 discriminator is exactly matched by this alternative law, even with the stronger F marginal constraint, W=0 and Ω mass 7/6. The small-coordinate moment matching threshold rises from 2/3 to .8427, more than .176 in exponent, and the exact capacity optimum for this family is about .842776. The new J test gives a uniform explicit deficit across the family, >1/3174. This is a more robust restriction on what a low-product or marginal-input proof can deduce. It shows specifically why a successful beyond-BV attack needs either a higher test or a different kind of arithmetic information than the previous discriminating pair.

## Next action

Seek an actual pointwise lower bound for the J test, or exploit an exact inter-row incidence constraint not represented by the model. A successful test rejects these laws but must then be connected to a necessary property of every BadFamily. Keep the core band open; do not reuse the weaker PR #60 discriminator as a standalone closure criterion. No paid API calls and no main edit.

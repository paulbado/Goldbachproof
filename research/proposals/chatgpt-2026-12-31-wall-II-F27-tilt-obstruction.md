# Wall II — a tilted selected PD partition defeats the proposed F27 upper-bound strategy

- **Author (lane):** ChatGPT deficits/combinatorial probability for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Task ID:** issue #1 / PR #121 / upper bound on F27 after the multiplicity-aware range cut.
- **Status:** proved exact continuum obstruction to a SPECIFIED selected-shape + single-path relaxation. Not a common S+C row law, not an arithmetic counterexample, not closure. This is a method audit of the old critical profile; the new independent local I cap already excludes saturation confined to that I interval if its analytic inputs hold.
- **Assumptions:** exactly the PD(1) factorial density (derived directly in 919c549), the strict BV factorial benchmark on total exponent <h, the selected harmonic envelope, and the prefix count upper caps being tested. Reopened the primary [Bharadwaj–Rodgers arXiv:2402.11884v4](https://arxiv.org/html/2402.11884v4), §1.1, Lemma 8 Eq. (6) (restricted-support convergence for a well-distributed sequence), Eq. (7) (PD factorial density), rescaled by w. No fixed-sequence convergence theorem assumed for moving N. The main result here is an explicit abstract probability law, hence needs no extra analytic distribution input.
- **Dependencies:** dd38ea1e8d25982f8500395be7e281e9f88d505a (same F27 and new lower cut), 14871eed2a6be6a05ae6f60db4c1101e9df8f8da (single-path marginal obstruction), 919c5493060d11137aaa5b6a784070420e7f9a5d (PD factorial proof), 393a9acd3f2e2e0dd6b931f3246f96a2e1f9f441 / ed1bb88 (scalar product-level Selberg prefix count), 4dfb51e5 (selected weighted deficit measure). Not a reuse of the F27=0 reference.

## Statement

Fix K=5/3, h=1/2, a=379/1500, b=223/600, g=1000000/138159, and the exact previous critical selected W density g dw on [a,b]. Write S mass A=1000/1161, complement mass c=161/1161. Normalize the selected factorial deficit exactly as in dd38ea1:

    Delta_k(U) = (K-h) integral_U prod dx_i/x_i
                 - E[1_S (K-W) sum_ordered_distinct_tuples 1_U].
    e=.0001, u=.126, t=.252; U_k={e<=x_i<=u, sum_i x_i<=t}.
    F27 = sum_{k=1}^{27} Delta_k(U_k)/k!.

There exists a genuine complete partition law for the selected low marks with W density g, supporting every part in (0,W], such that ALL of the following hold simultaneously:

1. Their selected joint law is dominated by the abstract harmonic shape envelope H(w) dw times PD(w), H(w)=2/(h-w). In particular every marked harmonic factorial upper envelope derived solely from this one dominates it.
2. Every strict BV factorial unweighted selected measure is <= the global product measure, and every weighted selected measure in Delta_k has nonnegative deficit, pointwise all orders.
3. All scalar selected count caps for tuples conditioned on W<=y from the product-level Selberg denominator of 393a9ac (any fixed selection exponent budget L<=(h-s)/2 on the interval of forbidden marks (y-s,L]) hold; in particular the older gap count bound.
4. The selected size-biased stopped trajectory is dominated by the exact global Poisson trajectory law from 14871eed; its positive difference supplies a complementary TRAJECTORY measure of mass c. Unlike that previous countermodel, the complement has real early-stop mass, and the selected shape is an actual row partition, not assigned independently by path.

Despite these, the identical deficit satisfies

    Delta_1(U_1) >= 385300573/26408106000 > .01459;
    F27 > .1739.

Thus one cannot upper-bound F27 by .0010569 from those selected-side and single-path constraints, even with an entire common selected partition and all factorial orders. It satisfies the latest F27 lower cut with ample room rather than resurrecting the refuted F27=0 profile.

## Proof or derivation

### 1. Exact bounded tilt on true partitions

Let nu_w be the PD(1) multiset of parts of total mass w from the stick construction in 919c549, whose ordered distinct factorial density is 1_{sum x_i<w}/prod x_i. Let theta=33/125=.264, delta=1/10. Since b<2theta, the random variable L_theta=number of parts >theta is 0 or 1 for every partition. By its first factorial density,

    p(w)=E_nu_w L_theta=log_+(w/theta).

For each w, define the normalized measure d nu'_w = [1+delta(L_theta-p(w))] d nu_w. The multiplier is positive, between 1-delta and 1+delta, and integrates to one. Therefore this is a genuine law on complete partitions, with the same total w, positive parts, a.s. no numerical ties (absolute continuity). The selected subprobability is mu_S=g(w)dw nu'_w. Its mass and high budget are the exact critical ones:

    integral_a^b g dw = A; integral_a^b g(K-w)dw = K-h.

The joint density relative to dw nu_w is <=(1+delta)g < H(a) <= H(w); the strict rational margin at a is 911000/7322427. This comparison even works for every nonnegative test on the entire PD(w) residual shape IF the asserted harmonic upper input controls that test. It does not assert a new arithmetic full-shape theorem.

### 2. Factorial measures at all orders; marked and weighted positivity

Fix an ordered distinct tuple x=(x_1,...,x_k), sum s<w. Insert L_theta in its factorial density. If any tuple member exceeds theta, L_theta is identically one. Otherwise L_theta counts an additional distinct marked part >theta: by order k+1 its joint density, divided by the original k-tuple density, is

    integral_theta^(w-s) dy/y = log_+((w-s)/theta),

interpreted as zero if w-s<=theta. This proof only uses the explicit PD factorial law of the abstract model and the fact that the event has at most one such mark. Thus the tilted factorial density relative to the untilted one is exactly

    B(w,x)=1+delta(q(w,x)-p(w)),
    q=1 if some x_i>theta, and q=log_+((w-s)/theta) otherwise.

The s=w boundary has zero factorial measure. In particular B<=1 if every mark is <=theta, and always B<=1+delta. The unweighted selected factorial measure on any tuple x (after integrating w) is <=(1+delta)A/prod x_i, strictly less than 1/prod x_i. All orders obey this, so unweighted complement factorial differences are positive too.

For the weighted selected factorial measure, if no mark exceeds theta, integrate B<=1 against g(K-w)dw from max(a,s) to b: the integral is <=K-h. If some mark exceeds theta, then s>theta and the integral is bounded by (1+delta) integral_theta^b g(K-w)dw. This lies strictly below K-h, by the exact rational margin 15233/1462860 > .0104. Thus every Delta_k(U)>=0 on arbitrary compact positive-coordinate tests inside the BV simplex. This is not only positivity for our chosen U_k.

### 3. Exact scalar prefix count inequalities, including optimized denominator

For tuple total s<h, selected prefix W<=y<=b has relative density (w-integrated) at most

    M(s,y)=(1+delta) g (y-max(a,s))_+.

If y<=s the measure is zero, as needed. If y>s, put A'=y-s. For the positive-exponent scalar Selberg denominator of 393a9ac supported on the forbidden interval I=(A',L], L<=(h-s)/2, its positive factorial integral expansion gives

    Z(L,I) <= exp(integral_I dx/x) = max(1,L/A').

Indeed every positive simplex restriction in that expansion can simply be dropped for this UPPER bound on Z. Hence its actual reciprocal count cap is >= min(1,2(y-s)/(h-s)). The tilted law satisfies even this smaller bound: M<1 as above. For s>=a, use (1+delta)g<2/(h-a)<=2/(h-s). For s<a<y, the ratio (h-s)/(y-s) increases with s and is bounded by (h-a)/(y-a); thus M(s,y)(h-s)/(2(y-s))<1. If y<=a the measure is zero. This verifies the full scalar optimized prefix count family for this forbidden interval without assuming any numerical grid optimality. It also verifies the older scalar bound 1/(1+log_+((h-s)/(2(y-s)))) (which is >=min(1,2(y-s)/(h-s))).

This calculation does NOT extend automatically to threshold-adapted joint tiny-log covariance/PSD bounds for larger insertion budgets. For a nonnegative factorial polynomial test (including a square with signed coefficients) where all resulting distinct insertion products together with the prefix tuple have total exponent <=a, there is however a simple unthresholded moment domination: under every nu_w with w>=a, the untilted factorial main terms in this restricted test are exact products; the actual nonnegative polynomial is multiplied by <=1+delta, so its integrated selected mass is <=(1+delta)A times that same formal unconditional BV norm. This covers strictly smaller insertion budgets than the full jointly optimized matrices.

### 4. Single-path complement is positive, with genuine positive early-stop density

As in 14871eed, sample distinct marks in size-biased order, stopping before the virtual mark K-W or an addition crossing h. For a selected tuple all prefixes have s<=w<=b<h, so it stops after that prefix precisely by drawing K-w. The selected stopped path density is obtained by multiplying its weighted factorial density by prod x_i/(K-s_{i-1}) and 1/(K-s). This last multiplier is nonnegative and independent of w. The global stopped path density uses the exact same multiplier with (K-h)/prod x_i. Section 2 therefore proves dominance of the selected entire trajectory measure, for EVERY prefix length, not just an interval event. At the empty path the masses are equal by the exact high budget. Their positive difference defines the complementary trajectory measure of mass c. The proof in §5 below gives actual positive Delta_1 on x in [e,u]; its stopped path difference is at least e Delta_1(U1)/K^2 > 5e-7, with terminal s=x<=u<a. Thus the earlier path-coherence lower bound on early-stop probability does NOT reject this altered selected law.

### 5. Quantitative F27 obstruction (exact rational bound)

All tuples in U_k contain no theta-mark and have s<=t<a. The untilted weighted integral over w is exactly K-h; there is no truncation in w. By §2,

    Delta_k(U_k)=delta integral_a^b g(K-w)
        integral_U_k [p(w)-log_+((w-s)/theta)] prod dx_i/x_i dw.

The inner integrand is nonnegative. For k=1 restrict w to [theta+e,b] and x to [e,w-theta]. Since b-theta<u, this is inside U1. There p(w)-p(w-x)=-log(1-x/w)>=x/w>=x/b. On this triangle the exact lower bound is

    Delta_1(U1) >= delta*g*(K-b)*(b-theta-e)^2/(2b)
                 = 385300573/26408106000.

For a larger bound on the SAME F27 fix w0=.33. In each U_k restrict all x_i to [e,m_k], m_k=(w0-theta)/k, and w in [w0,b]. For 1<=k<=27 we have e<m_k<=u and s<=w0-theta<t; also w-s>=theta. Thus p(w)-p(w-s)=-log(1-s/w)>=s/b. By product integration,

    Delta_k(U_k)/k! >= R (m_k-e) log(m_k/e)^(k-1)/(k-1)!,
    R=delta*g*(K-b)*(b-w0)/b.

To certify the sum use log of positive rationals by powers-of-two range reduction followed by the 18-term lower atanh series (all terms positive). The attached standard-library verifier checks the rational lower bound >.1739 >164*.0010569, the exact F1 bound and weighted cap margins, and runs 5000 exact rational prefix tests. No quadrature or solver status. Lean/lake unavailable.

## First unsupported estimate / gaps

The complementary path and factorial differences are not supplied by a COMMON complementary partition law of total log K. In particular the BT domination on C and cross-row moment realizability, larger-budget signed quadratic/PSD cones, the exact geometric congruence information, and all actual high-pair analytic bounds are not asserted satisfied by this countermodel. The proof is a precise failure of an upper-bound approach on the explicitly specified relaxation, not a claim that the joint critical law survives all constraints. The independent local I cap of 5f0482e already rules out this old isolated saturation scenario under its proved analytic input; the present result addresses the flexibility of the deficit observable, not any contradiction of that cap. No closure of Omega, Wall II or Goldbach.

## Quantitative gain (or quantified obstruction)

The old selected path reference had zero F27 and was correctly rejected by dd38ea1. Here the selected side consists of genuine complete shapes, satisfies the all-order marked, weighted and single-path positivity tests plus optimized scalar prefix count tests, and clears F27>.0010569 by a factor >164 in the opposite direction. Therefore the desired upper bound cannot be extracted from those interfaces even if the earlier very small lower cut is sharpened modestly. Unlike a stored finite LP witness, this construction is valid simultaneously at every fixed factorial order with strict positive-coordinate support. Its constants are exact, and the complementary trajectory early-stop probability also exceeds the path-coherence target by many orders.

## Next action

Target a necessary inequality which cannot be satisfied by freely reallocating the positive complementary path differences: a common C partition constraint coupling multiple independently randomized paths, or a bridge between the F27 affine functional and the larger-budget matrix moment constraints plus the high-pair geometry. Do not seek an upper bound from the listed selected-only interfaces / scalar prefix tests alone. A new global argument must work with the complementary bands, not only the earlier I saturation profile. The arithmetic objective V_(16,rest)^+ <= .296 remains unproved. No external paid calls, workflow reruns, or main changes.

# Wall II — arbitrary one-large-mark densities and a quantitative residual-shape debit

- **Author (lane):** ChatGPT joint deficits and arithmetic combinatorics specialist for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; source branch b381de83e33b84e480ff6ea8cae619c1a51b56d6.
- **Task ID:** issue #1 / PR #121 / joint deficits at critical profile.
- **Status:** proved limiting-interface signed-moment obstruction, extending the single constant-threshold, constant-coefficient family to arbitrary conditional densities of a sufficiently large mark; also a quantitative necessary residual-shape dependence for *all* cap-capped selected densities at this fixed marginal. Not a proof of arithmetic closure.
- **Assumptions:** strict unweighted BV factorial identities of orders 1 and 2 on positive exponent tuples of sum < h=1/2. Selected low partition W-law g dw on [a,b] with normalized conditional density relative to PD(w) capped by H(w)/g. The source for the PD factorial identity is Bharadwaj–Rodgers, *Large prime factors of well-distributed sequences*, arXiv:2402.11884v4, Lemma 8 and Eq. (7), primary source [lines 197–214](https://arxiv.org/html/2402.11884v4#S1.SS3), reopened this cycle. Eq. (7) is the probability-process identity for PD(1), with rescaling by w giving PD(w). Lemma 8 requires a sigma-well-distributed arithmetic sequence and compact support strictly inside the simplex; no fixed-sequence-to-moving-N convergence theorem is imported here.
- **Dependencies:** 919c5493060d11137aaa5b6a784070420e7f9a5d (PD factorial identity); 9110b2532b2a03907f58daf630a2c4a40ec434c9 (explicit tilt), b381de8 (single constant-threshold and constant-coefficient witness), eba759e and 3896783 (signed and integer obstruction for fixed theta). Read preceding path-coherence and range-deficit notes. This is independent of Ω and the paid lanes.

## Statement

Set K=5/3, h=1/2, a=379/1500, b=223/600, g=1000000/138159, c=161/1161, H(w)=2/(h-w), alpha(w)=H(w)/g, and theta=29/100. Since b<2theta, each PD(w) partition has at most one mark y>theta; set Y=y if such a mark exists, and Y=0 otherwise.

Consider any subprobability selected law S of low partitions having marginal g dw and conditional probability density T_w(Y) relative to PD(w), jointly measurable, satisfying 0<=T_w<=alpha(w) almost everywhere. The normalization is per w, not an average normalization. There is **no single complementary partition law C** with mass c such that S+C fulfills both strict BV factorial identities. This allows arbitrary (including nonlinear) dependence on the mark value Y and arbitrary w-dependence. In particular, all admissible w-dependent one-threshold tilts with threshold >=.29 and any cap-respecting mixture of them are excluded.

Moreover, allow an arbitrary density U_w(P) relative to PD(w), normalized and capped by alpha(w), where P is the full low partition. Define its conditional average M_w(Y)=E_PD(w)[U_w(P)|Y]. If the selected law with density U admits a common complementary law, then its distance from the conditional-average law must satisfy

    integral_a^b g dw integral_PD(w) (M_w - U_w)_+ > 1/2500.             (1)

Because both measures have the same total mass, the left side is also the usual total variation distance (half the L1 norm) of the two selected subprobabilities. Thus even full shape densities satisfying all other relaxed constraints cannot be arbitrarily close to a law decided only by the presence/value of a mark above .29. The bound is in the *total row* scale (not conditional selected probability).

## Proof or derivation

Use the same fixed step function f as b381de8 on 24 equal subintervals of [.02,.2499], coefficients in hundredths

    -7,-12,-18,-24,-30,-36,-41,-46,-49,-52,-53,-53,
    -49,-43,-35,-24,-11,3,18,34,51,68,85,100.

Let X=sum over mark occurrences f(x); t=53/100 and F=(X+t)^2. The first and second factorial integrals determine q(v)=E_PD(v) F directly:

    q(v)=t²+ integral_{x<=v} (f(x)²+2t f(x)) dx/x
             + integral_{x+y<=v} f(x)f(y) dxdy/(xy).

All support is strictly away from zero; endpoint atoms have mass zero by the factorial identity. The same expansion determines the **global** expectation of F, since every pair of supported marks has sum <=.4998<h. No estimate outside the strict BV simplex is involved in the global square.

### 1. Solve the conditional extremal problem exactly

For w<=theta, T_w(Y)=1 almost surely. For theta<w<=b, the PD law of Y has density dy/y on (theta,w), because there is at most one such mark, and an atom of mass 1-p(w) at 0, where p(v)=log_+(v/theta) (zero for v<=theta).

The expectation of F on the event Y in dy, y>theta, is q(w-y)dy/y. To see this without assuming independence, insert an additional distinguished occurrence y into the PD first, second, and third factorial densities. Since f(y)=0, the remaining constant, single, and pair terms are exactly those in the displayed q(w-y). The conditional absent-mark expectation is therefore

    q_abs(w) = [q(w)-integral_theta^w q(w-y)dy/y]/[1-p(w)].

On residual mass v<=b-theta=49/600, all nonzero f(x) are nonpositive and |f(x)|<=6x (verified per bin by the exact endpoint inequalities). Hence -6v<=X<=0 and 6v<2t, so 0<=F<=t², giving q(v)<=t². Independently, the rigorous certificate below gives q(w)-t²>.0528 for every theta<=w<=b. Consequently q_abs(w)>t²>=q(w-y) for every large mark y.

For any normalized T_w, subtract the absent atom via normalization. Its selected expectation of F at w equals

    q_abs(w) + integral_theta^w T_w(y)[q(w-y)-q_abs(w)] dy/y.

The integrand coefficient is nonpositive. Its smallest possible value thus occurs when T_w(y)=alpha(w) for every y>theta. This is attainable: alpha(w)*p(w)<1 (indeed alpha<=2.2 and p<=.3), and alpha>=1; T_w(0)=[1-alpha*p]/(1-p) lies in [0,alpha]. The minimizer is exactly a normalized tilt

    1+delta(w)(1_(Y>theta)-p(w)),
    delta(w)=(alpha(w)-1)/(1-p(w)).

Here delta is not a fixed constant. Note that all measurable densities of Y, not merely tilts, obey this extremal inequality. Minimization at each w is legitimate since the displayed extremizer is measurable and saturates the cap only where it is defined.

### 2. Compute the worst complementary square

For a test tuple sum s, the selected factorial density of the minimizing law, relative to prod dx_i/x_i, is

    g integral_{max(a,s)}^b [1+delta(w)(p(w-s)-p(w))] dw

with delta=0 below theta, integral zero if s>b. This follows from the same distinguished-mark insertion, with test tuple members all <=.2499<theta. Subtraction from strict BV gives r_0(s)+r_D(s), where

    r_0(s)=1-g[b-max(a,min(s,b))],
    r_D(s)=g integral_theta^b 1_(s<=w) delta(w)[p(w)-p(w-s)] dw.

For any common C, its nonnegative square expectation cannot exceed the residual of this minimizer:

    E_C F <= c t² + integral (f²+2tf)(x) (r_0+r_D)(x) dx/x
                    + double integral f(x)f(y)(r_0+r_D)(x+y) dxdy/(xy).
                                                                  (2)

The certified uniform upper bound on (2) is <-3/2500=-.0012 (computed rational upper -0.00128945499238...). This contradicts nonnegativity.

### 3. Exact fixed-point continuum certificate

Companion verifier uses arbitrary precision Fraction for scalar bounds and integer arrays (with explicit 64-bit sum bounds) for quadrature. No floating point is used to certify inequalities; decimal printing is diagnostic only.

Split each f-bin into 200 equal cells, total n=4800, mesh e=(.2499-.02)/4800; coordinate denominator D=96000000. Single weights (f²+2tf)log(cell_end/cell_start) and pair convolution weights based on f log(cell_end/cell_start) are floored at integer scale B=10^9, first using five positive atanh terms; log tail <1/B². The total signed single-weight error <=eps1=2n/B. The pair convolution total L1 error <=eps2=eps1*(2*sum_abs_rounded_f_weights+eps1)+(2n-1)/B. This is obtained by expanding the convolution difference, then paying one floor unit per output. Write W1,WV for the resulting upper bounds of integral |f²+2tf| dx/x and integral |f| dx/x. They satisfy W1<3, WV<2. Absolute sums of rounded weights bound every convolution and inner product before evaluation.

For theta<=w<=b, all single terms of q(w)-t² are included. The pair sum with true cell coordinates replaced by centers can disagree only in |x+y-w|<=e; its absolute integral is <=2e WV/.02 because |f(y)|/y<=1/.02 and the interval in y has length <=2e. Taking the minimum of every possible cumulative convolution sum for s in [theta,b] and subtracting eps1+eps2+2e WV/.02 yields the rational lower bound >.0528 (printed .05281994504). This covers **all real w**, not just sampled w.

For the correction kernel use m=1960 w-cells of width 1/24000 on [theta,b]. Set pmax=(b-theta)/theta<.3, amax=2/(g(h-b))<2.2 and ader=2/(g(h-b)^2). Then

    Dmax=(amax-1)/(1-pmax)<2,
    Dder=ader/(1-pmax)+(amax-1)/(theta*(1-pmax)^2)<34,
    Dmax*pmax<.5,
    Lw=Dder*pmax+Dmax/theta<20.

These bound delta, its derivative, max integrand, and integrand's Lipschitz constant in w within w>=s, respectively. The derivative of p(w)-p(w-s) has magnitude <=1/theta, including across clipping by continuity. The kernel r_D is Lipschitz in s with constant Ls=g[(b-theta)Dmax/theta+1/2], including the moving indicator endpoint. On the w-quadrature pay Lw times half a cell in every integral, plus .5 times one cell for the possibly crossed indicator. Both r_D and r_0 have magnitude <1 (the former <=g(b-theta)/2).

For p(v) clip v>=theta then evaluate z=(v-theta)/(v+theta) scaled at B and use eight positive atanh terms. As in source b381de8, z<=.2, the scaled power recurrence errors remain <2 (scaled z² error <1.4), and summed log error <50/B including atanh tail. Scaling alpha(w) by integer division gives error <1/B; the delta computation has error <150/B by the derivative bounds for (alpha-1)/(1-p) on the rectangle alpha<=2.2,p<=pmax (or by direct denominator subtraction). Thus delta*(p(w)-p(w-s)) differs from its integer approximation by <500/B, including all product floors. Integer overflows are excluded by B² bounds or absolute-sum range checks. Final kernel scaling introduces <1/B. The total r_D kernel error from w-quadrature and fixed point is consequently at most

    err_w = g[(b-theta)Lw/(2*24000)+1/(2*24000)
                      +(b-theta)500/B]+1/B.

In x/y quadrature pay Ls e(W1/2+WV²), then err_w(W1+WV²)+eps1+eps2. For r_0 use Lipschitz g and floor error <10/B, with the same weight bounds. The rational numerical outputs (display rounded) are

    base square                  -0.01204383084357
    correction                    0.00965451158730
    error base                    0.00035164147517
    error correction              0.00074822278872
    final upper                  -0.00128945499238 < -3/2500.

All uniform inequalities and final strict rational comparison checked in the companion script. Lean/lake unavailable in this session.

### 4. General residual-shape debit

For any normalized cap-capped density U_w(P), its conditional average M_w(Y) again has the same normalization, cap, and fixed marginal, since conditional expectation preserves these linear constraints. Let S_M and S_U denote their selected measures. If S_U had a common C, then E_{S_U}F<=E_global F. The preceding uniform bound gives E_{S_M}F>E_global F+.0012. Hence E_{S_M-S_U}F>.0012.

On every selected partition X>=-6b (all 24 bins satisfy |f(x)|<=6x). Also X<=1: one positive mark contributes <=1; with two positive marks each is in the first positive bin (they must both be >=u=43883/240000 and <=b-u=45317/240000<7697/40000, the next bin boundary), and three positive marks exceed b. Every positive mark outside the f-support contributes zero. Thus F<=max((6b-t)²,(1+t)²)=2.89<3. As the positive part of S_M-S_U integrates to their TV distance, 3 TV >= E_{S_M-S_U}F>.0012. This proves (1) with strict constant 1/2500.

## First unsupported estimate / gaps

For theta between .25 and .29, the same witness is not uniformly negative if arbitrary T_w(y) is allowed. As an exploratory midpoint calculation only (not a certified countermodel), at theta=.25 the optimized square upper becomes about +.022438, so one must not extrapolate this certificate below .29. General density U can differ from its conditional average by the required total variation, and the proof does not yet establish an opposing arithmetic upper bound on that distance. The fixed marginal g remains a specific critical-profile hypothesis, not all possible W marginals. Neither Wall II V_(16,rest)^+<=.296, Ω, nor Goldbach is established.

## Quantitative gain (or quantified obstruction)

The preceding constant-coefficient one-threshold exclusion is strengthened to arbitrary measurable functions of the unique mark >.29 and w, with per-w normalization and cap. It remains impossible even if the whole nonlinear mark-value family is used. More broadly, every admissible full shape law at this fixed marginal must spend >0.0004 total-row TV on residual shape dependence beyond the coarse observable Y. This is an explicit joint necessary constraint, not a finite profile or unverified model agreement.

## Next action

Seek a stronger global PSD dual for lower thresholds or arbitrary shape dependence, or an arithmetic constraint on conditional TV of residual shape; do not claim that partial information on the first moments implies such a TV upper bound. The other coordinated lane is investigating theta=.25 with a new minimax PSD witness. No paid model API calls, no reruns, no main or workflow changes.

## Addendum — localize the necessary debit to the no-large-mark event

The same certificate proves a stronger structural statement (new observation after source commit 9624e95bfa31e4470fc3210604d2c61e609fc1d8; no new numerical estimate). The condition T_w(Y) used above can be relaxed to **arbitrary dependence on the whole partition whenever Y>theta**, imposing only that the conditional density is constant on Y=0 for each w. Indeed, if U is any such density, its expectation on the absent fiber equals U(0)*(1-p)*q_abs. Normalization eliminates U(0) and gives

    E_{U PD(w)}F = q_abs(w) + integral_{Y>theta} U(P)[F(P)-q_abs(w)] dPD(w).

The pointwise coefficient here is nonpositive: for every partition with Y>theta, the remaining mass is <=b-theta, thus F(P)<=t²<q_abs(w) by the same deterministic bound and certificate. Therefore minimization still sets U(P)=alpha(w) on the **whole** Y>theta event. Normalization and the cap on the absent event are feasible as already checked. For w<=theta the absent fiber is the entire partition space and the restricted density must be 1. The minimizing law and the certified upper residual square (2) are unchanged.

Now take an unrestricted measurable, normalized, cap-capped full density U_w(P) that admits a common C. Define the partial coarsening

    M*_w(P) = U_w(P) when Y>theta,
              E_PD(w)[U_w(P)|Y=0] when Y=0.

The absent event has probability >=.7 by p<.3, so the conditional average is well-defined. The density M* preserves the entire law on Y>theta and respects cap and normalization. It is in the stronger excluded class, hence E_{S_M*-S_U}F>.0012. Since the signed density difference is supported only on Y=0 and F<3 on S, every common-law completion must satisfy the **localized** inequality

    integral_a^b g dw integral_{Y=0} (M*_w(P)-U_w(P))_+ dPD(w) > 1/2500.

In other words, the requisite nontrivial shape bias must already occur among rows with all low marks <=.29, even if one allows unrestricted residual-shape bias on the complement. This is stricter than (1). It is still a necessary condition at the fixed marginal, not an arithmetic bound on the actual shifted-prime density or closure of Wall II. The first missing estimate is an opposing uniform arithmetic control of this localized bias (or a stronger dual valid without such control). The existing exact verifier covers every numerical constant in this addendum unchanged.

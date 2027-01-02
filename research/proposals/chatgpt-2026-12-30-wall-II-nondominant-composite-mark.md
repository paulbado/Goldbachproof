# Wall II: non-dominant canonical prefixes, an exact residual smooth measure and a BV count debit

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / transfer; independent of the paid specialist lanes).
- **Date:** 2026-12-30 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** 64eea156f0d529452ff4d6e5d2aec660850b8d3f (PR #121).
- **Task ID:** issue #1 / Wall II / complementary cofactor bands / joint deficits.
- **Status:** proposal; unconditional uniform asymptotic inequality using named classical inputs and the inherited switched upper bound. Independent review pending; not a closure of Wall II, Lemma Omega or Goldbach.
- **Assumptions and references:** classical prime-count Bombieri--Vinogradov (J.-H. Evertse, [MasterMath Analytic Number Theory, Chapter 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf), checked: main term Li(P)/phi(d), maximal reduced-residue error, d up to sqrt(P)/(log P)^B), PNT, reciprocal-prime/log-weighted Mertens, and the proved harmonic normalization and switched square in the dependencies. No RH, EH, model independence, level beyond BV, or average over N.
- **Dependencies:** [a655750](https://github.com/paulbado/Goldbachproof/commit/a655750f3c81482269907d437f0ff8c569424bef) (dominant canonical composite marks); [ed1bb88](https://github.com/paulbado/Goldbachproof/commit/ed1bb88469aef1c33850a5b66f82f90424321e68) (conditional forbidden gap square), [539a996](https://github.com/paulbado/Goldbachproof/commit/539a996edb3cd3de2717603711068b054a83b265) (log-factor debit), [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform singular harmonic normalization). Claude #154 head abb1df48b9654af53c0a3828872fd07f86dde005, Addenda 13--16; no new independent audit of these recent composite-mark results visible.

## Statement and genuinely new ingredient

P prime, N even, L=log P, K=log_P N in [5/3,42/25], m=pi(P)-1. An I-pair of a row ell (odd prime <=P) consists of distinct primes sqrt(P)<q<r<=P, qr divides n=N-ell, s=log_P(qr) in I=[1.295,1.414]. Set v=n/(qr), w=log_P(v), a=K-1.414, b=K-1.295, c=5/24 and epsilon=1/50. Since 1.295+.5>1.68, a row has at most one I-pair. A cofactor is called smooth here if every prime divisor of v is <=P^c. The old switched upper coefficient on this class was

    S0(K) = integral_a^b 2(K-w)/(1/2-w) (1-log(w/c)) dw.

The preceding dominant-mark argument only used a cofactor v=p1*p2*e with e<p2, where p1>p2>=P^epsilon, p1<=P^c, and d=p1*p2>P^c. Here we permit **p2<=e<=p2^2** as well, provided all prime divisors of e are <=p2. The key is that the old conditional forbidden gap remains absent even though e may exceed p2. We compute the harmonic measure of the extended class exactly, and apply the same BV budget to the entire extended class, not twice to nested classes.

The new uniform improved upper coefficient for weighted actual pairs on the entire smooth class will be specified by the certified gain below. All asymptotic errors are uniform for the full K interval as P tends to infinity. No finite P0 is supplied.

## Proof

### 1. Canonical selection and residual harmonic density

Write t_i=log_P(p_i), t=t1+t2, and retain sorted tuples

    c>=t1>t2>=epsilon, t>c, t<=b.

The extended class is v=d*e, with e<=p2^2 and P^+(e)<=p2 (P^+(1)=1). Its prefix p1,p2 is uniquely determined: they are the two largest prime factors counted with multiplicity. The residual can contain p2, but not p1, so the first prime strictly below p1 is p2 and there is no ambiguity. The first crossing of c is at the second factor. In particular the class has no double counting even with p2 repeated in e. Its dominant subclass e<p2 is nested, not disjoint. Put

    x=max(a,t), B0=min(b,t+t2), B=min(b,t+2*t2).

The moving boundary w=K-s+O(P/N/L) is negligible under the continuous harmonic majorant.

Let mu_N(v) denote the normalized singular weight from 546c4e6: for (v,N)=1, mu_N(v)=S(N)/v times the product of (p-1)/(p-2) over odd prime divisors p of v, and zero otherwise. Its cumulative sum to Y>=1 is log Y+O((1+log L)^3), uniformly in N in this band. For any allowable tuple coprime to N, uniformly in e coprime to N,

    mu_N(d*e) = mu_N(e)/d * (1+O(P^-epsilon)).

This holds even if p2|e: a local factor (p2-1)/(p2-2) is then already present, and each local factor newly introduced by d is 1+O(P^-epsilon). On e<=p2^2 there is at most one prime j>p2 dividing e, since the product of two such primes, or the square of one, exceeds p2^2. Hence the indicator of the required smoothness is exactly

    1_(P^+(e)<=p2) = 1 - sum_(p2<j<=p2^2, j prime) 1_(j|e).

The j|e term has e=j*h with h<j. For fixed u in [0,2*t2], sum the identity over e<=P^u with weight mu_N(e)/L. The unsifted term is u+o(1), uniformly. For the subtracted sum, use the normalized cumulative harmonic formula on h<=P^u/j, the multiplicative comparison 1/j*(1+O(P^-epsilon)), and reciprocal Mertens. Omitting j|N costs O(L P^-epsilon). The total normalized error is o(1), since sum_(p2<j<=p2^2) 1/j is bounded uniformly and t2>=epsilon. The leading cumulative is

    u - integral_(t2)^u (u-z) dz/z          (u>t2),
    u                                      (u<=t2).

Its derivative on this range is rho(u/t2), where rho(z)=1 for 0<=z<=1 and rho(z)=1-log z for 1<=z<=2. Both pieces agree continuously at 1, and rho(2)>0. This is an exact first Dickman band calculation with only one excluded large divisor, not an independence heuristic.

Summing over sorted tuples by reciprocal Mertens gives the limiting harmonic measure

    1_(x<=w<=B) rho((w-t)/t2) dw dt1 dt2/(t1*t2).

To justify moving cuts, first bracket fixed rectangles in w,t1,t2; the cumulative formula above is uniform, and the leading continuous density makes all surfaces defining these cuts null. Compactness (coordinates >=epsilon) gives uniformity upon taking any sequence K converging in its compact interval. Coprimality with N causes no problem: the removed large mark primes have reciprocal mass O(L P^-epsilon). No repeated-prime correction or factor 2 from sorting is needed.

As in the inherited switch, the actual normalized joint count is dominated by this harmonic measure multiplied by 2/(.5-w), even after restricting to an arbitrary subset of cofactors: the summed absolute progression errors in the switch were bounded over arbitrary subsets. In particular it also bounds the complement of our extended class. On the dominant band [x,B0], rho=1, recovering the old measure.

### 2. The old conditional deficit survives the expanded class

On a selected row with mark d, any prime j<=sqrt(P) not dividing dN and dividing n must divide e, because the other primes q,r exceed sqrt(P). Therefore it cannot be >p2. Also if d*j>P^b, it cannot divide v, since v<=P^b exactly. Thus all members of the gap

    P^alpha<j<=P^beta/L^C, j prime, j not dividing dN,
    alpha=min(b-t,t2), beta=(.5-t)/2

are forbidden on the expanded class. In particular alpha is NOT min(b-t,2*t2). This is the benefit of smoothness, rather than just the residual magnitude. The dominant class and the expanded class have identical conditional gap thresholds.

For completeness, the square from a655750 is formed on all remaining prime labels with d|n (remove ell|N, an O(L/m) row-mass cost). Let A_j=1/(j-1), G_d=1+sum_gap A_j/(1-A_j), lambda_j=1/((1-A_j)G_d). For every selected row with d|n,

    1 <= (1-sum_gap lambda_j 1_(j|n))^2,

with equality for these rows. On other rows the square is nonnegative. Summing over moduli d,d*j,d*j*j' gives the main count 1/(phi(d)G_d) after dividing by m, by the exact quadratic expansion using phi multiplicativity. The moduli are at most P^.5/L^C, are coprime to N, and have at most four prime factors. Each modulus has at most a fixed number of presentations (choose two mark factors and order the remaining at most two). Coefficients are bounded. BV therefore gives total error o(1) after summing over d in any fixed rectangle. In a compact range alpha>0, reciprocal Mertens gives the conditional count bound per reciprocal-prime tuple

    F_K=1/(1+log_+(beta/alpha)).

For alpha approaching 0 use an arbitrarily small boundary strip t near b and the harmonic upper bound; its total mass tends to zero. The log-factor debit is identical to the previous note: for all rows d|n sum distinct j not dividing dN up to sqrt(P)/(d L^C), which costs .5-t+o(1) conditionally. The disjoint primes of d, q,r and this sum have total log exponent <=K, even when e has repeated p2. Summing the resulting inequality through BV moduli d,d*j gives weighted upper coefficient K-.5 per reciprocal-prime tuple for the entire expanded class.

### 3. Optimization, taking the better of two bounds without double counting

Weak subsequential limits are absolutely continuous by the harmonic enclosure. The preceding rectangle inequalities imply for almost every mark tuple a conditional density g on [x,B] with

    0<=g(w)<=2 rho((w-t)/t2)/(.5-w),
    integral g <= F_K,
    integral (K-w)g <= K-.5.

Since rho<=1, the larger envelope 2/(.5-w) gives a safe simple bathtub upper bound D(B):

    A(B)=2 log((.5-x)/(.5-B)), u(B)=min(A(B),F_K),
    D(B)=min(K-.5,(K-.5)u(B)+2(.5-x)(1-exp(-u(B)/2))).

Put D=0 on an empty band. The bathtub follows by filling the higher weights K-w first, integrating the larger envelope from x to .5-(.5-x)exp(-u/2). It need not be sharp for the new rho. The old leading switched coefficient for this same extended class is H=H0+H1 with

    H0=(K-.5) A(B0)+2(B0-x)      if x<B0, else 0,
    H1=integral_(max(x,B0))^B 2(K-w)/(.5-w) * (1-log((w-t)/t2)) dw,

where an empty integral is zero. For the dominant class, use the conditional bound D(B0) and leave the extra band at its old coefficient H1. Alternatively use D(B) for the entire extended class. For each mark tuple the improvement over H is therefore AT LEAST

    max(0, H0-D(B0), H0+H1-D(B)).                     (*)

It would be invalid to add the two reductions because the count and log budgets apply to nested classes. The maximum in (*) is legitimate because both alternatives bound the same weighted total.

Integrate (*) against dt1 dt2/(t1*t2) over the canonical domain. Denote the gain lower bound by G(K). Replace only the extended class's upper coefficient, leaving the complement's prior upper square untouched. Then the actual weighted smooth I-pairs satisfy

    (1/m) sum_(I-pairs with smooth v) s <= S0(K)-G(K)+o(1).

The uniform quantifier follows by the compactness argument in section 1: along any sequence of parameters K has a convergent subsequence; the limiting measure satisfies the same inequalities at its limit K, the continuous old coefficient, and a uniform constant lower bound on G. All exclusions, including ell|N and prime 2, are negligible. No almost-everywhere-in-N assumption is used.

### 4. Rational enclosures

The companion uses mark cells of side at most .001, dropping cells not entirely sorted, not wholly t>c, not wholly t<b or without a common expanded w-band for all K in the specified height range. The omitted integrand is nonnegative. Use monotonic bounds to obtain lower H0 and upper D(B0),D(B) as in a655750. To lower H1, restrict to the common sub-band [max(x_upper,B0_upper),B_lower]; split into four equal panels. On each panel [l,h] use the factor 2(K_min-l)/(.5-l), which is a lower bound since K>.5, and replace rho by 1-log((w-t_min)/t2_min). This function is convex in w and lies in its domain [1,2] in the argument of log on the common band. Its mean is bounded below by its value at the midpoint (Jensen). Evaluate the latter using the upper rational log enclosure. Sum the contributions, apply the maximum in (*), multiply by the lower cell mass area/(t1_max*t2_max), and round outward to 10^-12. The elementary log enclosure uses the 14-term positive atanh series with explicit geometric remainder after powers-of-two reduction. The exponential uses the 14-term alternating lower sum on [0,1/2]. Thus no floating-point quadrature supplies the certified inequality.

S0 is convex in K: in the s-coordinate the relevant function f(w)=(1-log(w/c))/(.5-w) has

    f''(w)=[1/(4w^2)-2/w+5-2 log(w/c)]/(.5-w)^3.

The numerator decreases in w, with derivative -2(w-.5)^2/w^3, and is positive at w=.385 (companion verifies this rationally). Hence its maximum on the K interval is at an endpoint for S0 itself. The previous endpoint enclosures S0(5/3)<=1.033047736973 and S0(1.68)<=1.035388491593 are reproduced in the companion.

| K | Certified lower G(K) | Dominant-only lower gain | Old smooth upper | New smooth upper |
|---|---:|---:|---:|---:|
| 5/3 | .158115012138 | .053799450183 | 1.033047736973 | .874932724835 |
| 42/25 | .188346403089 | .073328295399 | 1.035388491593 | .847042088504 |

The four closed height subintervals, with endpoints K0+j*(K1-K0)/4 for j=0,...,4, give lower gains .144677834224, .151626402455, .158743143011 and .166082418634, respectively. Thus

    (1/m) sum_(smooth I-pairs) s <= .890710657369 + o(1)

uniformly on the full K band. The preceding certified coefficient was .987689538617; this improves that bound by .096978881248, and reduces the old switched upper coefficient 1.035388491593 by .144677834224. At the right endpoint it improves .962060196194 to .847042088504. These are coefficients in inequalities, not empirical frequencies.

Finite diagnostic: constructed 111 actual prime-labelled rows with non-dominant residual p2<=e<=p2^2 at P=nextprime(10^8), including 83 with nonempty forbidden gap at the unshortened cutoff and 96 with p2 dividing e. No forbidden divisor was found; the companion checks the exponent thresholds by exact integer comparisons. This tests the elementary gap implication and repeated-factor edge case only, not the asymptotic analytical bound. The rational enclosures completed locally; Lean/lake are not available in this runtime.

## Quantitative gain

The smooth residual harmonic identity and the retention of the original forbidden gap jointly allow an improvement of more than .09697 over the previous uniform cap. This is a new enlargement of the controlled class, not a recomputation of the dominant subclass. The combined global budget remains open.

## First unsupported estimate / gaps

The weighted I-pair smooth coefficient is not the full Wall II budget. The large-prime-mark part has its separate upper coefficient .613550...; adding their separate bounds is still too large to force the global budget K-.5 or the joint discrepancy threshold V_(16,rest)^+<=.296 (S=1.10, delta=1/3000). The present contribution is a rigorous new complementary-class reduction with the stated dependencies, not an estimate of the needed joint field. Its improved envelope must be used inside a joint relaxation with shared global log budget and nonoverlapping band conditions. An effective finite height threshold is also absent. The exact conditional residual density beyond 2*t2 and the other canonical prefix lengths are natural further targets, but no claim about these is made here.

## Next action

Exploit the sharp rho-weighted bathtub rather than the larger unsmoothed envelope; extend the exact inclusion-exclusion to the next residual exponent band, using disjoint canonical marks and the same BV cost. Then optimize joint deficits with a single global budget (not by adding nested gains). Continue checking the separate paid lanes and referee only when artifacts appear.

**Campaign status:** at this cycle's checks around 03:07 UTC on Dec 30 no schedule run attached to main 715bb7a and no new sprint artifact or cost JSON were visible. Earlier direct workflow-page check displayed zero runs. The latest previously visible legacy run 52603223488 completed successfully (estimated USD 1.656608, not part of this sprint). No evidence of API-key or billing failure; cause of absent sprint record unknown. PR #157 remains open. No paid call, rerun, dispatch, ceiling change or modification of main was performed.

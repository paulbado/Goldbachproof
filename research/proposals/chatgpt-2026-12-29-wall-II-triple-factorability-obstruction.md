# Wall II: raw Selberg-square obstruction beyond BV and the necessary coverage surcharge for triple factorability

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / transfer).
- **Date:** 2026-12-29 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** ad16534f933bd7102826c6b10ec883a4f87f6062 (PR #121).
- **Task ID:** issue #1 / Mur II / uniform large-residue dispersion and factorability of switched sieve weights.
- **Status:** proposal; rigorous algebraic/quantitative counter-obstruction to a specified direct coefficient transfer, conditional assessment of the best bounding expression in that transfer. Independent review pending. No obstruction to all possible large-modulus estimates or to Goldbach is claimed.
- **Assumptions:** elementary optimal finite Selberg upper square and its denominator; PNT and reciprocal-prime Mertens; the uniform singular harmonic identity of 546c4e6 (proved there). Classical BV for the reference level. J. D. Lichtman, *Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier*, [arXiv:2309.08522](https://arxiv.org/pdf/2309.08522), Definition 1.4 and Theorem 1.7; used here only to identify the support and residue hypotheses, NOT to assert a dispersion improvement in this problem. Theorem 1.7, (1.6) and (1.7), has different level and residue ranges; neither gives a direct estimate uniform at N of size P^(5/3). Maynard III, [arXiv:2006.08250](https://arxiv.org/pdf/2006.08250), Theorem 1.2, is the separate marked cofactor input of the source note; the optimistic fallback .501 below is not asserted to hold on all cofactors.
- **Dependencies:** [06834b7](https://github.com/paulbado/Goldbachproof/commit/06834b7f5d9f3311852b97f2cd101d49e1653a98) (whole high-product switch), [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform harmonic cancellation and variable level), [ad16534](https://github.com/paulbado/Goldbachproof/commit/ad16534f933bd7102826c6b10ec883a4f87f6062) (Maynard III marked level and earlier endpoint target), Claude [PR #154](https://github.com/paulbado/Goldbachproof/pull/154), Addenda 8–12 (cap-26 obstruction and subsequent audits, head 02397d9b40809bdc3e3c9586bba18e33129d87a8). The endpoint comparison is specifically the sufficient uniform-in-s cap in Addendum 9, not a necessary condition for every conceivable closure proof.

## Statement

Let P be prime, N even, P^(5/3)<=N<P^2, L=log P. Consider the short cofactor v=(N-ell)/(qr) of a pair of distinct high primes q,r dividing N-ell, with prime ell<=P and (v,N)=1 after the usual deletion. Let w=log_P v and fix a total modulus level theta in [.529,.625]. Work in the compact exponent band [.252,.254] around the critical endpoint w0=379/1500. Let B>=0 be fixed, z_v=floor((P^theta/(v L^B))^(1/2)), and let lambda_d(v) denote the optimal finite Selberg upper-square weights supported on squarefree d<=z_v coprime to N, with lambda_1(v)=1.

Claim A (raw coefficient, not merely support at low moduli). Fix a dyadic cell V<v<=2V and let T be any subset of coprime v in this cell and the exponent band. Suppose T contains at least one v with a prime factor p0>P^(theta/3). In the summed sieve square define the progression-modulus coefficient

    A_T(k)=sum_(v in T, v|k) sum_(d,e: lcm(d,e)=k/v) lambda_d(v) lambda_e(v).

For all sufficiently large P (uniform in N,V,T at fixed theta,B), A_T has a NONZERO coefficient at a reduced modulus k>P^(1/2), k<=P^theta, with a prime factor >P^(theta/3). More precisely this is true for every such v and every distinct pair of primes p,q in (z_v/2,z_v] not dividing N. Consequently A_T cannot be decomposed into a sequence supported on k<=P^(1/2) plus any finite sum of triply well-factorable sequences of levels <=P^theta, even with arbitrary scalar multipliers. This prevents a direct dyadic-cell application of that sieve remainder interface even if uniformity in the residue N were granted. It is not just the trivial obstruction at k=v, which would lie inside BV.

Claim B (coverage surcharge). Set c=theta/3 and define the source singular weight

    mu_N(v)=1/(phi(v) C(v,N))=S(N) F(v)/v     ((v,N)=1),

with F(v)=prod_(p>2,p|v)(p-1)/(p-2). Uniformly for every interval [a,b] in [.252,.254],

    (1/L) sum_(a<=log_P v<=b, (v,N)=1, P^+(v)>P^c) mu_N(v)
        = integral_a^b log(w/c) dw + O((1+log L)^3/L).           (1)

Here P^+(v) is the largest prime factor. Thus at w0 a positive fraction log(3w0/theta) of the singular main measure is forbidden for the direct triple-factorable high-level application in Claim A. For example at theta=.53 it is about .358; at theta=.58 it is .267655.

Assume hypothetically that all the remaining measure (no factor >P^c) admits the elevated level theta through this direct dyadic-cell method, with correct large-residue uniformity and all further coefficient hypotheses. If the excluded measure falls back to ordinary BV at level beta=.5, the most optimistic leading upper-density expression obtained by this selection and variable-level square is

    E_(beta,theta)(w)=log(3w/theta) * 2/(beta-w)
                  + (1-log(3w/theta)) * 2/(theta-w).             (2)

It is an optimistic *upper-bound expression*, not a lower bound on actual pair counts. One cannot get a smaller expression by covering only part of the eligible mass and giving the remainder level beta. For the endpoint target H=1000000/138159 (about 7.23803733), this expression satisfies E_(.5,theta)(w0)<H only if theta>theta_* with

    .54578 < theta_* < .54579.

This replaces the earlier ideal ALL-COFACTOR threshold .528984666... within this particular transfer class. Even granting the inadmissibly optimistic fallback beta=.501 to EVERY excluded cofactor instead of classical BV, the root stays in (.54518,.54519). These are necessary level thresholds for this particular pointwise cap certificate, not general lower bounds on all possible analytic methods or conclusions about the actual pair field.

## Proof or derivation

### 1. An explicit noncancellation mechanism at an above-BV modulus

Fix v in T with p0>P^(theta/3), and write v=p0 R. On this compact band, w<2theta/3, so p0 occurs to the first power and no second prime factor >P^(theta/3) can occur. Let p and q be distinct primes in (z_v/2,z_v] not dividing N. There are such pairs uniformly: z_v is at least a fixed positive power of P for sufficiently large P, PNT gives many primes on its upper half, and the number dividing N is O(L). Here these p,q are sieve divisors, not the original high primes in the switched problem.

Write z=z_v. The strict exponent inequalities on the entire rectangle theta in [.529,.625], w in [.252,.254] imply, with margins independent of N and v,

    theta/3 > (theta-w)/2                  (since w>theta/3),
    theta-w > w,
    theta/3 + (theta-w)/2 > w,
    w-theta/3 < (theta-w)/2.

Consequently for sufficiently large P, allowing the fixed logarithmic shortening and rounding,

    p0>2z, R<z/2, R z<V, pq>2V, p0 min(p,q)>2V.

For R z<V, use R z=v z/p0 <v/2<=V. For pq>2V and p0 min(p,q)>2V, use V<v=P^w and the second and third strict inequalities. Thus p,q do not divide v. Put k=v p q. The choice of z gives k<=P^theta/L^B; also k>=v z^2/4 >> P^theta/L^B>P^(1/2), with floor harmless. The reduced-residue condition follows from (v,N)=1 and the selection of p,q.

Any divisor v' of k in (V,2V] must equal v:

- Without p0, a divisor containing both p and q exceeds 2V; one containing at most one is <=R z<V.
- With p0 and at least one of p,q, it exceeds 2V.
- With p0 but neither p nor q it divides v. Every proper divisor of v is <=v/2<=V.

Hence in the sum defining A_T(k), the sole v' term is v. The only squarefree pairs d,e<=z with lcm(d,e)=pq are (p,q),(q,p), since pq>2V and also pq>z for large P. By the standard finite Selberg optimum formula at a prime p<=z,

    lambda_p(v)= -(1+g_v(p)) G_(v,p)(z/p)/G_v(z),

where G_(v,p) excludes divisors containing p, and g_v(p)>0 for p not dividing N (see source note). Both G's are positive from the d=1 term. Therefore

    A_T(k)=2 lambda_p(v) lambda_q(v)>0.                       (3)

This identity survives arbitrary positive smooth weights on v within the dyadic cell, by multiplication by the weight at v. It is independent of cancellations at other k.

Every triply well-factorable sequence of level Q<=P^theta is zero on a modulus with a prime factor >P^(theta/3). Indeed take the equal split Q_i=Q^(1/3); a factorization into three integers each <=Q^(1/3) cannot contain such a prime. For Q=1 support is trivially restricted to 1; the same conclusion holds under the standard integer cutoffs. This support restriction is preserved by sums, regardless of coefficient bounds and count of summands. A sequence supported below sqrt(P) also vanishes at k in (3). Thus the claimed decomposition fails. In particular allowing full BV support, not merely log-shortened BV, cannot fix it.

Scope: This argument is per dyadic v cell and the *raw* optimal upper-square coefficients. It does not rule out cancellation between different cells before a different decomposition, replacing the square by a different upper sieve, switching variables again, exploiting special factorization inequalities other than full triple well-factorability, or treating these errors directly by a uniform absolute-sum theorem. In fact Lichtman's own discussion of his Goldbach upper bound uses a factorization system specialized to linear-sieve weights, not direct application of Theorem 1.7 to them. The residue issue is separate and remains even if the coefficient support issue is addressed.

### 2. The excluded singular harmonic measure is known, not guessed

Use the exact uniform harmonic estimate of 546c4e6, in its full range Y>=1:

    sum_(v<=Y,(v,N)=1) mu_N(v)=log Y+O(U^3),   U=1+log L.      (4)

In the band of Claim B a bad v has exactly one prime p>P^c, because v<=P^b<P^(2c). For p<=P^b not dividing N, write v=p r, t=log_P p. Uniformly in t and r coprime to N,

    mu_N(p r)=(mu_N(r)/p)(1+O(P^(-c))),

as F(pr)/F(r) is either 1 or (p-1)/(p-2). Formula (4) gives for the normalized contribution of multiples of p on [a,b]

    (1/p) [(b-max(a,t))_+ + O(U^3/L)],

including closed endpoints and the case b=t (an atom of size O(U^3/L)/p). The relative factorization error is absorbed into the displayed error uniformly. By uniqueness of p we sum this formula exactly once per bad v. The accumulated error stays O(U^3/L), since the reciprocal prime sum on the fixed exponent region [c,b] is bounded. O(L) excluded primes dividing N contribute O(L P^(-c)), uniformly negligible. Reciprocal-prime Mertens with O(1/L) error on this region and partial summation then give

    integral_c^b (b-max(a,t))_+ dt/t
      = integral_a^b (integral_c^w dt/t) dw
      = integral_a^b log(w/c) dw.

This proves (1). The good measure is obtained by subtraction from (4); its density in w is 1-log(w/c), not a probabilistic independence model. Both measure estimates hold uniformly over subintervals, so bounded-variation test functions on the fixed band are allowed by the same Abel summation argument as in 546c4e6.

### 3. Compare the most favorable mixed-level expression to the audit target

For the variable levels of 546c4e6, the individual sieve main factor in the normalized sum is mu_N(v) times 2/(L(level-w)) up to uniform lower-order errors. If one switches to theta on the entire eligible subset and uses a fallback beta on the rest, the limiting upper-bound expression is exactly (2). If only a subset of the good v can be processed at theta, using the higher level saves a positive integrand, so the expression can only worsen relative to (2). Claim A justifies rejecting bad v as a group for a direct triple-factorability decomposition, even if BV is used on its low-k terms. A different treatment of above-BV terms on that group could improve the fallback, and is not ruled out.

For fixed w0=379/1500 and beta<=.501, define sigma(theta)=1-log(3w0/theta). At theta in [.529,.625], sigma>0, increasing; likewise 2/(beta-w0)-2/(theta-w0)>0 is increasing. Thus

    E_(beta,theta)(w0)=2/(beta-w0)
                       - sigma(theta)*(2/(beta-w0)-2/(theta-w0))

is strictly decreasing and continuous. Its unique crossing of H on this interval is bracketed by exact rational tests at the two quoted endpoint levels. For example at beta=.5:

    theta           bad fraction      E_(.5,theta)(w0)
    .529            .35969495         7.54287920
    .540            .33911425         7.34229657
    .545            .32989759         7.25214458
    .550            .32076511         7.16263250
    .580            .26765528         6.63893974
    66/107          .20610220         6.02680461

The script uses the exact rational atanh expansion for log x with a geometric upper bound on its positive tail. In particular strict inequalities E_(.5,.54578)>H>E_(.5,.54579) and E_(.501,.54518)>H>E_(.501,.54519) are not floating-point tests. Continuity gives failure of the endpoint cap also in a small adjacent exponent interval whenever theta is strictly below the root. This says nothing about whether a more nuanced integrated criterion (e.g. the adaptive rest-discrepancy certificate) might succeed with a different density.

## First unsupported estimate / gaps

Theorem 1.7's uniform large-residue estimate only covers |a|<x^(1+epsilon) at its corresponding level; setting x=P and a=N with N>=P^(5/3) does not satisfy that range for a small fixed epsilon. Even if a strengthened uniform result were proved, Claim A refutes a naive transfer of all raw dyadic coefficients to it. Conversely Claim A is not a proof that no allowable coefficient on *smooth* v has the required factorability: smoothness is only necessary for the support, not sufficient for factorability or any analytic bound. Formula (2) assumes success on all smooth v to quantify the best-expression ceiling in the restricted scheme. Notice Theorem 1.7's Corollary 1.5 (66/107 small fixed residue) and its (1.7) cannot be transplanted indiscriminately at N. No claim that the thresholds .5458 or .5452 alone suffice.

The substantive first open arithmetic estimate remains the pointwise rest positive-discrepancy bound of the adaptive certificate, now V_(16,rest)^+<=.296 for S=1.10 and delta=1/3000 (fine/group32 thresholds .407/.347, issue #1 audit and Claude #154 Addendum 12); the source .28 is the older uniform-height certificate. Alternatively one could establish stronger uniform large-residue dispersion at level above the quantified threshold with genuine coefficient coverage, then test the full cap-field criterion again. Neither has been shown. The current Maynard III improvement .0004 on >=.048 of singular measure does not remove the cap-26 relaxed obstruction.

## Quantitative gain (or quantified obstruction)

- Exact above-BV noncancellation for EVERY bad v in a compact critical band; not merely a prime-factor support observation on k=v, nor an impossibility assertion about all other sieve methods.
- Uniform harmonic loss expression, including the varying singular factors. The naive single-level target .5289847 is optimistic even under a hypothetical stronger triply well-factorable AP theorem; the direct dyadic route with BV fallback requires a level above .54578 (even above .54518 with optimistic universal .501 fallback).
- Concrete finite test (scale P=1000000000039, N=2^67, V=1000, v=1055=5*211, theta=.55, B=0): z_v=61, p=47, q=53, k=2628005. Here sqrt(P)<k<=P^theta, 211>P^(theta/3), and v is the only divisor of k in (1000,2000]. Exact rational coefficient 4886039334749386970176020/35777079441730877170664041 is positive (about .136569). The companion runs 111 further sampled finite geometric tests (not necessarily distinct) and checks the exact coefficient and divisor uniqueness. These test the finite combinatorics and constants, not the progression theorem or conjecture. Lean/lake executable unavailable. No independent peer review of this note yet.

## Next action

Do not attempt to rescue the raw-coefficient transfer just by assuming larger-residue uniformity in a triple-factorable theorem; even the support is wrong. A viable new approach must (i) give an actual factorization system adapted to the switched upper square with coverage explicitly charged, (ii) use a different sieve enclosure on excluded cofactors, or (iii) return to arbitrary-coefficient uniform estimates (Maynard III type) or the pointwise deficit approach. The support obstruction leaves potentially useful room at high hypothetical levels such as .58, rather than ruling out all larger-level transfer. Quantifying actual moduli admitting the specialized factorization inequalities and checking residue range are separate tasks.

Repository/campaign review: main 715bb7a remains the merged PI campaign baseline; #121 source ad16534 and #154 head 02397d9b audited; Claude independently checked the preceding Maynard transfer and the adaptive certificate in Addenda 11–12. No new scheduled run returned for main SHA as of this check; last accessible completed legacy run 52603223488 (20:16 UTC) estimated USD 1.656608, no pointwise exclusion. Campaign date gate begins Dec 30; no sprint artefact expected yet. #156 infrastructure audit remains separate. No paid external calls, reruns, cost-ceiling changes, or main changes.

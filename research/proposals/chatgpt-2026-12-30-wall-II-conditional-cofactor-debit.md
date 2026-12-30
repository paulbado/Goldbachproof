# Wall II: a conditional small-factor debit on a marked short cofactor (using only classical BV)

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado (analytic / transfer).
- **Date:** 2026-12-30 UTC, before the first scheduled sprint cycle.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Source research commit:** 2f5401a9fa8418a8699063d686e3d06d27a37267 (PR #121).
- **Task ID:** issue #1 / Mur II / joint deficits and complementary bands.
- **Status:** proposal, unconditional uniform asymptotic inequality for actual arithmetic incidences; proof below, independent review pending. An additional smooth-cofactor application is explicitly conditional. No Goldbach or Omega closure.
- **Assumptions:** classical Bombieri–Vinogradov (BV), in prime-count form with maximum over reduced residues and logarithmically shortened square-root level (see J.-H. Evertse, [Analytic Number Theory, Chapter 11, Theorem 11.4.4](https://pub.math.leidenuniv.nl/~evertsejh/Chapter%2011.pdf), and [R. C. Vaughan, The Bombieri–Vinogradov theorem, §1](https://personal.science.psu.edu/rcv4/Bombieri.pdf)); PNT, reciprocal-prime and log-weighted Mertens estimates; the finite Selberg upper square and harmonic cancellation proved in the dependencies. No RH, EH, large-residue theorem beyond BV, or averaging in N for the unconditional part.
- **Dependencies:** [06834b7](https://github.com/paulbado/Goldbachproof/commit/06834b7f5d9f3311852b97f2cd101d49e1653a98) (whole high-product switch), [546c4e6](https://github.com/paulbado/Goldbachproof/commit/546c4e6da441d5abd3f2254544c60acfcf23e1c7) (uniform singular harmonic sum and variable-level upper square), [ad16534](https://github.com/paulbado/Goldbachproof/commit/ad16534f933bd7102826c6b10ec883a4f87f6062) (marked divisor shifts), [86d2eaf](https://github.com/paulbado/Goldbachproof/commit/86d2eaf1a03e6345ca08beb482dea985d494581d) and source 2f5401a (raw coefficient limitations); Claude [PR #154](https://github.com/paulbado/Goldbachproof/pull/154), head abb1df48b9654af53c0a3828872fd07f86dde005; issue #1 audit comment 8203562386. The previous direct coefficient obstruction is not disputed, nor is a model consensus used as a mathematical premise.

## Statement

Let P tend to infinity through primes, N be any even integer with P^(5/3)<=N<=P^(42/25), K=log_P N, L=log P and m=pi(P)-1. Let ell range over odd primes <=P. Write n=N-ell. An I-pair is an unordered pair of distinct primes sqrt(P)<q<r<=P with qr|n and

    s=log_P(qr) in I=[s0,s1]=[1.295,1.414].

Put v=n/(qr), w=log_P v, a=K-s1, b=K-s0 and c=5/24. Mark an I-pair if v has a prime divisor p>P^c. Then p is unique, because w<=b<=.385<2c. Also each ell has at most one I-pair: two distinct pairs would give a third high prime dividing n, whereas s+.5>K. Write t=log_P p. Define the actual nonnegative marked weighted measure

    M_P,N(J) = (1/m) sum_(marked I-pairs with t in J) s.

This is a measure on t, not a harmonic model on v. For any fixed interval J, uniformly in N,

    M_P,N(J) <= integral_(J intersect [c,b]) min(K-.5,H_K(t)) dt/t + o(1),   (1)

where, for x=max(a,t)<=b,

    H_K(t)=2(b-x)+2(K-.5) log((.5-x)/(.5-b)),

and H_K(t)=0 if t>b. In particular the total marked weighted mass is at most C(K)+o(1), where C(K) is the integral in (1) on [c,b]. The old sole switched BV estimate was integral H_K(t) dt/t. The new bound reduces that upper leading coefficient by >.17 at K=5/3 and >.25 at K=1.68.

There is also a marked count estimate (replace the weight s by 1), with integrand

    min((K-.5)/s0, 2 log((.5-x)/(.5-b))) / t.                  (2)

No independence of prime locations is used. The o(1)'s are uniform in even N; the statement at endpoint K values concerns the corresponding leading functions and limits along admissible heights.

## Proof or derivation

### 1. Logarithmic accounting conditional on a prime divisor

Delete labels ell dividing N. There are O(L) of them; they contribute O(L/m) to either marked mass or count, because the pair is unique and its weight <=K. For every remaining ell, (n,N)=1. We now count ALL remaining prime labels with p|n, not just those in I-pairs.

Let p be prime with t in [c,b], p coprime to N. Fix B large enough for BV with any desired fixed logarithmic saving, and define

    Z_p=P^(.5)/(p L^B),
    X_p(ell)=(1/L) sum_(r0<=Z_p, r0 prime, r0!=p, r0|n, r0 not dividing N) log r0.

The variable r0 is a small prime, not the high pair prime r. On every label with p|n,

    t + X_p(ell) + s * 1_(I-pair with p|v) <= K,             (3)

where the last term is zero if there is no such pair. Indeed the product of the distinct prime factors represented in this expression divides n<N. The high pair uses primes >sqrt(P); the mark p is <=P^.385 and every r0<=P^.5/p. They are mutually distinct except possibly r0=p, explicitly excluded. No squarefreeness of n or v is required. This gives a positive debit using actual *other* small prime factors of the same integer. It is stronger than an unconditional count estimate for p|n.

Sum (3) over all labels in the p-class, and then over p with t in J intersect [c,b]. For convenience restore the deleted labels in the terms pi(P;p,N) and pi(P;pr0,N). This costs o(m): label 2 or a deleted label has at most O(1) primes p>P^c dividing its corresponding n; the sum of its normalized small-factor logs is <=K. For reduced moduli p,pr0 we could also bound deleted ell by zero except when ell divides N and the congruence happens to hold. Thus

    M_P,N(J) <= (1/m) sum_p (K-t) pi(P;p,N)
                -(1/m) sum_p sum_r0 (log r0/L) pi(P;pr0,N) + o(1).    (4)

The moduli p,pr0 are reduced and <=P^.5/L^B for all sufficiently large P, since b<=.385. Their total multiplicities in the second sum are at most two (unique prime factorization). Coefficients have bounded absolute values. This is exactly ordinary BV with maximal reduced residue error, even though N can exceed P. We can replace pi(P;k,N)/m by 1/phi(k) in the two summed expressions with any prescribed logarithmic saving, using BV and li(P)/m=1+O_A(L^-A) (the summed main terms are bounded). In particular, no weighted factorability issue beyond BV occurs.

The excluded r0|N have total log-weighted reciprocal mass O(log L): for r0<=L² use the log-weighted Mertens bound; for r0>L² use sum_(r0|N) log r0/(r0-1) <= log N/(L²-1). Excluding r0=p costs O(L P^-c). Consequently uniformly in p,N,

    (1/L) sum_(r0<=Z_p, r0!=p, r0 not dividing N) log r0/(r0-1)
       = .5-t + O_B((1+log L)/L).

Here log Z_p=(.5-t)L-B log L and Z_p tends to infinity uniformly. Since phi(pr0)=(p-1)(r0-1), equation (4) yields

    M_P,N(J) <= (K-.5) sum_(p in J intersect [c,b], p not dividing N) 1/(p-1)
                    + O_B((1+log L)/L)
              <= (K-.5) integral_(J intersect [c,b]) dt/t
                    + O_B((1+log L)/L).                       (5)

Mertens on exponent intervals gives the last inequality; the endpoint atoms and reciprocal mass of p|N are O(L P^-c). This inequality holds uniformly for every interval, including variable endpoints, since all p are in a compact positive exponent range. Count divided by m is <= M_P,N(J)/s0.

**Key mechanism:** a high-marked pair on a row cannot occupy the log capacity already required by the other small factors on that row. The mean debit for these other factors is recovered conditional on the mark by the two congruences modulo p and pr0.

### 2. Independent switched upper measure on (w,t)

For fixed v in the band, apply the switched BV upper square of 06834b7 and 546c4e6 to labels ell with (N-ell)/v a product of two high primes. Its roughness enclosure has level P^.5/L^B and z_v=floor((P^.5/(v L^B))^(1/2)), with 0<log_P z_v<.5 uniformly on this band. We use the inherited asymptotic upper main coefficient

    2/(.5-w) * mu_N(v)/L,

after dividing by m. Here mu_N(v)=S(N)F(v)/v is the singular harmonic weight of 546c4e6, for (v,N)=1. Its cumulative sum is log Y+O((1+log L)^3) uniformly for Y>=1 and F(pd)/F(d)=1+O(1/p) for p prime coprime to N (including p|d). The upper main coefficient and summed BV error apply to any subset of v in this compact band: absolute lcm coefficients are bounded by a fixed divisor power and the summed reduced-residue error is controlled by weighted classical BV as in 546c4e6. This is not a separate pointwise asymptotic for each v.

For completeness the marked harmonic joint measure follows directly. For fixed rectangular intervals W,T in w,t, count v=p d with p>P^c, t in T, (p,N)=1. The uniqueness of the mark on w<=b permits exact counting by p, and p² cannot divide v since 2c>b. For each p, summing in d using the uniform harmonic cumulative estimate gives

    (1/L) sum_(log_P v in W, p|v,(v,N)=1) mu_N(v)
        = (1/p) (length(W intersect [t,infinity))
                   + O((1+log L)^3/L)),

on the indicated band. The endpoint atom is absorbed in the uniform discrepancy. The relative weight error O(P^-c) and the prime divisors of N are negligible. The reciprocal prime sum over T tends to dt/t. Hence the normalized singular harmonic measure on marked cofactors has joint limiting measure 1_(c<t<=w) dw dt/t, **not** a distribution law for actual incidences. All convergence is uniform in N, on fixed rectangles, including translated compact band endpoints.

For actual I-pairs, w=K-s+log_P(1-ell/N)=K-s+o(1) uniformly. Restrict w to [a-o(1),b]; boundary extensions have vanishing harmonic mass by the cumulative estimate. For any fixed J we thus bound the actual weighted measure by integration against the switched coefficient:

    M_P,N(J) <= integral_(t in J intersect [c,b]) (1/t)
                    integral_(max(a,t)<=w<=b) 2(K-w)/(.5-w) dw dt + o(1)
               = integral_(J intersect [c,b]) H_K(t) dt/t + o(1).     (6)

One may justify the bounded continuous weight by rectangular upper sums, taking P to infinity first and then refining the finite mesh. Bounding the count instead gives (6) with 2 log((.5-x)/(.5-b)) in place of H_K. This step uses only actual arithmetic incidences, the injective switch (ell,q,r) -> (ell,v), and an upper harmonic enclosure. In particular the mark can select an arbitrary subset of admissible v; it need not be equidistributed among the actual rows.

### 3. Take the stronger estimate separately on each mark stratum

Apply (5) and (6) on every cell of a fixed partition of [c,.385] (intersect with J and [c,b], or set the densities to zero outside the latter). Sum the minimum of the two upper estimates over cells. Let P tend to infinity first and then the mesh size decrease. The functions H_K and the count version are uniformly Lipschitz in t on this fixed compact band, with continuous zero extensions at b; the moving boundary K causes no loss of uniformity. The capped conditional density is bounded and piecewise continuous, with a single cutoff at b, so the limiting sum of minima is the integral of the pointwise minimum. This proves (1) and (2). We never presume a pointwise continuous density for the discrete incidence measure.

### 4. Numerical certification and a conditional smooth-cofactor target

Companion Python code encloses logarithms by the positive series for 2 atanh((r-1)/(r+1)), twenty-four terms plus a geometric tail, rational Riemann sums with step 1/20000 and outward rounding to 10^-12 in each cell. H_K(t)/t and its capped variants decrease in t inside [c,b]; endpoint evaluations bound their cell integrals.

Leading coefficient intervals:

| K | Old marked weighted cap | New marked weighted cap | New marked count cap | Certified decrease |
|---|---:|---:|---:|---:|
| 5/3 | [.73595548,.736379993] | [.564134984,.564414958] | [.433776235,.433992432] | >.17154 |
| 1.68 | [.879218912,.879678369] | [.626699020,.626982192] | [.482471013,.482689679] | >.25223 |

These are bounds on the *upper coefficient*, not lower bounds on how much actual incidence mass is removed. Uniformly K in the band, C(K)<=C(1.68): in the s coordinate H_K(t) is an integral of 2s/(.5+s-K) on s in I with s<=K-t. Increasing K increases both the integrand and the integration set, and K-.5 also increases.

Here is a separate **conditional** use. Call v smooth for this section if all its prime divisors are <=P^c (not the stricter usual notion of polylogarithmic smoothness). Since the mark is unique, its limiting harmonic fraction at w is log(w/c), and the smooth fraction is exactly 1-log(w/c) on [a,b]. Suppose a uniform large-residue transfer for the *actual* smooth-v upper square gave the total level theta, with negligible summed error for all N in this height band and main term 2/(theta-w). This is an additional unproved hypothesis, including coverage of the actual progression coefficients, not just of their supports. Then the entire I-pair weighted mass divided by m is at most C(K)+S_theta(K)+o(1), where

    S_theta(K)=integral_a^b 2(K-w)/(theta-w) (1-log(w/c)) dw.

At ideal theta=5/8 the sum of these particular upper coefficients is still >=1.22458 at K=1.68; this merely says that this crude sum alone does not give the shape-independent 7/6 benchmark of Claude Addendum 13, **not** that a joint count/weight optimization or any other proof at 5/8 is impossible.

At theta=.67 there is a strict uniform conditional I-band bound below 7/6. In s coordinates S_theta decreases with K: the derivative of (1-log(w/c))/(theta-w) has numerator 2-theta/w-log(w/c); this numerator increases for w<theta and is negative at w=.385 (verified rationally). Thus the upper bound is C(1.68)+S_.67(5/3)<=1.165789042059<7/6, with certified gap >.0008776. It is only a sufficient numerical certificate for this one band and this explicitly hypothetical smooth-v transfer. It does not give the total discrepancy criterion, other bands, or Goldbach. The raw triple-factorability obstruction in the source note cannot simply be waived for smooth v.

### 5. Finite checks and scope

The companion ran 4,882 distinct-factor product checks on prime-label integers N-ell at P=1009 for 60 sampled admissible even heights, including 255 high-pair checks. The test uses the unshortened small-prime cutoff sqrt(P)/p, stronger than the finite inequality needed in (3); it checks integer divisibility, not any prime progression asymptotic. Exact rational inequalities verify the numerical bounds in §4; no finite experiment proves the asymptotic or Goldbach. Lean/lake unavailable in the execution environment, so the analytic argument is not Lean-certified.

## First unsupported estimate / gaps

The first substantive global estimate remains the pointwise rest positive-discrepancy control V_(16,rest)^+<=.296 for S=1.10 and delta=1/3000 in the adaptive certificate (fine/group32 thresholds .407/.347; issue #1). Or provide a genuinely uniform large-residue estimate with valid coefficient coverage and rerun the full logical budget. The marked debit is a new valid arithmetic constraint, but the previous relaxed cap-26 field is not automatically a field of actual marked rows. Its class correlations must be extended to include the conditional small-factor budgets before testing feasibility. No elimination of that full field is asserted. The smooth transfer at .67 is itself open even if such an extension were achieved. No explicit P0 is supplied.

## Quantitative gain (or quantified obstruction)

- At K=1.68, the marked upper log-mass coefficient drops from about .87945 to .62684, a reduction exceeding .25223, using only classical BV at the actual N. At K=5/3 the certified reduction exceeds .17154.
- The new constraint (1) holds on each fixed mark stratum, not only on their sum. It addresses the joint small-factor / high-pair budget, which a mere positive density cap would omit.
- The result pays for existing small factors conditional on the cofactor mark without claiming a single larger-level remainder. It is not a revival of the refuted raw rank/factorability transfer.
- Conditional ideal smooth-only level .67 would suffice for the 7/6 I-band benchmark, with an explicit asymptotic margin >.0008776. No such dispersion has been established.

## Next action

Insert the conditional small-factor debit as a joint constraint on marked rows of the cap-field relaxation, retaining the actual small-factor variable (avoid identifying arbitrary rearranged fields with actual rows). Try extending the debit to several disjoint marks using product moduli still in BV, or conditioning on a smaller marked composite with explicit multiplicity. Test whether the strengthened joint relaxation itself has a countermodel before pursuing more expensive analytic transfer. The first scheduled wallii-sprint cycle is at 00:27 UTC today; no sprint artefact was available during this derivation. No external paid call or rerun, no changes to main.

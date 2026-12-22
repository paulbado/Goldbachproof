# Wall II: effective exceptional-set bridge across P², with actual large-prime witnesses

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-22
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1 / complementary bands / actual BadFamily exceptions / effectivity
- **Status:** proposed analytic extension with written derivation; depends on the repository's existing reciprocal-phase and F proofs (independent audit of the extension requested). Actual large-prime witnesses outside exceptional sets, not a deterministic elimination of every height.
- **Assumptions:** Prop. 16.2χ (docs/prop-16-2-chi-top-range.md), Prop. 16.3χ and Lemma S (docs/hypothesis-T.md, including its quoted Graham–Kolesnik / MRSTT inputs), Proposition F Steps 1–7 and §A (research/proposals/claude-2026-12-16-factorable-dispersion.md, merged #6; in particular Iwaniec 1980, Acta Arith. 37, Th. 1 p.309), Selberg upper sieve and Vaaler as in those documents, classical additive large sieve and dual, effective PNT/Mertens, Brun–Titchmarsh, Akbary–Hambrook arXiv:1309.2730v2, Cor. 1.4 (1.3), p.3 (https://www.cs.uleth.ca/~akbary/EBVT-Final.pdf). No CC height theorem, EH, or model-family identification is needed for the band estimates themselves.
- **Dependencies:** PR #62 addendum (existing H++ exception argument); [PR #58](https://github.com/paulbado/Goldbachproof/pull/58) for the repeat-mass / AH argument (only its proof method, not its high-height conclusion); PR #63 head 59ffc9b138da0855c8094c6432faa938e222031b (deleting test primes dividing a progression modulus); docs/large-sieve-plus.md.

## Statement

Let L=log P, I={odd primes ≤P}, n_N(d)=#{ell∈I:d|N−ell}, K=log N/L, and BadFamily denote the repository's restricted-support predicate (all prime factors of every N−ell are <P). Let J be any interval of even heights in the band P^(5/3)≤N≤P^(237/100). Fix an arbitrary congruence modulus 1≤D≤P^47 and residue j, let H be the number of even N∈J in that residue. Define θ=227/250=.908. The proposed bridge is:

     #E(J;D,j) ≪ H L²/P + P^.816 L,                (1)

at **every other** such height at least .0004 P/L distinct prime rows ell have a prime factor STRICTLY exceeding P in N−ell.

This crosses the former P² endpoint, using F rather than H++ and a separate reciprocal-phase endpoint estimate. In particular for the preceding prime p~P, throughout this whole band in each rank residue class the number of exceptions is O(P^.816 L). For a dyadic block [X,2X] in the band with X≥P²/2, in EVERY parity-compatible progression of modulus D≤P^1.15, the proportion of exceptions tends to zero, uniformly. This allows rank p plus arbitrary extra modulus ≤P^.15, with no coprimality required. It does NOT assert density-one in every rank class in the critical block X~P^(5/3); there the class length is only P^(2/3).

For the remaining fixed polynomial heights P^(237/100)≤N≤P^47, the following weaker variant holds. Set d0=10^(−13), θ_hi=1−d0. In the same arbitrary progression,

    #{N carrying BadFamily} ≪ H L²/P + P^(1−2d0)L.             (2)

Thus every dyadic block fully in this upper band has a density-one exclusion of actual restricted-support families in every compatible progression D≤P^1.3. This is weak numerically but covers the formerly missing complementary band (up to 47); the prior PR #58 high-height exclusion remains conditional on its own inputs. No assertion about heights above 47, below 5/3, or all exceptional points.

## Proof or derivation

### 1. Uniform reciprocal-phase cap right up to P, even across the quadratic endpoint

Use dyadic blocks Q<q≤2Q≤P with Q≥P^.999/2. Put d0=10^(−13), sieve sifting limit Z=floor(P^d0), Vaaler cutoff T=ceil(P^(3d0)), and e<Z² odd squarefree. Then e<Q, so the dual sequence local density is exactly 1/e, even if e|N (Theorem B.2). The count of odd b with N−bq∈[3,P] is expanded exactly as in B.4–B.5 / hypothesis-T §7. In each character sum the phase is Y/q, Y=±h(N−3)/(2e) or ±h(N−P)/(2e), 1≤|h|≤T. Split the q block into O(1) subintervals (3X'/4,X') with X'~Q and log X'≥.998 L for large P.

Uniformly over P^(5/3)≤N≤P^47, we have |Y|/X' ≫ P^(2/3−2d0), and log(2|Y|)≤48L for sufficiently large P. If |Y|≤(X')², Prop.16.2χ applies (e≤(X')^.1) and its two terms save fixed exponents larger than .003, apart from log powers. If |Y|>(X')², Prop.16.3χ applies (indeed |Y|≥(X')²/64 and e≤(X')^.25). Its exponential exponent in P is at least

    c_* (.998)^3 / 48² > 10^(−11),   c_* = 2^(−18)*.032,

and its power term also saves more. The strict rational comparison is verified in the script. So in both regimes all these prime sums are O(P^(1−β) L^5), β=10^(−11). Replacement of Λ by log-prime weights costs O(sqrt(P)L). The missing finite interval endpoints cost O(L). This explicitly uses both phase regimes; no extrapolation of Prop.16.2χ beyond X'^2 is made.

For each e, expand the periodic phase in characters, whose coefficient L1 norm is at most sqrt(e)≤Z by Parseval (using even the weaker e bound would suffice). Vaaler with T terms therefore gives

    |r_e| ≪ P/T + Z T P^(1−β)L^5 + Z T sqrt(P)L + 47L.

The last term counts integer endpoints q|N−3 or q|N−P; the sum of their log weights is O(log N). Multiply by the summed Selberg weights ≤Z²(1+2log Z)². Each term is o(P/L): the first saves d0, the second has loss at most 6d0<β, the third saves nearly 1/2, the fourth is negligible. Rows ell<Z contribute ≤Z log N=o(P/L) in a block. Selberg G(Z)≥(log Z)/2 and the Mertens numerator P(log2+o(1))/2 now give a UNIFORM per-block cap

    Σ_{Q<q≤2Q} log q n_N(q) ≤ (1/d0+o(1)) P log2/L.           (3)

Here and below q indexes primes, powers appearing separately. Constants and error thresholds are effective in principle on the source inputs, even though d0 is tiny. Covering the near-top tail with dyads, including the single partial lower block by a full block, proves for each fixed 0<τ≤.0005

    Σ_{P^(1−τ)<q≤P} log q n_N(q) ≤ (τ/d0+o(1))P.              (4)

Likewise the fixed-ratio top range q>P/T0 has o(P) mass for each fixed T0>1, by O(log T0) blocks in (3). This supplies the endpoint uniformly across K=2 and beyond, independently of the older Theorem B's range K≤2−ε.

### 2. Extend the F interior profile to K≤2.37, with the endpoint treated separately

Retain the source Proposition F block remainder, for dyad Q=P^t and factorable level exponents λ=ρ+σ:

    P^{o(1)+O(ξ)}(P^((1+t+σ)/2)+P^(t/2+5λ/4+ρ/4+(K−1)/4)).

The source states K0<2. Here we check the argument for 5/3≤K≤2.37, .908≤t≤1−τ, fixing τ=d0/1000. Take λ=(6−K−3t)/6−η, σ=1−t−η, ρ=λ−σ=(3t−K)/6, with tiny fixed η>0 less than τ/2. Then ρ≥(3*.908−2.37)/6=.059, σ>0, λ>0, z=P^(λ/2)<Q. The diagonal exponent is 1−η/2 and the off-diagonal is 1−5η/4. The zero-frequency suppression condition is 2ρ+σ+t=1−K/3+t−η≤2−K/3≤13/9<5/3≤K, with uniform margin. The completion proof uses the reciprocal height V≪P^(K−1+ξ) and additive reciprocity/Weil–Estermann for arbitrary integer n=N/2; no smallness upper bound on V is imposed. Its finite summation and decay bounds remain valid for polynomially bounded n≤P^2.37, and the integer divisor losses are still P^{o(1)} (effective fixed power margins). The same smooth truncation, layer-cake, removing q|N and small primes with O((z+1)log N) apply without change. Thus within the source F derivation the only needed numerical constraints have all been checked on the extended compact band; this is a proposed audit extension, not a citation of a theorem stated for K>2.

Sum the resulting dyadic bounds at t∈[θ,1−τ]. For fixed τ, η can be taken arbitrarily small and the smoothing/main-term slack small after fixing the parameters, before P→∞; the uniform power margin handles the O(L) blocks. A partial block can be covered by one whole adjacent admissible block, costing o(P); if needed adjust τ by a factor e.g. 1+o(1) at the cutoff, or use (4) on that one block. Letting the fixed slacks tend to zero gives the cap

    Σ_{P^θ<q≤P^(1−τ)} log q n_N(q)
      ≤ (∫_θ^(1−τ)12/(6−K−3t)dt+o(1))P.

Using the full integral to 1 as an upper bound and (4), the total top contribution is at most

    [4 log(1+3(1−θ)/(3−K))+.001+o(1)]P.                         (5)

This avoids the unjustified inference from a profile on compact subintervals of (1/2,1) straight to t=1, even on the original band.

### 3. Certified budget and prime powers through P²

Put g(K)=K−θ−4log(1+3(1−θ)/(3−K)). This function is concave on [5/3,2.37] (its derivative is 1−12(1−θ)/[(3−K)(6−K−3θ)], decreasing). Its two endpoint gaps exceed .006 and .008 respectively, as verified by the rational upper log series in the companion script. Hence g(K)>.006 throughout. Combining (5) with first-power mass below P^θ of (θ+.001+o(1))P leaves at least (.004−o(1))P outside first powers ≤P.

We also prove the following unconditional higher-power charge uniformly in this band:

    Σ_{q≤P} Σ_{b≥2} log q n_N(q^b) = o(P).                     (6)

For q^b≤P/2 with q∤N, BT bounds the count by 2P/[φ(q^b) log(P/q^b)]. The subrange q^b≤sqrt(P) is O(P/L) by the convergent series Σ_{q,b≥2} log q/φ(q^b). The subrange sqrt(P)<q^b≤P/2 is o(P) by the tail of the same effectively convergent series and log(P/q^b)≥log2. If q|N only ell=q can contribute, costing at most O(log N) per such prime, hence O(L²) altogether. For q^b>P/2 the modulus permits at most one odd prime row (two would differ by at least 2q^b>P). For q≤P^.9, charge at most log N per q, giving O(P^.9 L). For q>P^.9, b≥3 is impossible (q³>P^2.7>N); for b=2 write N−ell=u q², 1≤u≤P^(2.37−1.8)=P^.57. For fixed u, q lies between sqrt((N−P)/u) and sqrt((N−3)/u), intersect q>P^.9. The difference of squares shows its length ≤P/(u P^.9), so the number of integer q in this intersection is at most 1+P^.1/u (primality not needed). Sum over u: O(P^.57+P^.1 L) pairs, costing o(P) with log q≤L. This new cofactor count avoids the nonuniform estimate O(π(sqrt(N)) log N) when K reaches 2. In particular (6) is valid without assuming BadFamily.

All row log mass is (K+o(1))P uniformly by effective PNT and N≫P, so outside the low-fluctuation exceptions there is >.002P log mass at primes strictly >P, after (6) and the stated budget. Each row has log mass ≤2.37L, hence >.0004P/L distinct witness rows. This is an actual arithmetic consequence, not a model-family statistic.

### 4. Effective low-prime mass and uniform large sieve in arbitrary residue classes

The effective version of the pointwise first-power mass ≤sqrt(P) is ≤(.5+o(1))P. Indeed cut at Q1=L^10 and Q0=sqrt(P)/L^10; for Q1<q≤Q0 use Akbary–Hambrook Cor.1.4 (1.3) with x=P and least prime factor=q>Q1. Its error bound is O((P/L^10+sqrt(P)Q0+P^(2/3)Q0^(1/2)+P^(5/6)L)L^(9/2))=o(P/L), hence log-weighted error o(P). The q≤Q1 and Q0<q≤sqrt(P) bands cost O(P log L/L) by BT/Mertens. Primes dividing N cost O(log N). Effective Mertens gives the middle expected mass (θ−.5+o(1))P from Σ log q/q.

For the fluctuating first powers sqrt(P)<q≤P^θ remove primes dividing D. There are ≤94 such primes for D≤P^47, their n_N(q)≤P/q+1, so removing their entire weighted fluctuation costs O(sqrt(P)L)=o(P), uniformly. Every remaining reduced Fourier fraction a/q stays distinct and reduced after multiplication by lcm(D,2), the progression step. For a dyad R<q≤2R the row-scale additive large sieve gives squared coefficient norm O(PL), since R≫sqrt(P) and weights log q/q. Split the second sieve into all q≤sqrt(H) combined (total energy O(PL²) and spacing ≥1/H), and high dyads where the second norm is O(sqrt(PL)R), summed geometrically. The total squared norm on the progression is

    ≪ H P L² + P^(2θ) P L.

Chebyshev at fixed tolerance, e.g. .0005P, absorbs all uniform o(P) including deleted factors into the remaining .0005P and yields (1). For a rank p~P over the whole band H≪P^1.37, so H L²/P≪P^.37 L², smaller than P^.816 L. On a full dyadic interval with X≥P²/2 and D≤P^1.15 we have H≫P^.85 and the exceptional proportion is O(L²/P+P^(−.034)L). No restriction on actual j other than parity compatibility; the spacing argument is valid after the deletion.

### 5. All remaining bounded high heights via repetition mass

For 2.37≤K≤47 use θ_hi=1−d0. Equation (4) with τ=d0 says the first-power mass above P^θ_hi is ≤(1+o(1))P, and the same effective first-power/large-sieve argument bounds first-power mass below it by (θ_hi+.001+o(1))P outside the corresponding exceptions. To use this at high K where (6) is not established, apply the exact repetition valuation
    log B=Σ_{q,b≥1} log q (n_N(q^b)−1)_+, B=product M_ell/lcm M_ell.
Higher-power terms are o(P) by the BT proof above restricted to q^b≤P/2 (larger terms vanish identically). Thus log B≤(2.002+o(1))P outside exceptions, regardless of smoothness. In a BadFamily every prime factor of the LCM is ≤P. For every fixed T0>1 the number of present primes above P/T0 is o(P/L) by (3); below P/T0 it is at most π(P/T0)∼P/(T0 L). Each prime power in the LCM has log at most 47L. Therefore log lcm/P≤47/T0+o(1); choose T0 large before P and obtain log lcm=o(P) uniformly. Since log product=(K+o(1))P, BadFamily forces log B=(K+o(1))P≥(2.37−o(1))P. Contradiction outside the exceptional set, giving (2). This does not require a new upper bound on all prime powers for K>2.37.

In dyadic blocks fully in the upper band with compatible D≤P^1.3, H≫P^1.07, so the relative exception bound tends to zero even with θ_hi very near 1. This is a complementary-band result about actual BadFamilies, not a new absolute upper cutoff or pointwise exclusion of every height.

### 6. Verification

The Python script checks exact rational margins at both g endpoints, the uniform phase saving and factorable exponent inequalities, and the elementary q² cofactor-counting inequality on 27,360 finite integer examples. Lean source (not locally compiled: no executable) supplies elementary rational and witness-budget certificates only. The analytic input theorems and their extension are not formalized.

## First unsupported estimate / gaps

The newly extended F block proof for K>2 and uniform top endpoint capping require independent audit of the source reciprocal-phase and factorable proofs, including their effective constants. No new cancellation hypothesis was inserted. The thresholds from choosing tiny d0, τ, η and fixed residue tolerances are extremely large and no explicit P0 is computed. Most importantly, the exceptional set still may contain a particular BadFamily. Bounds remain conditional on the analytic source arguments (not on EH) and do not provide a uniform pointwise Ω saving; the bands K<5/3 and >47 aren't addressed here.

## Quantitative gain (or quantified obstruction)

The earlier .822/.8209 actual-family exceptional estimate was restricted to K<2−ε. The proposed effective .816 rank-class bound now crosses the quadratic height all the way to 2.37 with actual >P prime witnesses. The arbitrary-congruence argument handles extra moduli ≤P^.15 in dyadic blocks at and above P², and the repetition variant covers all the higher bounded band up to 47 with density-one in every compatible class mod ≤P^1.3. The statistic-family bounds .5304 from PR #63 are not conflated with these actual-family bounds.

## Next action

Independently audit the extension of F past K=2 and the mixed phase cap (3). Then attack the exceptional heights with a pointwise estimate rather than interpreting these class-density statements as closure. No paid API reruns, no main edit.

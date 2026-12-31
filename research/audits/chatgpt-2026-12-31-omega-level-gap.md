# Lemma Ω — an enlarged factorial-simplex obstruction and a sufficient weighted prime-modulus target

- **Author (lane):** ChatGPT, independent analytic/number-theory lane for PI Idriss Olivier Bado. Separate from the Mur II deficit closure and from the paid sprint lanes.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main `715bb7ab8e082dc8b60a26aa5834bc80c33babf2`.
- **Source commits:** `919c5493060d11137aaa5b6a784070420e7f9a5d` (PD saturation), `a34197046a248dc80f67abe679416f5fb7d208c0` (marked transfer), `8cdaa30a47d8b585673503802ad8ccc98da01c1e` (balanced marked caps), [PD split-anchor audit](https://github.com/paulbado/Goldbachproof/blob/2fb743b32c4f2c4ee040dd531d2d5bb49b5e9c28/research/audits/chatgpt-2026-12-31-wall-II-PD-split-anchor.md) (positive sub-threshold pairs; sprint branch tip read `2fb743b32c4f2c4ee040dd531d2d5bb49b5e9c28`), plus main's audited H++ in [§9 of docs/hooley-large-residue.md at 6ecb2d8](https://github.com/paulbado/Goldbachproof/blob/6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a/docs/hooley-large-residue.md); endpoint argument from #121, 29 December coarse-quadratic note.
- **Task ID:** issue #1 / Lemma Ω / large-modulus-residue range.
- **Status:** (A) exact full-row partition countermodel to an explicitly strengthened limiting factorial-plus-envelope interface; (B) conditional sufficient scalar analytic target over the full height band, with an endpoint error audit. No assertion of an arithmetic counterexample, nor of the new prime-modulus bound itself.
- **Assumptions/dependencies:** part A only the elementary PD factorial identity proved in 919c549. For B the audited H++ and elementary two-form Selberg switch, PNT, classical BV/Mertens for the meaning of the target. No EH, fixed-shift extrapolation, or hypothesis on an actual bad family is silently used.
- **Bibliographic proof audit:** Bharadwaj–Rodgers, *Large prime factors of well-distributed sequences*, [published text](https://doi.org/10.4153/S0008439526101982), §1.3 Lemma 8, Eqs. (6)–(7), §2 proof (distinct marks, repeated factors, then divisibility remainders). Their factorial law concerns a well-distributed sequence normalized by log n, with support in the strict simplex sum<σ; Theorem 7 requires level 1. Proposition 2 treats FIXED shifts, not moving N. Theorem 7 cannot be invoked here. Banks–Shparlinski, *On values taken by the largest prime factor of shifted primes*, [primary PDF](https://archive.austms.org.au/Publ/JAustMS/V82P1/pdf/c119.pdf#page=5), Lemma 2.1, p. 137 (indexed primary-page extraction inspected; full direct PDF inaccessible): the almost-all prime-modulus constants through 17/32 have an implied exceptional bound depending on a fixed shift a. This is not a maximum-residue estimate for a growing reflected target N. Also Wu, [J. Aust. Math. Soc. 107 (2019), 133–144](https://doi.org/10.1017/S144678871800023X), Theorem 1.1, same fixed-shift restriction, different q/p height relation. Wu's Proposition 3.2 itself is more relevant: proof via Motohashi convolution closure of the odd/even integer characteristic with the prime characteristic, giving max-residue BV through sqrt(x)/log^B x and error O_A(x/log^A x). In §4, Eq. (4.3), x is comparable to y/r and the switched intervals have length comparable to x. A reflection around growing N in our geometry instead gives x≈N/r, interval length P/r; the same theorem gives remainder O_A(N/(r log^A N)), not o(P/r): the ratio of these scales is N/(P log^A N)≥P^(2/3)/log^A N, diverging. Thus even this genuinely maximum-residue convolution estimate cannot be used on our full short interval without new error control. These sources do not supply the target in B. We derive the new law and bridge directly.

- **Companion:** [exact verifier and arithmetic diagnostic script, commit da466d5e9ef772463eaf04e9e73d449230bf71ae](https://github.com/paulbado/Goldbachproof/commit/da466d5e9ef772463eaf04e9e73d449230bf71ae).

## Statement

Let P→∞, N even, K=log_P N, 5/3≤K≤2−ε for fixed ε>0, m=π(P)−1, and n_N(q)=#{odd prime ell≤P: q|N−ell}. The desired Ω upper bound is

    sum_(sqrt(P)<q≤P, q prime) log q n_N(q) ≤ (K−.5−η)P           (Ω)

with a fixed positive η (and an appropriate eventual threshold). The arithmetic bound is unproved. Two new precise conclusions:

A. In the critical band 5/3≤K≤42/25, an explicit partition law with all parts ≤1 and high log mass K−.5 satisfies the entire factorial hierarchy on the *larger* simplex sum x_i<23/30=.766666..., as well as the MV/H++, MIX relative pair cap 10000/799, marked residual and switched-slab upper envelopes of 919c549/a341970. The earlier guaranteed larger simplex was sum<K−1≤.68. A variant at level 1533/2000=.7665 meets even the stronger relative pair coefficient 20000/1599 globally. Both are one common law per K, not independently assigned marginal distributions.

B. Across the full K band it is sufficient to prove the following **single one-sided prime-modulus weighted estimate** (no composite modulus distribution is needed in this bridge):

    sum_(sqrt(P)<q≤P^(911/1000), q prime) log q n_N(q)
       ≤ (411/1000 + 1/1000 + o_ε(1))P,                        (R911)

uniformly in moving N. It would imply Ω with η=1/500=.002 for all sufficiently large P depending on ε and the estimate. The .001 slack means this is weaker than an asymptotic with exact leading coefficient .411; no claim that R911 is currently available.

## Proof or derivation

### A. Tilted hidden anchor; full factorial agreement

For a=23/30 or a=1533/2000, set b=K−a, d=b−a=K−2a, λ=1/68. Draw T on [a,b] with probability density

    g(t) = (1/d) [1+λ(2 (t−a)/d−1)],

zero outside. Independently form a PD(1) stick of mass C=K−T (uniform stick-breaking at every step), and take all its parts together with T. Since d>0, g≥0 and integrates to 1. Both T and C are in [a,b]⊂(.5,1); all parts sum to K, every part ≤b<1, at most two exceed .5 (at most one from C). Ties have probability zero. The stick's remaining mass tends to zero almost surely, since its expected mass after j breaks is C 2^(−j).

The ordered distinct factorial density of the PD stick of size c is R_k(c;x)=1_(x_i>0,sum x_i<c)/prod x_i, as proved in 919c549 (or Eqs. (6)–(7) of the published paper for c=1, then scale). On the open simplex sum x_i<a, no marked part can be the anchor T, and C≥a means the support restriction on R_k is inactive. The partition law therefore has exact density 1/prod x_i on this entire simplex, at EVERY order. This implies for 0≤z≤.5 an expected small-log sum z, by integration and monotone convergence as the positive lower cutoff decreases to zero. Thus expected high-log sum is exactly K−.5. This is not an arbitrary choice of a one-row small-log total; the law preserves the entire point process on all strict tests at the stated level.

### A2. High-single bounds

For .5<t<1 the logarithm-weighted single density is

    F(t)=t g(t)+Pr(C>t).

It equals 1 below a and 0 above b. On [a,b] put x=(t−a)/d, G(y)=∫_a^y g(v)dv. Then Pr(C>t)=G(K−t)=1−x−λ x(1−x). Direct expansion gives

    F(t)=b/d + λ[(a/d)(2x−1)+3x²−2x].                           (1)

Pointwise derivative in x is λ(2a/d+6x−2), bounded above by λ(2a/d+4). For either parameter a and the whole K interval, use d≥2/15, a≤23/30, d≤3/20, t≥1533/2000, and K≥5/3. Consequently F'_x≤31/136<1/4 while [12/(5−K−2t)]'_x =24d/(5−K−2t)²≥24*(2/15)/(11/6)²>9/10. It thus suffices to compare at x=0. Formula F(a)=(b−λa)/d=1+(1−λ)a/d is decreasing in K; 12/(5−K−2a) is increasing. At K=5/3 with a=23/30 the margin equals 1/816; for a=1533/2000 the margin >.015. Both rational checks are in the companion script. Therefore F(t)≤12/(5−K−2t) throughout [a,b]; below a use F=1 and H++≥36/7. Also F(t)≤(b/d)(1+λ)≤(27/4)(69/68)<7≤2/(1−t) on [a,b] (indeed t≥1533/2000 makes RHS>8.5). Below a MV is ≥4. This verifies the literal density upper envelopes, not an inferred high-single independence statement.

### A3. Pair and residual caps

For sorted high pairs .5<u<t<1 with u+t<K, only the anchor and one stick mark can appear. Their unordered pair density is

    H(u,t)=[u g(u)+t g(t)]/(u t).                              (2)

The condition that one of the two marks is the anchor is already encoded in g. To bound the relative density, observe h(t)=t g(t) is increasing and convex on [a,b] (quadratic with positive leading coefficient). If only one argument belongs to [a,b], its contribution ≤h(b)=(b/d)(1+λ). If both belong and u+t<K, increasing one or both until their total equals K only increases the sum. The function h(v)+h(K−v) is convex on [a,b], hence maximum at a,b. Thus the global relative pair bound is

    max{h(b),h(a)+h(b)} = K/d+λ.

It is decreasing in K, with upper 851/68≈12.514706 for a=23/30, strictly below 10000/799. For a=1533/2000 the upper is 340401/27268≈12.483534, strictly below 20000/1599. Both variants also obey the larger 4000/119 cap where used in subsequent I-band audits. In all cases any local strip s=u+t≤1.414 lies below 2a, so only one argument can belong to the anchor interval and the stronger bound h(b)<7 holds there. This is a pair density bound, not a claim about a new arithmetic distribution theorem.

Let s=u+t, w=K−s. A pair is unique in each row; s≥a+.5>K−.5 in this band. Its sum-density can be written by designating the anchor:

    D_K(s)=1_(s<K) ∫ g(v)1_(s−v>.5) dv/(s−v) ≤2.

Consequently D_K(s) lies below the entire switched envelope 2/(s+.5−K)≥4. In the balanced I-strip 1.295≤s≤1.364 it also lies below the scalar cap 2/(.5−w)−1.96830 of 8cdaa30 (lower bound >8.16); and for the broader 1.291≤s≤1.414 its weighted pair mass is ≤2*1.414*(1.414−1.291)<.348. Given the anchor and stick mark, the remaining stick's distinct factorial density is exactly R_k(w;z), by taking the joint (k+1)-factor formula and dividing by the first indicator density. It is independent of which argument was the designated anchor. Above every positive cutoff the number of marks is bounded; finite joint probability generating functions of counts recover the distribution from its factorial moments exactly. Hence the entire conditional residual law is PD(w), and the marked joint envelope follows by multiplying (2) by R_k(w;z). On any nonnegative residual-shape test the law is dominated by the scalar D_K(s)≤2 times this PD(w) reference measure. This does not presume that all proposed analytic marked envelopes have already been established for actual rows.

Observation: the improvement over 919c549 is not simply another law on the same BV simplex. It now agrees with every factorial test through fixed level .7665 (or .7666 with the original pair cap), even exceeding the ordinary fixed-residue beyond-BV levels in the cited classical source. It is an obstruction even to hypothetical improvements that supplied only such divisibility correlations, with the specified unchanged upper bounds. The prior split-anchor model also has positive high pairs below K−1; this new law does not assert that feature and does not refute any such newly proved arithmetic lower bound. It does NOT assert arbitrary all-row deficit cones, the full current Mur II V-statistic, or congruence geometry.

### B1. Endpoint tail integration, full K band

The audited H++ dyadic bound in §9 gives on compact t intervals of (.5,1) the log-weighted density upper C_K(t)=12/(5−K−2t), with uniform strict power margins for K∈[5/3,2−ε]. For t in a fixed compact [θ,1−ξ], partition the compact (K,t) rectangle into finitely many smaller closed rectangles. On each choose a λ below the infimum of its allowable level by a fixed positive slack, so the diagonal and off-diagonal errors have uniform power margins. Sum dyads (partial endpoint dyads can be charged whole), weighted by log 2/log P and the appropriate finite-rectangle constant 2/λ. First let P→∞ at fixed mesh and slack, then let both go to zero. Continuity and positivity of the allowable level on the compact set give the integral with *the actual K* uniformly, rather than a single worst-height bound over the whole compact interval. There is no automatic uniform error at t=1. We extend the prior endpoint switch (previously used at K≤7/4) by choosing the sieve exponent in terms of ε.

Take 0<ξ≤ε/8, z=P^(ε/8). For q>P^(1−ξ), q divides N−ell and write v=(N−ell)/q. Thus A=(N−P)/P−1 < v ≤ B=N/P^(1−ξ). Remove ell≤z or ell|N, costing O(z+log N) labels; each has at most 3 high factors, trivially. For the rest gcd(v,N)=1 and each q must be prime and N−vq prime >z in an interval in q of length P/v. The finite dimension-two Selberg square over odd prime sieve moduli p≤z has two roots except p|vN, when exactly one; there is no identically zero form. The standard finite argument used in #121 coarse-quadratic (weights bounded by 3^omega(d), denominator lower ≫log²z * φ(N)/N * φ(v)/v) gives, for fixed v,

    #q ≪_ε P/(v log² P) [N/φ(N)] [v/φ(v)]
           + O(z²(1+log P)^10).

For completeness the denominator bound is preserved under the variable exceptional prime set: let g₂(p)=2/(p−2), g₁(p)=1/(p−1) and G₂(z)=sum_(d≤z odd squarefree) prod_(p|d)g₂(p). Expanding g₂(p)=g₁(p)+(g₂−g₁)(p) at each exceptional prime shows G₂(z)≤G(z) prod_(p|vN,p>2)(1+g₂(p)−g₁(p)); dropping the disjointness restrictions in this nonnegative expansion only increases its upper bound. The local factor times (1−1/p) equals 1+2/(p(p−2)), so its product is ≪(v/φ(v))(N/φ(N)). And G₂(z)≥sum_(d≤z odd squarefree)2^ω(d)/d≫log²z: the Dirichlet series of odd squarefree 2^ω(d) is ζ(s)² times an Euler product absolutely convergent for Re s>1/2, positive at s=1 (local factors (1+2p^(−s))(1−p^(−s))² for odd p). Expanding that convergent product and using sum_(n≤x)τ(n)/n=(log²x)/2+O(log x) gives the asserted lower bound. The finite remainder uses the trivial O(2^ω(d)) CRT interval error for p-products d≤z², as in the cited square proof. The power saving after summing errors is explicit: B z²≤P^(K−1+ξ+ε/4)≤P^(1−5ε/8). Prime 2 is excluded in the sieve and its constant harmless. The implicit constant may depend on ε, but not N,ξ,v.

For the main sum, put c_N=φ(N)/N. Inclusion-exclusion gives uniformly for a≥1

    sum_(a<v≤b,(v,N)=1) 1/v = c_N log(b/a)+O(2^ω(N)/a).

Expand v/φ(v)=sum_(d|v) μ²(d)/φ(d) and split d at sqrt(A). For d≤sqrt(A), use the preceding formula with endpoints A/d,B/d and (d,N)=1. Its error is ≪2^ω(N)/A * sum_(d≤sqrt(A))1/φ(d)=P^(−1/3+o(1)) since A≥P^(2/3)/2. For larger d use the harmonic bound O(1+log B) and the absolutely convergent tail sum 1/(d φ(d)) = O(A^(−1/2+o(1))). As c_N=P^(−o(1)) and log(B/A)=ξ log P+o(1), this yields

    [N/φ(N)] sum_(A<v≤B,(v,N)=1) 1/φ(v) ≪ ξ log P + o(1).

Hence the endpoint log-weighted incidence mass divided by m log P is O_ε(ξ)+o_ε(1), uniformly in moving N. Sending ξ down to zero after the P-limit proves the uniform upper bound

    (1/P) sum_(P^θ<q≤P) log q n_N(q)
         ≤ ∫_θ^1 C_K(t)dt + o_ε(1)
         = 6 log[(5−K−2θ)/(3−K)] + o_ε(1).                   (3)

This implication depends on the existing H++ result, not a new claimed prime distribution theorem. It concerns all real admissible heights, includes the endpoint q=P, and gives no explicit effective P0.

### B2. Rational sufficiency margin

Write θ=911/1000 and define G(K)=K−θ−6 log[(5−K−2θ)/(3−K)]. Its derivative is

    G'(K)=1−12(1−θ)/[(3−K)(5−K−2θ)]
          ≥1−12(1−θ)/(3−2θ)>0

for 5/3≤K≤2. Thus the least gap is at K=5/3. The ratio there is 2267/2000=1+267/2000. Alternating Taylor at this argument gives log(1+x)≤x−x²/2+x³/3, and hence

    G(5/3) ≥ 40498511/12000000000 > .0033748.

Add (R911) and (3). The margin is at least .0033748−.001+o(1)>.002 for large P; this is precisely (Ω) with η=.002. The full expected low-log normalization under a genuine BV hierarchy through .911 would imply R911 by its FIRST weighted moment, but this much stronger hierarchy is not needed. More directly only an upper bound on the one signed weighted discrepancy from .411 is requested, and that is not provided by unrestricted mean-square estimates averaging over N or fixed a beyond-BV theorems. At θ=.910 the scalar H++ criterion does not certify closure: direct exact log lower bounds show G(5/3)<−.003. Thus the numeric cutoff is not arbitrarily chosen.

## First unsupported estimate / gaps

(R911) (or an equal-strength weighted combination with tail improvement) is the first unsupported analytic input of B. It is a demanding moving-large-residue bound on prime moduli P^.5…P^.911, not merely a 0.911 level for a fixed shifted-prime sequence, and no use of Hughes Theorem 12 or a fixed-shift prime theorem transfers it. Part A proves that all-order divisibility information through .7665 plus the specified unchanged envelopes cannot enforce Ω even in the critical short band. It delineates the missing information instead of claiming all current joint high/low constraints hold. The classical BV strict simplex extends only to .5 in our P-normalization; none of the hypothetical stronger simplices has been established here. Neither Mur II nor Goldbach is closed. No actual common integer rows, fixed-height CRT incidence, arithmetic realization, complete current deficit cones, or explicit effective P0 is asserted.

## Quantitative gain / obstruction and next action

New lower obstruction level >.7665 with the stated upper caps; sufficient one-sided weighted level .911 with .001 error slack and >.002 final Ω margin throughout [5/3,2−ε]. The interval between these levels is a genuine remaining resource gap, not a proved optimum. Priority: investigate weighted prime moduli in the missing interval, distinguishing genuinely uniform moving-N estimates from fixed residue and mean-over-N assertions; any new larger level or profile gain must be evaluated against the explicit gap integral. Independently, strengthen a joint arithmetic constraint not implied by the abstract enlarged simplex. Companion script uses exact rational inequalities, 18,017 exact sampled single/pair checks per anchor (zero violations), and seeded PD diagnostics for factorial moments (diagnostics only). In 60,000 model rows per anchor the small weighted masses were .500393 and .501015 against exact .5, and the pair tests on [.27,.30]×[.38,.42] gave .01125 and .010533 against the exact .010545. As a separate finite *arithmetic* check the script tested 164 even N per P, at four starting heights K=5/3,1.68,1.75,1.9 with offsets in [0,P]. The largest finite value of the left side of R911 divided by P was .519064 (P=997), .502069 (P=5003), .474025 (P=20011), .463490 (P=100003); respectively 119,163,164,164 of 164 values exceeded .412. These are explicit failures of the leading-only bound at small P, **not** counterexamples to the little-o assertion or evidence of a uniform threshold. The largest tested N was about 3.16 billion; all counts computed by exact prime sieve, with log weights floating for diagnostics only. Lean and lake not executable in this session; no Lean certification. No paid API calls, reruns, workflow/budget changes, main edits or merges.

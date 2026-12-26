# Mur II. A three-factor obstruction to packing and a proposed .951 anchor bound

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, deterministic witness scarcity and joint deficits
- **Status:** proposal for independent audit. Two separate bounds. The stronger one uses a new extension of the triple sieve. No closure of Wall II.
- **Assumptions:** PNT and partial summation, [Akbary–Hambrook Corollary 1.4 (1.3)](https://arxiv.org/pdf/1309.2730#page=3), elementary Selberg squares as in [#77 §1](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md). For the second bound only, the Fourier, character and prime polynomial estimates in the references below including [Heath-Brown, A New k-th Derivative Estimate, Theorem 1](https://arxiv.org/pdf/1601.04493).
- **Dependencies:** [#103 §§2,3,5](https://github.com/paulbado/Goldbachproof/blob/2dd5034d4d90361faab10eda7dc6d44ebf17d7bd/research/proposals/chatgpt-2026-12-26-packing.md) for small factors and grid extraction. The extended column depends on [#89 §§1–5](https://github.com/paulbado/Goldbachproof/blob/28363176ce797a4db33c9603607526f7e159be67/research/proposals/chatgpt-2026-12-23-wide-triple.md), [#87 §§1–6](https://github.com/paulbado/Goldbachproof/blob/954a0567bbbff48240d7add18974d7a9acacfc64/research/proposals/chatgpt-2026-12-23-triple-sieve.md) and [#75 §§2–5](https://github.com/paulbado/Goldbachproof/blob/e07b7dd149c037385aa99dbb774ceed12b1b4c73/research/proposals/chatgpt-2026-12-23-full-pair.md). These are research proposals. The extension is argued in §4, not implied by the stated domain of #89.

## Statement

P tends to infinity through primes, L=log P, N is even and K=log N/L. Use the rows N-l for odd prime labels l<=P. V counts rows with any prime factor above P. Put h=.999999 and let A count distinct labels belonging to at least one grid

    N-l_ij = x_i y_j,    dimensions floor(.020 L/log L) and floor(P^.055).

All labels in a grid are distinct. Every row there is deficient in the original family (every prime power is shared). All axis entries lie in [(N-P)/P^h,P^h], each has a prime factor above P^.099, and no such prime divides different entries across either list or within one list. Neither a prime axis nor a lower mark S is required. The capacity h is slightly larger than .99999 in #104.

At every height with 5/3<=K<=B and V L/P<=.005, the proposed strict lower bounds on A L/P for sufficiently large P are

| B | direct bound | with the extended triple sieve |
|---|---:|---:|
| 1.667 | .395 | .951 |
| 1.670 | .383 | .930 |
| 1.690 | .301 | .789 |
| 1.710 | .215 | .640 |
| 12/7 | .196 | .607 |
| 1.730 | .125 | .481 |

More generally each bound increases by .005 minus the actual normalized witness count. There is no exceptional set of heights in either argument.

## Proof or derivation

### 1. A finite obstruction and its first-moment cost

Measure a factor by its log base P, with multiplicity. For each upper endpoint B write

    r=2h-B,   v0=B-h,   a=B-4/3+.00001.

A row with all factors <=h in these units is packable if the factors can be allocated to two groups with sums <=h. Any one item >=v0 solves this. Items <=r can be deferred to the end. When adding such an item w to the lighter side of loads x<=y, we have 2(x+w)<=x+y+w+w<=B+r=2h. In particular **failure requires at least three items strictly in (r,v0)**. Rows with repeated prime above P^.099 cost o(P/L) by summing P/q²+1 to sqrt(N).

The normalized incidence count of primes in this interval is at most

    log(.5/r) + 2 log(v0/(1-v0)) + o(1).

Indeed through sqrt(P)/L^12 apply (1.3) with Q1=L^12 to prime moduli as in #103. Above that use an upper count (2+o(1))P/(q log(P/q)) per prime q in a reduced class. For completeness, sieve the progression indices of length Y=P/q omitting q, with Selberg support D=sqrt(Y)/L^20. The denominator sum of mu²(d)/phi(d) through D is at least log D by grouping the harmonic sum by radical, and q>D here. Counting one excluded class per lcm gives total rounding error O(D² log^10(2D)) by the square in #77. Labels <=D are added back at cost O(D). Nonreduced classes require l=q dividing N and cost o(1). Partial summation gives the integral of 2/(t(1-t)) above .5. Thus the direct packing loss is at most one third of the displayed bound.

### 2. Separating the five-factor problem

For the stronger estimate discard every row with a prime size in (r,a]. This costs at most log(a/r)+o(1) by (1.3), since a<.5. For the remaining rows each nondeferred item exceeds a. As 5a>B there are at most four. If at least three occur let z>=u>=t be the first three, with a possible fourth w, padded by zero. Since u+t>2a>B-h we have z+w<h. If u+t<=h the grouping (z,w),(u,t) works. Thus failure requires

    a < t <= u <= z,     t+u > h,     t+u+z <= K.                       (1)

The strip cannot simply be deleted from the proof. Five equal items of size .34 have total 1.70 and admit no packing, yet every pair sums to only .68.

### 3. Integrating the new region

Use §4 to bound the normalized number of triples in (1) by the integral of 4/((2-K)tuz) plus o(1). Enlarge K to B in both density and region, dropping t>a **only in the numerical integral**. The result is bounded by

    D(B) = (B-3h/2)^3 / (9(2-B)) times the sum of 1/(tuz)
           over the four vertices
    (h/2,h/2,h/2), (B/3,B/3,B/3), (h/2,h/2,B-h), (2h-B,B-h,B-h).

Indeed in coordinates (e,f,g)=(t+u-h,z-u,u-t) the nonnegative simplex satisfies 3e/2+f+g/2<=B-3h/2. The inverse Jacobian is 1/2, hence its volume in the original variables is (B-3h/2)^3/9. The reciprocal product is convex by log convexity. Its affine vertex interpolant integrates to the volume times the mean of the four values. Thus the stronger packing loss is log(a/r)+D(B)+o(1). In particular D(1.667)<.041301.

### 4. Proposed triple sieve below the square root

The input needed is the upper density of #89 (1) **on (1) here**, with no assumption that t>.5. We give the changes to that proof. This section is dispensable for the direct column. Use fixed dyadic cells, with exponents at the lower endpoints. Allow the following slack for cells meeting (1), once P is large.

    t >= K-4/3+.000009,    t+u >= .999998,    u >= .499999,
    z <= K-.999998,      S=t+u+z >= 1.499997,    beta=K-S <= .230003.

Ignore cells without tuples. The cofactor is denoted b. As in #89 first take beta>=d for fixed 0<d<=.001. Keep all parameters of #89 §1, in particular v=K-1, V=v+3 eta, eta=d/1000, v'=v+omega/10, lambda=1-K/2-d/100. The objective is its divisor-weighted level estimate (3). The sieve acts on the label. The three large prime variables retain their Lambda weights.

**Low frequencies and replacements.** The normalization, removal of labels dividing N, primitive conductor and cofactor inclusion-exclusion in #87 §1 and #89 §1 are unchanged. All primes are longer than P^.333 and exceed the sieve support. At low frequency <=P^(d/4) group one prime against the rest for large conductors. Both lengths in exponent units exceed d/4 and the hybrid last term is <=lambda+d/4-K/2<0. For small conductors use the centered cofactor and two ordinary squares as before. In the high-frequency replacement of a prime polynomial of exponent p by full Lambda, its omitted powers still have normalized supremum at most P^(lambda-p+o(1)). Both other group exponents (one prime, and one prime with b) are <=v+.000002 since any pair of prime exponents sums to at least .999998. The positive parts in the two ordinary squares thus add at most .000002 after Cauchy to the old untruncated cost. The new exponent satisfies

    2 lambda + v' - K/2 - p/2 + .000002
        <= 5/3-K-.0000025-2d/100+omega/10 < 0.

Use the same order-200 decomposition, shifts and rescaling as #89. All atoms above .05 are smooth except possibly the discrete cofactor.

**A different full-split test.** Use a full split when the atoms including the cofactor can be partitioned into two sums at least V, equivalently two sums at most H0=K-V. Otherwise place the atoms in decreasing order, always on the lighter side. All individual items are below H0. At the first failure the failed item s exceeds 2H0-K by §1. All earlier items are at least as large. They are smooth prime atoms since beta<=.230003 and 2H0-K>=.269994. There are at most six by total mass.

If five or more such items occur write A>=B1>=C>=D>=E for the first five and x for the entire remainder. Then

    A+B1+x = K-C-D-E < K-3(2H0-K) < H0.

The lack of a full split forces A+B1+x<V. Since C,D,E<=B1, this gives A+x<(4V-K)/3=K-4/3+4 eta. At least one of the three parent primes has at most one of the five atoms, so it has size <=A+x, contradicting the lower bound on t. This is the reason for the cutoff in (1).

Failure at the third item gives three smooth atoms with all pair sums >H0. Their sum exceeds 3H0/2. Pair the two smaller atoms, and put the largest with the entire residual, which has size <.231 and is smaller than the largest. Failure at the fourth item leaves one singleton A and a pair B1,C before s. Write x for the remaining size. Then A+s>H0, B1,C>=s, and x+s<A since K<2H0. Group A,s with the residual, and group B1,C together. These arguments also allow ties.

In both cases both effective lengths in #87 (4) are at most fY, for primitive conductor f and frequency scale Y. Indeed for H=log_P(fY) each smooth exponent b0 can be charged min(b0,H-b0)<=H/2. In the fourth case use

    min(A,H-A)+min(s,H-s)+x <= H-A+s+x <= H.

In the third case charge H minus the largest exponent on its side. Leave the residual direct including the cofactor. Thus the same mixed Cauchy estimate as #89 §2 costs at most w+v'-K/2<0 for f of exponent w<=lambda, retaining the cofactor multiplicity saving there. This treats every no-split case on the high dyads. For a full split and f>=P^omega the four exponents in #89 §2 remain negative since both sums are >=V and lambda+v'-K/2<0.

**Small conductors with a full split.** At high frequencies for f<=P^omega the long smooth atom treatment of #89 §3 still applies. It uses only the full split and an atom of size >=v/2+eta. Otherwise all prime atoms are shorter. For clarity, take U=1-v/4-10 eta and W=K-U. Partition the prime atoms alone as closely as possible with sums X>=Y. If Y>=V use the cofactor supremum against the two mean squares. If Y<V and X<=U use the cofactor as weight of size beta<v/2. Otherwise X>U and Y<V. All atoms on side X are >=X-Y>U-V>.05 and hence smooth. Let M be the largest. Moving M gives X-M<=Y. As in #89, if X>=W or Y+M>=W use M as weight, with other sides (X-M,K-X) or (Y,K-Y-M), respectively, both <=U.

The last case is X<W and Y+M<W. Choose a whole prime other than the parent of M with exponent p>=.499999, possible since u,z both qualify. Now p<=S-.999998, so p+M<X as W<.999998. Closest partition gives p+M<=Y. Hence M<=Y-.499999 and Y>=(X+.499999)/2>.65. Accumulate atoms on side X up to first crossing of W-Y. Their total weight exponent a0 satisfies

    W-Y <= a0 < W-Y+M <= W-.499999 < .413.

The other sides Y and K-Y-a0 are <=U and both exceed 9/16+d/3 since K-Y-a0>1-3 eta-.413. Thus #89 §4 applies without changing any active-set inequality. In detail its case (i) uses a0<=v/2+eta and the two upper bounds U. If the weight is longer, its case (ii) uses a0<=7/16-d/2 and the preceding two lower bounds. The weight is a product of smooth atoms or the original cofactor. The latter only occurs in case (i). The choice of parameters still absorbs the small conductor sum. This completes the modifications for the interior. Apply the Selberg square of #87 §5 with the same normalization to get 2/lambda.

**Short cofactor.** In #89 §5 retain the actual total J=t+u+z>=K-.002 and t>.333. For the residue triples modulo l0<=P^.002, variation through P^.01 now costs O((1+|y|)P^(-.333)) per normalized factor. Poisson nonstationarity extends to P^.30 since .333-.002>.30. Above this point put |y| comparable to P^w, w<=v+.001. As there, the largest scale gives P^(w/2-z)+P^(-w/2), and the other two together cost exponent ((w-t)_++(w-u)_+)/2. For the second term the exponent is <=max(-.15,-t/2,(v+.001-t-u)/2)<-.13. For the first it is increasing and u<=(K-t)/2<=2/3. At the top it is at most

    1.5(v+.001)-J/2-z/2 <= 1.5(v+.001)-2(K-.002)/3 < -.05.

Thus #89 (5) with saving .03 still holds. Its four-variable boundary sieve gives O(d)+o(1) in normalized count. Passing first to the limsup and then d down to zero gives the claimed density for (1). Fixed simplex boundaries have volume zero, so the same upper integral applies to limiting cells, including along sequences of varying K by compactness. The arguments in this section rely on the inherited hybrid and sieve lemmas, including their uniformity in the shifts and character conductors. No further distribution of prime labels is assumed.

### 5. From packing to deficient anchors

Delete witnesses and rows with a factor in (P^h,P]. By #77 §1 and #103 (2) the latter cost in normalized count is at most

    T(B) = 8/h (1/(1+h-B) - 1/(2-B)) + o(1).

Each remaining nondeficient row uses a distinct prime base <=P^h at its unique strict maximum, costing o(1). By #103 §3 a packed factor >=(N-P)/P^h made entirely of primes <=P^.099 costs at most .000541+o(1) in row count. Indeed 5/3-h>.666 and the fifth ordered distinct moment through .099 has modulus exponent .495, giving ratio .099^5 divided by the product of .666-i(.099) for i=0,...,4. As before delete large squares.

Assign any eligible split to each surviving packable row. The extraction of #103 §5 works for h fixed below one. Both bin sizes grow at least as a constant times P^(1-h), their product is comparable to P²/N and their maximum is at least a constant times P^.135. In any positive normalized subset a bin has density >>L^(-2). Counting conflict-free stars with floor(.020 L/log L) leaves a common neighborhood from which greedy removal gives at least P^(.099-.040-o(1)) independent entries. This exceeds the required P^.055. Applying this to the set of unused rows loses only o(1) in normalized count. This step need not preserve any particular mark of #104 or #105.

Subtract from 1 the normalized witness count, T(B), .000541 and the packing loss from §1 or §3. The companion script verifies the strict margins using rationals. The bound is asymptotic. In particular the small gap 1-h makes it inappropriate to infer a feasible numerical threshold.

## First unsupported estimate / gaps

Independent review is needed for §4 and the inherited hybrid estimates. Even granting that extension, the first missing closing estimate here is an upper bound on actual grid participation at the same height. For example at B=1.667 a universal bound A L/P<=.951 with exactly these dimensions and capacity, or one valid for a first failure, would suffice asymptotically in that interval. The .110 control in [#105](https://github.com/paulbado/Goldbachproof/pull/105) does not address so large a threshold. Nor does the mere presence of many grids imply any contradiction.

## Quantitative gain (or quantified obstruction)

At B=1.69 the two proposed thresholds are .301 and .789 compared with .1099 in [#104](https://github.com/paulbado/Goldbachproof/pull/104), with the stated relaxation in capacity. The direct column uses neither the triple extension nor the hybrid lemmas. The companion enumerates 439368 partitions, of which 66 fail to pack, and tests the no-split inequalities and the five-item obstruction. The Lean file isolates finite packing and exponent lemmas only.

## Next action

Compare with a cofactor-conditioned upper bound on grid participation in the near-saturation range. In particular any upper test must respect that the split may be chosen separately for each row. A single prescribed split or prime axis need not recover the counted labels.

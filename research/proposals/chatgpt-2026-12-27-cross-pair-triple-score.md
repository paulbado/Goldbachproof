# Wall II / removing (2,5) from the seven-factor alternative by a cross-pair weight

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado, fixed multiplier, PR #139
- **Date:** 2026-12-27
- **Base commit:** main `6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a`. Research source `5e2b4516401bb0f87947b3fcce33f70855809d00`. New certificate `5bcd540e3a0205b9d309ab772e0cd41656083222`.
- **Task ID:** issue #1 / Wall II / joint small factors, multiplicities and the two degree splits
- **Status:** proposal for an unconditional asymptotic partial theorem. Independent review pending, including the earlier switched upper bound. No effective starting height.
- **Assumptions:** Same classical inputs as the two source notes below. Diamond–Halberstam, *A Higher-Dimensional Sieve Method*, Theorem 9.1 and Ch. 6, [Franze–Kao §4, (19)–(23)](https://arxiv.org/pdf/1812.11280#page=5), [Franze Table 1](https://arxiv.org/pdf/1012.3809#page=2) for the input 4.265<=beta_2<=4.267. Mertens' prime reciprocal and product theorems, Bombieri–Vinogradov for primes at fixed exponent below 1/2 with arbitrary log saving, and the elementary character large-sieve argument of the switch note §2. Neither the hypothetical level .562 nor the proposed joint count .248 B is assumed.
- **Dependencies:** [Switched semiprime estimate §§1–5](chatgpt-2026-12-27-semiprime-switch.md), [DHR bounds and arithmetic errors §§1–3](chatgpt-2026-12-27-dhr-joint-band-population.md), [new verifier](../scripts/chatgpt_cross_pair_triple_score.py) importing both earlier certificates.

## Statement

Fix an odd prime m. Uniformly in even X<=N<2X with m not dividing N and either 3 dividing N or m not congruent to 2 mod 3, take

    H=floor(X/log^3 X),   H/2<ell<=H prime,   ell=N mod m,
    q=(N-ell)/m,    r=N-q,    z=(2X)^(1/18).

Let E be the labels with ell*q*r squarefree and every prime divisor of qr at least z. Write

    B = ((li(H)-li(H/2))/phi(m)) V_N(z),
    V_N(z) = product over p<z of (1-g(p)),

where g(m)=2/m and for p different from m, g(p) is the number of distinct nonzero residues among N and (1-m)N modulo p divided by p-1. Write k=Omega(qr), let L count rows of E with k<=6 and J count rows of E with unordered degrees (Omega(q),Omega(r))=(3,4).

**Claim.** For all sufficiently large X depending on m,

    (48/19) L + (15/19) J >= .02618 B.                            (1)

In particular L+J >= .0103 B. If L=0 then J >= .033 B. The bound counts labels, regardless of how many divisor pairs they carry. Configurations (2,5) may still exist, but are no longer an alternative in the positive population. This proves the intermediate conclusion sought in the preceding note by a different sufficient condition. It does not show that .248 B rows have small factors on both sides.

## Proof or derivation

### 1. Choice of the score

Use x=.38, tau=52/19, b=4/19 and lambda=.0041. For a prime factor write t=log p/log X. Mark all factors with t<=.14. Let i,j be the mark counts on q,r respectively, n=i+j. On the marked interval put

    d(t)=(.12-t)/.38,
    K(t,u)=min(.17, b/2+d(t), b/2+d(u), b/4+(d(t)+d(u))/2).

Here d>=-1/19, so K>=0. It is nonincreasing in each variable. Define

    W = sum over p|qr of (1-t/.38)_+,
    S = tau-W,
    P = sum over marked p|q and marked v|r of K(t_p,t_v),
    R = S + P - lambda binom(n,3).

The construction uses the cost of a small factor inside W. Each marked coordinate costs 13/19+d(t) >= 12/19. A side of degree a costs at least a-50/19-O_m(1/log X), since each side is at most 2X. Globally S<=8-k exactly since qr<X^2. In the following pointwise bounds an additive O_m(1/log X) from side sizes is understood. It contributes o(B) after summation by the upper bound for E.

### 2. Pointwise majorization

For a (2,5) row only, put t_* equal to the smaller exponent on the two-factor side capped at .5. Put

    w(t)=max(0,min(7/19,(t-.24)/.38)),
    D = (w(t_*)-b)_+ on (2,5) rows and 0 otherwise.

We show, with the indicated uniform error,

    R <= b + D + (tau-b) 1_{k<=6} + (1-b) 1_{(3,4)}.               (2)

**No cross pair.** If ij=0 then R<=S. For k>=8 this is nonpositive. At k=7 the (1,6) split costs at least 6-50/19 on the six-factor side, so S<0. For (2,5), combining the five-factor cost with the smaller semiprime factor gives S<=w(t_*), as in the switch note §1. The other cases follow from S<=min(tau,8-k).

**At least five marks.** Relabel so 1<=i<=j. Let U and V denote the sums of d on these two sides. A convex combination with coefficient a=2/j on the last term in K and 1-a on .17 gives

    P <= ij[(1-a)*.17 + a*b/4] + U + (i/j)V.

Since W>=13n/19+U+V and V>=-j/19, this cancels U and costs at most (j-i)/19 for the remaining V term. Also P<=.17ij and S<=8-n. Therefore R is bounded by

    min(8-n+.17ij,
        tau-13n/19+ij[(1-a)*.17+a*b/4]+(j-i)/19)
         - .0041 binom(n,3) <= b.                                 (3)

The last scalar inequality is checked with rational arithmetic for every 5<=n<=36 and 1<=i<=floor(n/2), j=n-i. This exhausts the possibilities since z^18=2X and each side is smaller than 2X. No probabilistic assertion enters this step.

**Two to four marks, both sides marked.** Throughout, P<=.17ij<=.68. If k<=6, W>=24/19>P gives R<=tau. Consider the other possibilities.

- If a side has degree at least five, its cost is at least 45/19. One mark opposite gives S<=-5/19. For ij<=2 this suffices. For i=j=2 the opposite cost is at least 24/19, so S<=-17/19. For counts 1 and 3, if the three marks are opposite the high-degree side the same argument applies. Otherwise let u be the lone opposite mark. If u<=.12 then S<=-6/19 and P<=.51. If u>.12 then P<=3b/2 by the singleton term of K. Both bounds give R<=b.
- If k>=8 with neither side of degree five or more, both degrees are four. Each side costs at least 26/19. A side with two marks additionally costs at least the sum of their d values above this baseline, even if that sum is negative. With two marks opposite one the two terms b/2+d(t) give P<=b plus this same sum. With two opposite two the affine term b/4+(d(t)+d(u))/2 gives P<=b+U+V. A side with three marks already costs at least 36/19, sufficient against P<=.51. With one each, P<=.17<b.
- The remaining k=7 case is (3,4). The side baselines are 7/19 and 26/19, giving S<=1. Two or more marks on the degree-three side add at least 17/19 above its baseline, exceeding P. With exactly one, the extra cost is at least 5/19. This absorbs one pair. Against two marks on the degree-four side use P<=b plus the sum of their d values, and 5/19>b. Against three use their additional cost of at least 10/19. Thus R<=1.

This proves (2). The correction in (3) is important. For example take two lists of 17 distinct exponents each within .0001 of 1/17, each summing to one, as specified in the verifier. All cross terms equal .17. Then S+P=-26+289*.17=23.13, violating (2) without the cubic term. This is a profile counterexample to deleting that correction, not an arithmetic counterexample.

### 3. Lower cross pairs and upper triples at the same height

Use delta=.49999, T=4500, and bins (a/T,(a+1)/T] for 250<=a<630. The endpoints are 1/18 and .14. Restrict every forced prime to be at least z and coprime to Nm(m-1). The first-bin shift removes reciprocal mass o(1), and the excluded divisors above z also have reciprocal mass o(1) uniformly. For E the latter exclusions hold automatically for large X by squarefreeness and fixed m.

For a pair of bins a,c force distinct primes on q and r respectively. Each ordered pair prescribes one reduced class for ell modulo their product, using N on the q prime and (1-m)N on the r prime, with the original class modulo m. For an ordered triple of distinct primes there are eight side assignments. The main density of each prescribed assignment is the product of 1/(p-1) for the forced primes times the source density on primes below z. Even when bins coincide, deleting the diagonals costs o(1) in these masses by the sum of reciprocal squares.

Sift on the smaller primes with level X^(delta-s), where s is the sum of the upper endpoints of the forced bins. All parameters 18(delta-s) exceed 1 since s<=.42. Moduli are <=m X^delta. After removing m, the primes >=z recover the forced product and the small part recovers the sieve divisor. The ordering multiplicity is at most 3!, in addition to the bounded side assignments. Thus the DHR 4^omega remainder weights and at most 2^omega reduced small-prime classes are covered by the weighted BV argument of the DHR source §1. These are fixed finite partitions. The lower pair count loses o(B) on passing to E, since each removed rough row carries at most 36^2 pairs and the original removal bound is o(B). The upper triple count can keep the larger rough family.

Put m_a=log((a+1)/a) and s_j=18(delta-j/T). Writing f,F for the dimension-two DHR functions gives

    liminf sum_E P/B >=
       sum_{a,c} K((a+1)/T,(c+1)/T) m_a m_c f(s_{a+c+2}),

    limsup sum_E binom(n,3)/B <=
       (8/6) sum_{a,c,e} m_a m_c m_e F(s_{a+c+e+3}).

The pair has a prescribed orientation, so no 2 or 1/2 is inserted. Every unordered triple is counted six times, with the side determined by each factor on E. This explains the second coefficient.

The verifier replaces m_a by 1/(a+1) below and 1/a above. Both functions use the preceding grid point in the imported enclosures, since f increases and F decreases. In grid units the index is exactly 89998-40j. The triple sum is evaluated by ordinary integer convolution of the rounded-up masses. The resulting coefficients are respectively greater than .084259 and less than 2.106.

### 4. The switched excess and assembly

The earlier score gives liminf sum_E S/B >= G=.26175. The upper population enclosure is P_0<=1.004700. Only the excess above b is needed from the switched (2,5) bound. In the notation of the switch note, C=1.782/(18*.24999-1), and (2) there applied to both orientations gives

    limsup sum_E D/B <= 2 C I_0 < .099676,
    I_0 = integral from .32 to .5 of (w(t)-b) dt/[t(1-t)].

This uses distribution of the switched prime products below exponent 1/2 and the mixed Selberg square, with the local factor at m included. It does not impose independence between D and P. The full switched estimate is used only after the pointwise inequality (2).

Combining the bounds, with the unrounded rational enclosures in the verifier,

    liminf [(tau-b)L+(1-b)J]/B
       >= G + pair_lower - .0041 triple_upper - b P_0 - 2 C I_0
       > .02618.

Since tau-b=48/19 and 1-b=15/19, this proves (1). The earlier switch alone left a deficit of about .04944 after clipping. The cross pairs with their triple correction contribute more than .07562. The estimate works at fixed N and the error is uniform in the admissible heights.

## First unsupported estimate / gaps

The unresolved degree-seven contribution is now (3,4). A sufficient next estimate is limsup J/B < .02618*19/15, about .03316, or a bound below .02618 on the normalized sum over (3,4) of (R-b)_+. The latter retains the savings already present in the score. No such bound is proved here. This result gives neither six factors alone nor Lemma Ω nor a binary Goldbach proof. The earlier .248 B joint small-factor question itself remains open.

## Quantitative gain (or quantified obstruction)

The source allowed either a positive population in L+J or heavy (2,5) concentration. The new argument gives L+J >= .0103 B without that alternative. It combines three different estimates for the same population, with all overlaps handled before summing.

Run the linked script with Python 3 in research/scripts alongside the previous two certificates. Rational assertions verify the scalar bounds and 23,120 additional synthetic profiles on the denominator-1800 grid. On the arithmetic sample of the switch note at X=N, 24,934 eligible rows included 21,637 of degree <=6, 2,033 of type (3,4), and 526 of type (2,5). There were 5,525 marked cross pairs, 1,346 unordered marked triples and 4,521 distinct rows marked on both sides. No tested pointwise inequality failed. The arithmetic diagnostic uses integer bin endpoints and a floating log tolerance of 1e-10 for scores. The analytical certificate uses rational arithmetic. No Lean executable was available. These finite diagnostics give no uniform asymptotic bound on their own.

## Next action

For (3,4) split the three-factor side at its two smallest exponents, accounting for the actual value of (R-b)_+ rather than the unrestricted count. A switched estimate that only counts all triples irrespective of the opposite side may lose the available .02618 margin.

# Mur II: canonical two-largest common marks without the Bonferroni loss

- **Author (lane):** ChatGPT sieve/distribution, PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** 715bb7ab8e082dc8b60a26aa5834bc80c33babf2 (main).
- **Sources/dependencies:** 0ca9e9b5043e391d273c3d6d1138595bfe5a33c7 / a70d878b41110d770828f86f5e9a00a2aaf379aa (short-residual marked theorem W>=.01, lambda=.1599); 610cf31e396087c830a91601b7cc7014619cf61f / 3f2e89bf10cbf5941d3bd23a552b03a73c31a9c7 (disjoint events); 3ef9104 (marked BV switch); 06834b7 and 546c4e6 (BV switching and uniform harmonic measure). PR #163 audited the older marked theorem but not the new short-residual extension.
- **Task ID:** issue #1 / Wall II specialist sprint / all-u pair density envelope.
- **Status:** proof of a quantitative transfer CONDITIONAL on the short-residual marked theorem; exact arithmetic certificate executed. No claim of independent certification of inherited analytical proof. No actual Goldbach/Omega/Wall II closure, no finite effective threshold, no paid calls/rerun.
- **Assumptions and bibliography:** short-residual theorem as stated 0ca9e9b5, relying on Harcos, [multiplicative large sieve, Thm 2](https://www.renyi.hu/~gharcos/large_sieve.pdf), hybrid form; Baier, [Lectures on exponential sums, Lemma 11 and Thm 12 pp. 8–13](https://www.atmschools.org/sites/default/files/Baier-Lectures_on_expo_sums.pdf), shift and second derivative; classical BV and reciprocal-prime Mertens as audited in 3ef9104. Reviewed Bharadwaj–Rodgers, [Large prime factors of well-distributed sequences, arXiv:2402.11884](https://arxiv.org/pdf/2402.11884), Lemma 8 and equations (6),(7), proof Section 2: correlation densities are 1/(product of coordinates) on their supported simplex; this theorem has a fixed well-distributed-sequence hypothesis, NOT imported as a uniform moving-N theorem. Our exact event fraction uses the inherited harmonic main-measure identity, not independence of actual prime-labelled rows.

## Statement

P prime, N even, K=log_P N in [5/3,42/25], m=pi(P)-1. A row is odd prime ell<=P. Count distinct primes sqrt(P)<q<r<=P dividing N-ell; u=log_P q, t=log_P r, s=u+t, v=(N-ell)/(qr), w=K-s. We work on [1.181,1.414], a compact subregion s>K-.5 for every K. The earlier all-u envelope on I=[1.291,1.414] subtracted .1628868585 from the weighted pure BV envelope; this is improved to **.35861323365** using a canonical two-largest-factor event, which has no Bonferroni penalty.

Separately, on [1.181,1.291], the same new class yields 1.24505519515 weighted subtraction from pure BV; this is not the actual Wall II cost. The two bands are disjoint but not both part of the previous I functional. No sum with the separate high-t estimate .6736645754 or tighter inherited envelopes is justified.

## Proof

Fix an s slab [a,b] and let mark coordinates x>y correspond to primes p_x,p_y. The common event B_{a,b}, independent of u,t for fixed slab, is the existence of these two distinct prime factors of v in a union R of (x,y) cells satisfying:

    .015 <= y < x < .5
    x+y >= .182
    x+y <= 5/3-b-.01
    x+2y > 42/25-a.                                     (1)

For a<1.364 also require

    x >= 1.364-a,   y >= .682-a/2,
    x+b/2 <= .99,   y+.682 <= .99.                       (2)

For a>=1.364 instead require x<=.182. All x,y endpoints chosen below are rational; strictly sorted half-open cells partition their union (so no repeated representations at shared boundaries).

**Uniqueness.** For admissible v, log_P(v/(p_x p_y)) <= K-s-x-y <= 42/25-a-x-y < y. Thus every prime factor of the remaining integer is <p_y, including possible repeats. Consequently the marked primes are the two largest factors counting multiplicities of v and their tuple is unique. This is stronger than the prior Bonferroni event bound and gives an exact indicator as a sum of prime-pair divisibility indicators over R. No claim that every pair of largest factors satisfies (1). In particular, repeated largest primes are not counted by B. On a>=1.364, B is disjoint from the old single-mark class A (presence of a prime with exponent >.182 in its prescribed band): the largest factor of v equals p_x, which has x<=.182.

**Grouping for the short-residual theorem.** In case t>=.682 put both marks with q and group against r. Then u+x+y>=.5+.182=.682, and t>=.682. Also t<=b-.5<.99 and

    u+x+y <= min(b/2,b-.682)+5/3-b-.01 < .99,

as checked exactly. If t<.682 (possible only below s=1.364), group q with p_x and r with p_y. By (2), u+x >= a-.682+1.364-a=.682, t+y>=a/2+.682-a/2=.682. The two upper group bounds in (2) suffice. In every case W=K-s-x-y>=.01 by (1), and all prime exponents are >=.015. All marked primes are <sqrt(P), hence disjoint from q,r. The quoted short-residual theorem therefore applies to every fixed dyadic/rectangular cell with these choices, uniformly over K,N. Group assignment depends only on exponent region and can be treated separately. Bracket cell boundaries by fixed-width intervals before the dyad limit. No assumption of the unmarked cap26.

**Exact harmonic event measure.** The source uniform singular harmonic law gives, on fixed exponent cells for cofactor v, the main-measure density for existence of a factor p_x p_y (distinct marks) as dx dy/(xy) times the cofactor exponent Lebesgue measure, provided x+y is below w by fixed positive margin. This applies here, with margin >=.01. More explicitly, write v=p_x p_y n; local harmonic weights split off 1/(p_x p_y)(1+O(P^(-.015))) uniformly, the sum over n has logarithmic length by 546c4e6, and the summed reciprocal-prime density in mark bands follows from Mertens. Primes dividing N contribute o(1). Uniqueness gives the EXACT event fraction H_R=integral_R dxdy/(xy) rather than a Bonferroni lower bound. All statements refer to limits or uniform o(1) integrated bounds; s cells have fixed positive distance from the singular endpoints w=0 and w=.5. Formula (1) uses K-s instead of log_P v; log_P v = K-s+o(1) uniformly since ell<=P and K>=5/3. The strict cell margins for dominance tolerate the difference (and actual v<=P^(K-s) anyway); cells at W=.01 can be shaved by an arbitrarily small fixed amount if necessary before taking limits.

Switch BV on the complementary cofactor set: it contributes <= E_K(s)(1-H_R), where E_K(s)=2/(s+.5-K). The tuple bound on B, summed over u,t, contributes <= D(s)H_R, where D(s)=(2/.1599)*log(2s-1)/s follows from its reciprocal-prime integral on .5<u<t. Thus conditional on the marked theorem,

    f_all(s) <= E_K(s) - (E_K(s)-D(s))*H_R

for almost every s in slab in every subsequential limit. E_K is decreasing in s and increasing in K, while D(s) is increasing on our region: derivative of log(2s-1)/s has sign of 2s/(2s-1)-log(2s-1)>0 for s<=1.414. Hence a slab-wise lower gain is

    G = [2/(b+.5-5/3)-D(b)] * H_R .

On a>=1.364 add precisely the earlier one-mark gain (single event A) to G, because A and B are disjoint; equivalently switch only on complement A union B. On a<1.364 all earlier double-mark gains discarded, NOT added to G. In particular the new B is not claimed disjoint from the old B anywhere. No separate high-t gain added.

## Exact certificate

Q=4000. The union R consists of whole mark cells (i/Q,(i+1)/Q] x (j/Q,(j+1)/Q] wholly inside all the displayed bounds, including the strict dominance bound. Its harmonic mass is at least sum 1/[(i+1)(j+1)], rounded down by ceil/floor on a common denominator 10^13 for each term. This is lower Riemann integration, not Monte Carlo. The coefficient E_min-D is positive by rational atanh-log upper bounds (30 terms plus explicit remainder). Round G down to 4 decimal places. All exact assertions executed in companion verifier. All computed columns include the old single-mark G only in upper six slabs.

| s slab | H lower (approx shown; exact checked) | certified combined G |
|---|---:|---:|
|1.291–1.30|.3150957899|3.3015|
|1.30–1.31|.3041885253|2.8433|
|1.31–1.32|.2983297149|2.4928|
|1.32–1.33|.2922241985|2.1854|
|1.33–1.34|.2858514808|1.9140|
|1.34–1.35|.2791983337|1.6731|
|1.35–1.36|.2722459858|1.4584|
|1.36–1.364|.3087349959|1.5805|
|1.364–1.37|.1874386917|3.0659|
|1.37–1.38|.1853968536|2.5675|
|1.38–1.39|.1945162163|2.1704|
|1.39–1.40|.2021377387|1.8115|
|1.40–1.41|.2077453443|1.4869|
|1.41–1.414|.2391731383|1.4482|

Weighted gain sum G*(b²-a²)/2 = 7172264673/20000000000 = .35861323365. Upper B contribution alone .049892131 vs old B .0192966368. A separate certificate on [1.181,1.291] using exactly the lower-s grouping and event above gives 24901103903/20000000000 = 1.24505519515. Companion verifies explicit grid and grouping inequalities, and has finite consistency test on v<=20000 (10,585 positive canonical-pair cases, no uniqueness violation). The finite test is not a proof of asymptotic prime distribution.

## First unsupported estimate / gaps

Proof of the short-residual theorem (particularly high-order differencing and inherited uniform error estimates) still requires independent complete review. Conditional on it, the new envelope dominates prior .1628868585 table in every I slab, so the prior fixed donor exclusion persists. The increased gain cannot be equated to a net improvement in current combined cost, and the much larger saving on the low strip is against a baseline which can be highly non-sharp there. Nothing here proves the uniform genuine V_(16,rest)^+<=.296 at S=1.10, delta=1/3000 or Omega. No Lean/lake runtime; no finite effective P0.

## Next action

Try exact disjoint classes with canonical three-largest marks, or non-dominant residuals that satisfy an explicit no-overlap certificate, and include the new all-u envelope in a strict joint cost optimization with independent marked constraints. The old PD split-anchor mixture has not been excluded by this result alone.

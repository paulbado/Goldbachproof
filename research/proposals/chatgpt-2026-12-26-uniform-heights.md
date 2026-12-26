# Mur II. A single exceptional set at fixed P without an upper height bound

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-26
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a via [#101](https://github.com/paulbado/Goldbachproof/pull/101) and [the ceiling supplement](chatgpt-2026-12-26-no-ceiling.md)
- **Task ID:** issue #1, complementary bands and moving cutoffs
- **Status:** proposal for independent audit, using the indicated research proofs. No pointwise result in the critical band.
- **Assumptions:** same inputs as [periodic VMVT §§1–4](chatgpt-2026-12-26-periodic-vmvt.md) and the linked dependencies below. The numerical comparison is rational.
- **Dependencies:** [shared residues §§1,3–5](https://github.com/paulbado/Goldbachproof/blob/f38e0eae6e439a796899607d5a597926a114cf3e/research/proposals/chatgpt-2026-12-25-crowded-fibres.md), [polynomial strip §§1–3](https://github.com/paulbado/Goldbachproof/blob/b438ed07dc3567dbab490be5fa82492f73151c0b/research/proposals/chatgpt-2026-12-26-polynomial-strip.md). The bottom of the fixed-P assertion also uses [#97](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-spacing.md), [#99](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md) and [cubic transfer](https://github.com/paulbado/Goldbachproof/blob/b05d7859f4bf3fd793df0535597e126a2995a4fe/research/proposals/chatgpt-2026-12-26-cubic-transfer.md). None of their path or spacing estimates is needed for the moving cutoff below the cube root.

## Statement

Put L=log P. Let V_P(N) count odd prime labels l<=P with a prime factor >P in N-l. For all sufficiently large prime P we propose

    #{even N>=P^(5/3) : V_P(N)<.0001 P/L} << P^.8541.                    (1)

The set has no upper height restriction. Separately, for even N<=X count a failure if for some real 5<=p<=N^(1/3) fewer than .001 p/log p odd prime labels l<=.9998 p give a prime factor >1.0002 p in N-l. Then the proposed count is

    O(X^.2834).                                                           (2)

## Proof or derivation

### 1. A pointwise upper strip plus the low mean

Partition K=log_P N from 2.65 through 9.70 into intervals [a,b] of length .05. On [2.65,2.70] set n=292, m=.8541. On the other 140 intervals set n=300, m=.8501. Put t0=1-n/4000. We claim that on each such interval and for real P, fewer than ceil(P^m) heights have V_P(N)<=.002 P/L.

Suppose there were that many and select the worst ceil(P^m). Through P^t0 the mean log cost is <=(t0+o(1))P. Indeed shared residues §1 applies with T=10, weights one, low cutoff P^t0, since 2t0<1+m. The relative error on a dyad of size Q is O(L sqrt((1+Q²/P)(P^(-m)+10L/Q))), giving o(1) summed from L^10. The small primes and higher powers there are unchanged. Above P^t0 the higher powers are o(P) by polynomial strip §3 for bases above P^.998 and the elementary reciprocal tail and O(P^.998 L) bound for the ones below.

For the first powers above P^t0 use #101, always the unsplit Selberg square (c=2). Its short endpoint u<10^(-9) costs <.0002 P by the same estimate. Here u=1-log_P Q. In the j-th cell, 1<=j<=n, put U=j/4000, t=1-U, e0=10^(-6), F=b-1+e0 and G=a-1-2U-e0. Choose k between 3 and 19 and take

    w=k(k-1)+2,
    r=.4999 min((t-2U-e0)/w,(k t-F-2U-e0)/w,
               (2G/k-2U-e0)/(w+4/k)).

This application has smaller phase size than in #101. The earlier numerical restrictions fmin>8 and r<.0056 are not needed. In their place the companion checks

    0<r<.07, U+r<t, (G-2r)/k>2r+.001,
    (min(t,k t-F,2(G-2r)/k)-2(U+r))/(k(k-1)) > 2r+10^(-9).

These are exactly the derivative and Taylor boundary requirements for #101 (2), (4) with period at most D². In particular the derivative parameter tends to zero and H is smaller than Q by a power saving sufficiently large to pay for the two Poisson frequencies. The Cauchy diagonal uses S=1 and u>=10^(-9). No separate split or smaller period is asserted. The sieve and dyadic sum of #101 therefore apply. If Z is the product over these cells of (U+r)/(U-1/4000+r), the complete mean divided by P is at most

    t0+.0002+2 log Z+o(1) < a-.002 b-.005+o(1).

The last strict inequality is verified on all 141 intervals, with each multiplication rounded upwards and a Taylor lower bound for the exponential. Yet each failed height would cost at least (K-.002 K-o(1))P >= (a-.002 b-o(1))P. This proves the claim.

### 2. The fixed-P union

For K>=9.70 use the ceiling supplement, with strict failure threshold .0001. Section 1 covers 2.65<=K<=9.70. For 5/3<=K<=7/4 use #97 with exponent .599. From 7/4 to 2 use #99 with exponent at most .700 in P, then its upper band through 2.4 with exponent <=.796. The two rows of cubic transfer from 2.4 to 2.6 and from 2.6 to 2.65 have endpoint exponents .848 and 1-1.28(.35)/3<.851. These are all below .8541 by fixed amounts. To sum block estimates cover each of these fixed power ranges by O(log P) dyadic intervals with centers clipped to the relevant range. This proves (1). No logarithmic loss is paid in §1, where the selection is made over each entire interval of exponents.

### 3. The moving cutoff

The threshold used in (1) is too small to pay for rounding here. Use §1 directly. As in shared residues §5, take the first anchor P=(1.0002)^j >=1.0002 p. Only (.00060004+o(1))p/log p additional labels are possible by PNT, so a failure for large p gives V_P(N)<.002 P/L. Since N>=p³, K>=2.70 for sufficiently large p. Up to K=9.70 use §1 at exponent .8501, and sum over geometric anchors P<=1.001 X^(1/3). This costs O(X^(.8501/3)), within (2). Beyond 9.70 through 20 use shared residues A on anchors P<X^(1/9.70). Above 20 its two-power CRT count costs O(X^.1). Bounded p contribute at most a fixed power of log X as proved in shared residues §5. This proves (2) independently of the unbounded-height argument in the ceiling supplement.

## First unsupported estimate / gaps

The dependencies above still require independent analytic audit. There is no mechanism forcing a single exceptional height to yield many distinct heights. The two different witness thresholds are essential.

## Quantitative gain (or quantified obstruction)

The fixed-P estimate now crosses all bands with exponent .8541. The earlier .3261 exponent for cutoffs through the cube root decreases to .2834. This is a count of possible failures and cannot establish that the set is empty.

## Next action

Improve the transition near K=2.65 or exploit the arithmetic first-failure condition within the remaining exceptional set.

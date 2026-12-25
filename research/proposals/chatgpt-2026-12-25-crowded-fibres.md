# Mur II. Shared residues, a valuation cutoff and the full range below the cube root

- **Author (lane):** ChatGPT for PI Idriss Olivier Bado
- **Date:** 2026-12-25
- **Base commit:** 6ecb2d8f64d9ebcf1093284b18b9f3e898374d4a
- **Task ID:** issue #1, Mur II, joint deficits and complementary bands
- **Status:** proposal for independent review. Unconditional inputs, asymptotic exceptional sets. No pointwise exclusion or effective starting threshold.
- **Assumptions:** ordinary prime number theorem (PNT), elementary arithmetic, Fourier orthogonality and Cauchy. All sieve and exponential sum estimates needed for the new range are derived below or identified by section.
- **Dependencies:** [#92 §1](https://github.com/paulbado/Goldbachproof/blob/dadb6151169c6decaa4415fc8854d011bc6a3f75/research/proposals/chatgpt-2026-12-23-local-scatter.md) for sampling and the one-form sieve, [#77 §1 proof of (1)](https://github.com/paulbado/Goldbachproof/blob/638990b3e0fb23d77a4887353e685fc28301f0c3/research/proposals/chatgpt-2026-12-23-prime-grid.md) only for its elementary two-form square, [#99 §2 proof of (2)](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md) for the elementary second derivative test. No distribution conjecture, height ceiling, API estimate, ratio path or arc spacing theorem is needed for A–C. Only the last extension in §6 uses #99's main estimate and the results of #97.

## Statement

Use real P tending to infinity, L=log P, I the number of odd prime labels l<=P and V_P(N) the number with a prime divisor >P in N-l. Call a row deficient when every prime power dividing it also divides another row, as in Goldbach/WilliamsonMurII.lean. Write D_P(N) for their number and F=P/L². All heights below are even integers.

**A.** On the entire interval P^2.4 <= N <= P^20, fewer than C F heights have V_P(N)<=.005 P/L, for an absolute C. More precisely any selection of at least C F distinct heights has mean V_P >= .01 P/L.

**B.** For any fixed delta>0 and rho>0, outside O_(delta,rho)(F) heights in the whole half-line N>=P^(1+delta),

    D_P(N) <= (1/(1+delta) + rho) I.

This is an upper bound on the count of deficient rows. It does not rule out two deficits.

**C.** There are at most

    O(X^(1/3) / log² X)

heights 4<=N<=X for which **some real 5<=p<=N^(1/3)** gives fewer than .001 p/log p odd primes l<=.9998 p with a prime divisor >1.0002 p in N-l. This includes p bounded and p chosen after inspection. There is no restriction of the form N<=p^B.

## Proof or derivation

### 1. Log costs and small bases

Write K_N=log N/L. Let M distinct heights be selected. Use weights w_N=1 in A and w_N=1/K_N in B and in the large-height argument below. In A put T=20, otherwise T=1. Then w_N<=1 and for distinct heights

    w_N w_N' log |N-N'| <= T L.

Costs below sum over all labels and are averaged over the heights with factor w_N/M. For B we can overcount the costs of deficient rows by using all labels at appropriate powers. Suppose M>=F. Put Q0=P/L^10.

First powers with prime base q<=Q0 cost at most

    (mean w_N + o(1)) P.                                               (1)

For q<=L^10 this follows as an o(P) bound from the elementary reduced-class upper bound O(P/(phi(q)L)) of #92 §1 and the possible single label q in a nonreduced class. On remaining clipped dyads q comparable to Q use additive characters. The squared samples at a/q, 1<=a<q, of the unweighted label polynomial sum to O((P+Q²)P) by spacing and Parseval as in #92. For the polynomial M^(-1) sum w_N e(Nx), adding the zero numerators and using orthogonality gives O(Q²/M+T Q L), counting prime divisors of the nonzero differences with the above weights. Cauchy with factor O(L/Q) bounds the discrepancy divided by P by

    O(L sqrt((1+Q²/P)(1/M+T L/Q))).

This sums to o(1) over O(L) dyads by the cutoffs and M>=F. The zero frequency in the original expansion gives (1) by PNT and partial summation.

At these bases higher powers cost o(P). Through q^j<=sqrt P use the same reduced-class sieve, now with phi(q^j), and convergence of sum_(q,j>=2) log q/phi(q^j). For larger powers use P/q^j+1 and the convergent reciprocal tail. The ones, even if charged at every exponent through log(2N)/log q, cost O(T L Q0) after weighting. Nonreduced classes in the first part are covered by this same bound. This argument is uniform for arbitrarily large K_N in the weighted case.

### 2. Remove the singleton residues before taking the square

For Q0<q<=P prime, write b(q,a) for the number of labels in residue a, and u(q,a)=b(q,a) if b>=2, zero otherwise. On each clipped dyad Q<q<=2Q of this strip we claim

    sum_(q,a) u(q,a)^2 << P² / L³.                            (2)

Indeed u²<=2b(b-1). An ordered unequal pair has absolute difference hq<=P, h>=1. For any fixed positive even shift d<=P the number of prime pairs l,l+d up to P is O(S(d) P/L²) with S(d) the product of (r-1)/(r-2) over odd primes r|d. To check the input, sieve x,x+d on [1,P] using the square in #77 §1 with cutoff sqrt(P)/L^20. There is one root at 2, one at odd primes dividing d, two at other odd primes. The reference denominator is of order L² by the convolution there, and changing the roots loses at most the factor S(d) by separating multiples of each changed prime. The square error is O(P/L^30) and the small prime exceptions O(sqrt P). Odd shifts never occur for the odd labels. Now S(hq)<=2S(h) and

    sum_(h<=H) S(h) <= H product_(r odd prime) (1+1/(r(r-2))) << H

by expanding over squarefree divisors. Summing first over h<=P/q and then over the O(Q/L) primes q on this dyad proves (2). Using a uniform worst-case bound on the singular factor here would lose a logarithm of L.

The height counts v(q,a)=M^(-1) sum_(N=a mod q) w_N satisfy

    sum_(q,a) v(q,a)^2 <= (pi(2Q)-pi(Q))/M + T L/log Q0

by separating equal heights and charging the other pairs to log differences. Consequently first powers on residues with at least two labels cost on this dyad at most

    L sum u v << P (sqrt(Q/(M L²)) + sqrt(T/L)).

Sum the diagonal terms geometrically in sqrt(Q) and only pay the number of dyads on the off-diagonal terms. The total cost is

    << P (sqrt(P/(M L²)) + (log L) sqrt(T/L)).                           (3)

For every fixed eta>0 this is <=eta P if M>=C_eta F and P is sufficiently large. The implicit constants here are absolute as T<=20. Keeping the singleton diagonal in (2) would destroy this logarithmic gain.

For B, every power dividing a deficient row divides a nonzero label difference and is <=P. Thus these top bases contribute only through (3), since Q0²>P. Every deficient row costs w_N log(N-l) >= (1-o_delta(1)) L, uniformly. Equations (1)–(3) imply mean D_P/I <= 1/(1+delta)+eta+o_delta(1). Take eta<rho and select the exceptions themselves. This proves B.

### 3. At bounded heights only the final 1.4 logarithmic units matter

Consider any single height with 2.4<=K=K_N<=20. For a top prime let e_q=max_l ord_q(N-l), with zero allowed. At most one label can have exponent >=2. Hence the entire top cost is bounded above by the cost in (3) before averaging plus sum_q e_q log q. We claim uniformly

    sum_(Q0<q<=P) e_q log q <= (K-1.4+o(1)) P.                          (4)

Primes with e_q<=K-1.4 suffice by PNT. For any integer j>K-1.4 with q^j dividing a row we have 2<=j<=21 for large P. On q comparable to Q in this strip write A=N/Q^j. We have A<<P^1.4 L^210. If A<=P^.4, there are O(P^.4) possible positive quotients h=(N-l)/q^j. Each gives at most one q as h q^j varies by more than P per integer step on the strip.

Otherwise count all integers q with ||N/q^j||<=P/Q^j on [Q,2Q], taking Q>=Q0/2. The arc radius is o(P^(-.1)). The Fejér kernel of order J=floor(P^.1), divided by J and multiplied by an absolute constant, majorizes this arc. On frequency r=1,...,J the second derivative of rN/x^j is comparable to rA/Q². The second derivative test proved in #99 §2 gives O(sqrt(rA)+Q/sqrt(rA)) for the sum. Averaging with coefficients O(1/J) gives a count

    << Q/J + sqrt(J A) + Q/sqrt(J A) << P^.91.

The finitely many j and O(log L) dyads contribute o(P/L) exceptions. Each costs O(L), proving (4). The argument needs no estimate for derivatives of unbounded order.

For each N, the rows without a prime factor above P consume at least (I-V_P(N))(K_N L-o(1)). Average, use (1), (3) with eta=.05 and (4), and cancel mean K_N using I L/P=1+o(1) uniformly on this bounded range. This yields

    mean (K_N V_P(N)) >= (.35-o(1)) P/L.

Since K_N<=20 this implies A.

### 4. Large heights by two prime powers

Take Y>=P^19, heights in [Y,2Y] and K=log Y/L. For each top q set j_q=ceil(.7 log Y/log q). Call q heavy at N if q^j_q divides some row. There are O(I²) heights with at least I/10 heavy primes. Indeed they supply >>I² unordered pairs of distinct such primes with assigned labels. There are O(I^4) possible pairs with labels in total. Each fixes N modulo a product >=Y^1.4>Y, so occurs at most once. Labels in the pair need not be distinct.

On the remaining heights take w_N=1/K_N. Nonheavy primes cost at most .7 L each after weighting their maximum exponents. Each heavy prime costs at most L. Since pi(P)=I+1 the weighted sum of the maxima is at most (.73+o(1))P. All other contributions of top bases are bounded by (3), as in §3. For M>=C_.05 F remaining heights, (1) costs at most (1/19+o(1))P. Thus the total mean weighted cost is at most

    (.73+.05+1/19+o(1))P < .84 P.

Every nonwitness consumes (1-o(1)) L after weighting. In particular there are O(I²) heights in this block with V_P<=.005 P/L, uniformly in Y. No constant depends on an upper bound for K.

### 5. Adaptive transfer including bounded p

Round p upwards to the first power P of 1.0002 at least 1.0002p. Thus P<=(1.0002)^2 p. As in [#97 rectangles §3](https://github.com/paulbado/Goldbachproof/blob/5874b527c45356df41460a279662ce5d6a94f5c9/research/proposals/chatgpt-2026-12-23-mean-rectangles.md), PNT loses at most (.00060004+o(1))p/log p labels and any failure in C gives V_P<.002 P/L for large p.

For N<=P^20 we have N>=p³>=P^2.4 for large P. Sum A over the geometric anchors up to 1.001 X^(1/3). The sum is O(X^(1/3)/log² X), by splitting off P<=X^(1/6) and summing the remaining geometric series. For N>P^20 and Y<=N<=2Y dyadic, Y>=P^19 and P<=(2Y)^.05. Sum §4 over these anchors and blocks for O(X^.1).

For p below any fixed sufficiently large p0 there must be at least one nonwitness at a failure. For 5<=p<20 use label 3. For p>=20 take m=floor(.9998p/2). The central binomial coefficient is at least 2^m by the product formula, and each prime contributes at most log(2m) to its logarithm by the factorial valuation formula. Hence pi(2m)-1 >= m log 2/log(2m)-1 > .001 p/log p. Some N-l is therefore composed entirely of primes <=1.0002 p0. Counting exponent vectors and the finitely many labels gives O_p0((1+log X)^pi(1.0002 p0)), negligible asymptotically. This finishes C.

### 6. Combined range

With the additional proposed inputs [#99 §6](https://github.com/paulbado/Goldbachproof/blob/e15e1e9b86955099acd7e415c3ea4723cd3f9d3b/research/proposals/chatgpt-2026-12-25-cubic-band.md) and #97 rectangles §3, the exceptional set with **any** 5<=p<=N^.6 has size O(X^.3594). Indeed use #99 with epsilon=.1 for p>=N^(1/2.9). Below that the very same proof of C applies with the upper anchor changed to 1.001 X^(1/2.9), since 2.9>2.4. The resulting power 1/2.9 is below .3594. Likewise for 5<=p<=sqrt(N) one gets O_eta(X^(1/3+eta)) for every fixed eta>0 by taking epsilon small so 1/(3-epsilon)<1/3+eta and using only the upper-band portion of #99. No claim of a logarithmic saving for this last combined range is made.

## First unsupported estimate / gaps

Review requested on the removal of singleton residues, the valuation truncation and the unequal-height weights. A small exceptional set can contain the actual first failure. Neither an expansion mechanism producing distinct bad heights nor a pointwise upper bound excluding that possibility is proved. The rank-chain conditions are not used. The threshold in P is not evaluated.

## Quantitative gain (or quantified obstruction)

Averaging the shift factor and summing the height diagonal geometrically remove both factors of log L from the earlier whole-strip estimate in commit 6c63e5c01349e6c51bb6dc7ceded419eca2ed61f. C treats the cubic endpoint and all smaller cutoffs with a logarithmic saving at the cube root. A counts once across a full bounded range of height exponents. B is uniform even without a height ceiling. In §6 the former lower cutoff N^(1/(3-epsilon)) disappears. The conclusions concern witness counts, not a proof of Goldbach.

## Next action

Test whether previous-rank congruences force extra coincidences among the high powers in §4 or rule out a sparse common exceptional set. The companion finite test checks the bookkeeping and does not establish any asymptotic threshold.

## Reproducibility

Run `python3 research/proposals/chatgpt-2026-12-25-crowded-fibres.py` with assertions enabled. In a wider finite strip q>sqrt(P) the test found 1,942 instances where two or more labels share a first power but only one carries a higher power. It checked 102,780 prime-height cases and 9,818 deficient rows, plus direct counts at 7,000 heights just above cubes. There is a concrete warning against treating two heavy prime powers as incompatible. At P=173, Y=173³, N=6125218, we have

    N-131 = 47 * 19^4,        N-3 = 5 * 107^3.

Both powers exceed Y^.7. The uniqueness used in §4 is for a fixed pair with its labels within a block. This example uses a smaller height exponent than §4 and illustrates the counting step alone.

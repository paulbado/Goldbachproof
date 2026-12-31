# Wall II / Ω: adaptive frustration packing forces 70% uncancelled cofactor mass

- **Author (lane):** ChatGPT arithmetic/combinatorics specialist for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Source:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 08aa90641015f470e0a30fb38f75b3296a4e3fcc; in particular d393ba06f6dfdfcd83545b6445e9da5b8b6b06f5 (previous 25% frustration packing with fixed radius 26), 364a17ca (gcd holonomy), c7a6d371 (bounded-radius arithmetic sparsity).
- **Task:** issue #1 / Wall II / genuine high-pair dependency. New cycle-local common-mark ceiling, not a claim of a scalar wall-cost improvement.
- **Status:** deterministic theorem, with exact rational interval certificate and an explicit astronomical sufficient threshold. Conditional consequence for any hypothetical positive-density genuine D field; not exclusion of such a field.
- **Assumptions:** actual integer divisibility, distinct prime vertices, elementary divisor bound. PNT only to compare the exceptional term with pi(P). No paid calls or new AP assumptions.

## Statement

Retain P prime, N even, K=log_P N in [5/3,42/25], edges (q,r) at odd prime positions ell in [3,P] with q*r*v_e=N-ell, in

    D = {1.58 <= s=u+t <= 1.64, .84 <= t <= .95}, u=log_P q, t=log_P r.

Thus v_e<=P^.1, q and r are distinct primes >sqrt(P), q<=P^.8 and r<=P^.95; E is the number of genuine edges of any subgraph G. Put epsilon=1/10000 and

    B(P)=4 P^(1-epsilon) (1+floor(log_2 P))^2.

For every sufficiently large P uniformly in N (the explicit, deliberately huge threshold below suffices), G contains an edge-disjoint packing of genuine unbalanced simple cycles C with lengths 14..52 covering >=E-B(P) edges. In contrast to the previous fixed-radius lower bound .25, this packing satisfies

    D_C > (7/10) L_C,
    D_C = sum_p |nu_p(A_C)-nu_p(B_C)| log p,
    L_C = sum_(e in C) log v_e,
    A_C=prod_(odd e) v_e, B_C=prod_(even e) v_e.             (1)

Equivalently, with g_C=gcd(A_C,B_C),

    log g_C < (3/20) L_C.                                  (2)

Both sums of common-prime mass at adjacent pairs, one sum over the q vertices of C, the other over its r vertices, are individually <=log g_C; their sum is <.3 L_C. More generally arbitrary **cycle-specific** integers a_q,b_r satisfying a_q b_r|v_e for all its edges obey

    sum_(e=(q,r) in C) log(a_q b_r) < .3 L_C.

The packing is stronger in the low-residual dyads, as follows. For dyad Q<=q<2Q, R<=r<2R, put W=K-log_P(QR). If W<= the table cutoff, D_C> the stated fraction of L_C and log g_C <= (G + log(52)/log P) log P:

| W cutoff | uncancelled fraction | G common-mass exponent |
| --- | --- | --- |
| .04 | .93 | .0499 |
| .05 | .92 | .0572 |
| .06 | .85 | 17/150 |
| .07 | .79 | 13/75 |
| .08 | .76 | .2053 |
| .09 | .74 | .2304 |
| .1002 (all of D) | .70 | .2892 |

In particular, in dyads W<=.04, gcd(A_C,B_C) contains **at most one prime-factor occurrence with p>=P^.025** (multiplicity counted), for large P. In either side's disjoint adjacent-pair family, at most one pair can share such a prime. This constraint concerns actual repeated factors around packed cycles, not independent random cofactor marks.

Combining disjoint cycles, total uncancelled mass in the packing is >.7*(sum_(e in G) log v_e - .1 B(P) log P). The exceptional term is o(pi(P) log P). The prior absolute lower bound |C| log P/40 also holds (length <=52).

## Proof

### 1. Adaptive dyad radius

We use the arithmetic pruning argument of d393ba06, with sharper alternating steps. In one nonempty dyad let s0=log_P(QR), t0=log_P R. For large P, W=K-s0 lies in [2/75,.1002], since s0<=1.64 and s0>=1.58-log_P4. In particular W<=K-1.58+.0002. Put delta=K-1, and c=min(W,.05), using t0<=.95.

Suppose a subgraph of this dyad has >4 P^(1-epsilon) edges and all its simple cycles of length <=2h balance. Prune iteratively to degrees >=P^(1-epsilon)/Q on the q side, >=P^(1-epsilon)/R on the r side; the number of removed edges is <=4 P^(1-epsilon), so a nonempty graph remains. Root at any q. For j<=h, let X_j, Y_j be the respective harmonic weights in the radius-j ball.

Every non-tree edge in this bipartite BFS ball closes a fundamental cycle of length <=2j (endpoints opposite parity). Balance yields rational potentials a_q=A_q/D_q, b_r=B_r/E_r, reduced, such that v_e=a_q b_r on all ball edges. The numerators and denominators are <=P^(h/10); h<=26 below. Integrality gives E_r|A_q, D_q|B_r and v_e=(A_q/E_r)(B_r/D_q). For large P, tau(A_q),tau(B_r)<=P^epsilon, uniformly; an explicit bound is in Section 5.

We restate the counting step to isolate the new gain. For odd j, fix q in the (unchanged) left set, enumerate divisors E_r|A_q. Edges with A_q/E_r>=P^(3epsilon) give distinct integers r(B_r/D_q) in an interval of length <=P/(q P^(3epsilon)), since different primes r>sqrt(P) cannot occur in the same integer with a multiplier <=P^.1. Their count is

    <= (P^(1-2epsilon)+2Q P^epsilon) X_(j-1)
     < .5 P^(1-epsilon) X_(j-1).

By degree pruning all previous-left neighbors lie in this ball and have at least P^(1-epsilon) X_(j-1) incident edges in total. For each remaining edge B_r/D_q>=P^(W-3epsilon)/8, since v_e>=P^W/8. Swap sides in the same integer count, obtaining at most (8 P^(1-W+4epsilon)+2R P^epsilon)Y_j. Therefore

    Y_j >= (1/20) P^min(W-5epsilon,1-t0-2epsilon) X_(j-1)
        >= (1/20) P^(c-5epsilon) X_(j-1).                  (3)

At even j interchange sides. Since log_P Q<=.8 and W<=.1002, the second branch 1-log_P Q-2epsilon is larger than W-5epsilon, giving

    X_j >= (1/20) P^(W-5epsilon) Y_(j-1).                   (4)

The first step is Y_1>=.5 P^(1-epsilon-s0)=.5 P^(W-delta-epsilon) by the root degree. Consequently for the final ball (left side if h even, right side if h odd) the relevant harmonic weight is at least .5*20^(-(h-1))*P^F_h, where

    F_h = W + floor(h/2)*(W-5epsilon)
             + floor((h-1)/2)*(c-5epsilon) - delta-epsilon.  (5)

This is the improvement: retain the true W and alternate the asymmetric growth factors; do not use the global minimum on every layer.

### 2. Exact uniform choice of h(K,W)

Cover K in [5/3,1.68] by closed intervals on denominator 30000 with endpoints 50000,50001,50004,...,50397,50400. Cover W in [2/75,.1002] similarly with endpoints 800,801,804,...,3003,3006. At a boundary choose the smallest allowable upper endpoint in W. Write endpoints kl,kh,wl,wh as **integer numerators**. A rectangle need not be tested only if wl>kh-47400+6, which is inconsistent with W<=K-1.58+.0002. On each of the remaining 89846 rectangles choose the smallest h in {2,...,26} with

    wl + floor(h/2)*(wl-15)
       + floor((h-1)/2)*(min(wl,1500)-15) - (kh-30000) - 3 >= 3.

This is precisely a lower bound for 30000*F_h in (5), using monotonicity of W and min(W,.05) and decreasing delta branch. Every rectangle has such h (in fact 9..26), certified by integer enumeration. The same rational enumeration proves

    delta - .7 h W >= 3/2000,
    delta/(hW) >= 1133/1615 > .7015,
    hW <= .969.

For reduced W cutoffs the exact minimum ratios are 6667/7164 (.04), 6667/7230 (.05), 100/117 (.06), 50/63 (.07), 6747/8800 (.08), 93/125 (.09). For each stated lower fraction f in the table, the enumeration also checks a strictly positive margin delta-f hW. The common-gcd exponent G is the maximum of h*wh/30000-(kl-30000)/30000 over the indicated W cutoff; these upper bounds are verified exactly, not from floating optimization.

Thus F_h>=.0001. For uniformly large P the lower harmonic bound exceeds 2, impossible in a dyad by integer counting. Every subgraph of this dyad with all cycles of length <=2h balanced therefore has <=4 P^(1-epsilon) edges.

### 3. Packing and common-gcd ceilings

In each dyad repeat deletion of an unbalanced cycle of length <=2h while >4 P^(1-epsilon) edges remain. Such a cycle always exists by the previous paragraph, applied to any subgraph. The automatic balance criterion for length <=12 of 0d9e9e3 applies unchanged. Thus lengths are 14..52, cycles are edge-disjoint and all but <=B(P) edges are covered.

For length 2j, j<=h, both matchings use the same product M of vertex primes. The genuine row product relation gives

    0 < |A_C-B_C| <= j P N^(j-1)/M <= j P^(jW-delta),
    min(A_C,B_C) >= (N-P)^j/M.

Since g_C divides the nonzero difference, log g_C <= (jW-delta)log P+log j. This directly proves the table's G bounds (using log52 as a safe additive term). The ratio bound can equivalently be obtained from

    D_C = log(A_C/g_C)+log(B_C/g_C)
       >= 2 delta log P - 2 log 52,
    L_C <= 2 j W log P <= 2 h W log P.

Indeed min(A_C/g_C,B_C/g_C) >= N/(jP)*(1-P/N)^j >= N/(2jP) for large P. Then (1) follows from delta-.7 hW>=.0015, and the reduced-cutoff results follow from their strict positive margins. Relation D_C=L_C-2 log g_C yields (2). Products of the adjacent gcds over all q vertices or over all r vertices divide g_C, by disjoint pairing within the alternating matchings. For cycle-specific attached factors a_q b_r|v_e, their product over the cycle vertices also divides g_C. This proves all common-factor assertions, including the one-occurrence condition for W<=.04 via .0499+log52/logP<.05.

### 4. Scope and a negative sanity check

The preceding cycle-specific factors may vary from cycle to cycle even for a shared vertex; the packing is edge-disjoint, NOT necessarily vertex-disjoint. For comparison, a global assignment of fixed attached factors a_q,b_r with product dividing every incident cofactor has an elementary stronger average restriction. For any fixed eta>0, the number of edges with a_q>=P^eta is <=sum_q(P/(q a_q)+1)=O(P^(1-eta)log P+P^.8), since their distinct rows satisfy ell=N mod q*a_q. Similarly b_r>=P^eta has O(P^(1-eta)log P+P^.95) edges. Thus total globally attached log mass is o(pi(P) logP) by eta->0. Merely proving a bound .3 for such global factors would not be a genuine gain. The new result is instead the **cycle-local gcd upper bound**, much tighter than the old uniform .375 L_C for log gcd, even allowing common marks that vary between cycles and occur on nonadjacent edges. This is a necessary condition on any attempted joint arithmetic lift with substantially repeated cofactor marks; it is not a bound of the actual joint lift by one-row marginal information.

### 5. Effectivity (astronomical, not a computable small-P bridge)

For all calculations, P>=exp(10^6 * 2^52000) suffices. This is intentionally nonoptimized. Let d=1/52000. For primes p>=2^52000, (a+1)<=2^a<=p^(da). For smaller primes, (a+1)/p^(da)<=sum_(b>=0)(b+1)p^(-db)=(1-p^(-d))^-2 <= (4/d)^2, because 1-2^-d >= d/4. Then tau(n)<=n^d C with log C <=26*2^52000 (log(4/d)=log208000<13). For n<=P^2.6, log tau(n)<= (epsilon/2) logP+log C<=epsilon logP at the displayed threshold. The dyadic endpoint loss log_P4<=.0002 and the inequality P^-epsilon+2P^(-.05+2epsilon)<.5 in both step counts are immediate. The harmonic contradiction requires .5*20^-25 P^.0001>2, true for logP>=10^6. All gcd ratio margins are explicitly positive in the certificate, and 2 log52 is negligible even at logP=10^6; Bernoulli (1-P/N)^26>=.5 and P>=6^13 are also automatic. This is an explicit deterministic range, not a claim to cover the smaller interval or an effective Goldbach threshold.

## Proof-level reference audit

Reuse the exact tree switching and divisor-counting proof from d393ba06, with reference to Rybnikov–Zaslavsky, *Cycle and Circle Tests of Balance in Gain Graphs*, §2 p.3 (https://people.math.binghamton.edu/zaslav/Tpapers/ccb.pdf), where gains on a spanning forest normalize to identity and cycle balance extends the vertex potentials. The present alternating W-dependent step count, interval choice and gcd constraints are arithmetic arguments proved above, not claims in that article. The previously audited 364a17ca finite C6 in I prevents treating all short-cycle balance as global rank-one structure; our argument uses only local balance under a contradiction hypothesis. No bibliographic transfer from almost-all mobile heights (Hughes Thm12) is assumed.

## Verification / first remaining lock

Companion script verifies the 89846 rectangles with exact rational arithmetic, all cutoff tables, and 1001 cancellation-bookkeeping checks (including the prior genuine six-cycle in I, not D). No executable Lean/lake. No new finite or asymptotic genuine positive-density realization is claimed.

The next missing theorem is to force large matching gcds or adjacent-common-mark mass in a positive-density fraction of **every eligible packing** of genuine D rows, despite its ability to choose adaptive radii and cycle-specific labels, or to show enough bounded-radius cycles with precisely such cancellations to block the packing. No one-row BV/PD estimate currently provides that joint assertion. The first unsupported arithmetic bound V_(16,rest)^+<=.296 at S=1.10, delta=1/3000 remains open, as do Ω and Mur II. Main/workflow untouched, no API calls or reruns, no claim Goldbach solved.

Verifier source commit: 889502b57e8644e7d70e06e7bfc0a05e08a87d4b.

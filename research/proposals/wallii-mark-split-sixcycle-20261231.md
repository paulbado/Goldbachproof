# Wall II: dominant-mark splitting gives balanced 32-cycle compression and a crossed-C6 power saving

- **Author (lane):** ChatGPT arithmetic/geometry specialist for PI Idriss Olivier Bado.
- **Date:** 2026-12-31 UTC.
- **Base commit:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint head at research start f2e3c3b06de1bd82fc427a3c4a343579c4cebe1f.
- **Task ID:** issue #1 / groups 10–12 / joint arithmetic obstruction.
- **Status:** proved deterministic arithmetic structural theorems; no upper density bound or closure.
- **Assumptions:** exact integer divisibility and elementary divisor bounds; PNT only for concluding o(pi(P)).
- **Dependencies:** 4c7ae1cdb3b2259cb9b5560a34715423011b2f34 (rainbow packing); 108ff29 (variance/correct domain); 54b48b9 (short-cycle spanner and PD model mass); 322c6ec5 (groups); new audits PR #166–167 and issue update 8248590131 inspected before work. None of the analytic conditional caps is required.

## Statement

Use the retained dominant-marked high pairs of 4c7ae1c: prime P, even N, K=log_P N in [5/3,42/25], distinct prime q,r with sqrt(P)<q<r<=P, q*r*v=N-ell, ell prime in [3,P]. Pair exponents satisfy s=log_P(qr)>1.4925, t=log_P r<=.9991, s<=K-1/3000. Each edge and each row are unique. In a dyad Q<=q<2Q, R<=r<2R, Q,R powers of two, let s0=log_P(QR), t0=log_P R, W=K-s0, V=P^W, alpha=4W/5 and D=P^(W/5). Retain only edges whose cofactor has prime p>P^alpha, a unique mark of valuation one. Put d=v/p<=D. Write E for the marked edge count of any given subgraph in the dyad.

1. For P>=2^1000, split each q-vertex by its marked prime, so vertices are (q,p) on the left and r on the right. Every simple cycle in this lifted graph of length at most 32 balances the alternating products of d EXACTLY. In every dyad, a subgraph of <=24 P^(.9991) edges reconstructs every missing d by alternating quotient along a lifted path of length <=31. Moreover edge-disjoint lifted simple cycles of length <=32 cover all but <=24 P^(.9991) edges. Their projected original walks may repeat q-vertices but use distinct edges, and their primary color multiset balances exactly at the q,p vertices (both products of the actual cofactors v agree). Summing over dyads, the remainder is o(pi(P)). This holds across the same entire dominant-marked field as the earlier long rainbow packings.

2. On the asymmetric dyads t0>=.93, s0<=1.56, every genuine simple C6 is one of precisely two types: (a) matching marks across the two edges at EVERY q-vertex, so it is a lifted cycle; (b) matching marks across EVERY opposite-edge pair, with three distinct marks, called crossed. In type (b) the number of oriented simple C6 with designated initial step q1->r1 is bounded by

    486 E P^(4-2K) D^2 (2+log D) T(D),

where T(D)=max_{1<=n<=D^3} tau(n). In particular for each fixed epsilon>0 it is O_epsilon(E P^(4-2K+.4W+epsilon)), uniformly in N,P,dyad. This has exponent saving 1.6W-epsilon against the crude local-degree upper bound O(E P^(4-2s0)) on cycle completions. It is not a bound on *all* C6 and need not beat the Sidorenko/trace lower exponent.

## Proof or derivation

For P>=2^1000 we have s0>1.49 and W<.19; Q<=R, so t0>.745. The true cofactor lies in [V/8,V] since q*r<=4QR and N-P>=N/2. The mark p is smaller than q,r, larger than D, and unique in v.

### A. Split-vertex balance and compression

Lift each edge (q,r) to the unique labelled pair ((q,p),r). The map of edges is injective because the original graph is simple. Across alternating matchings of any lifted simple cycle of length 2j the two products of denominators q*p*r agree. Therefore the two products A,B of residuals d have ratio exactly the ratio of products of N-ell on its two matchings. If A>=B, then B/A>=(1-P/N)^j. As A<=D^j, Bernoulli's inequality gives

    0<=A-B<= j(P/N) D^j = j P^(1-K+jW/5).

For j<=16, the exponent is <=-2/3+16*.19/5<- .058. The finite bound is <1 at P>=2^1000, so A=B by integrality. The product of p marks across the matchings agrees because every (q,p) occurs once on each matching; hence original v products agree too. No assumption about repeated q's after projection is needed.

Left and right vertex counts L,M satisfy L<=Q V=P^(K-t0)<=P^.935, M<=R<=P^.9991, LM<=P^K. A graph with no simple cycles through length 32 has edge count z<=8(L+M+sqrt(LM)L^(1/16)): if z>8(L+M), iteratively prune vertices with degree less than z/(4L) or z/(4M), losing <=z/2 edges. In the remaining graph non-backtracking paths of length 16 from a left root number at least (z/(8L))^8(z/(8M))^8; each has distinct left endpoint, since a repetition or two walks to one endpoint would yield a cycle of length <=32. Thus this quantity <=L. In both regimes the displayed bound follows. Since K/2+.935/16<=.8984375<.9991, the girth bound is <=24P^.9991.

Greedily retain an edge only when its endpoints have no previous path of length <=31. The kept graph has no simple cycle through length 32; each omission closes a balanced lifted cycle and gives stated quotient reconstruction. Separately one may repeatedly delete a cycle of length <=32 until the remaining graph obeys the girth bound. This gives the edge-disjoint balanced packing claim; it is not the same set of edges as the greedy kept core. Summing the bounds over <=(1+floor(log_2 P))² dyads is o(pi(P)) by PNT.

### B. Six-cycle dichotomy

In t0>=.93, s0<=1.56 we have W>=5/3-1.56, thus t0+alpha>1. At each r vertex no two incident edges can share a dominant p, since rows would both be congruent to N modulo r*p>P. The ordinary unlifted integer balance (same q*r product across matchings) for 6-cycles follows from 3P^(1-K+3W)<1 (W<.19), using the same proof as A with v<=V. Equality forces the primary-color multiset equality across matchings: a primary p cannot occur anywhere in a residual d<=D.

List consecutive edges e1=(q1,r1), e2=(q2,r1), e3=(q2,r2), e4=(q3,r2), e5=(q3,r3), e6=(q1,r3). The odd edges can be bijectively paired to equal-colored even edges, and matching e1/e2, e3/e4 or e5/e6 is forbidden at r. The only two derangements of three elements are the cyclic permutations. One gives e1/e6, e3/e2, e5/e4 (type a); the other e1/e4, e3/e6, e5/e2 (type b). In type b the marks are pairwise distinct by r-properness. Both patterns cannot coexist because this would require all colors equal. Thus no mixed configuration exists.

### C. Arithmetic crossed-cycle completion

Let marks p1,p2,p3 correspond to pairs (1,4), (3,6), (5,2) respectively. Fix e1 (E options) and e2 (<=1+H options, H=P/R, by distinct rows congruent mod r1). Thus p1,p3,d1,d2 and q1,q2,r1 are fixed. Since v products balance and mark products cancel, d1*d3*d5=d2*d4*d6. Choose d3 and d5 <=D, then at most T(D) possibilities for (d4,d6) from divisors of d1*d3*d5/d2 (discard nonintegral quotients).

For the middle wedge at r2 the integer defect Y=q2*p2*d3-q3*p1*d4 satisfies |Y|=|ell4-ell3|/r2<=H. For any fixed integer Y, q2*d3 is invertible mod p1 (q2>sqrt P>p1 and d3<=D<p1); p2 belongs to exactly one residue class mod p1. Since p2<=V/d3 and p1>V^(4/5), there are at most 1+D/d3 possibilities. For p2,Y the next q3 is uniquely fixed by this defect equation. Summing over Y, each residual configuration has at most (2H+1)(1+D/d3) candidates for p2,q3. This does not require primality of candidates in the upper bound. Using harmonic sum <=1+log D,

    sum_{d3,d5<=D} (1+D/d3) <= D²(2+log D).

Once p2,q3 and the residual configuration are fixed, r2 is restricted by row e3 to an interval of length <=P/(q2*p2*d3)<=8 R P/N, as we discard candidates with p2*d3<V/8. Similarly r3 by row e5 has length <=8 R P/N, since p3*d5>=V/8 on actual edges. The other two rows merely impose extra tests (e4 and e6); no factor for a free row choice. Thus the number of completions is at most

    E (1+H)(2H+1) D²(2+log D) T(D) (1+8 R P/N)^2.

Here H>=1, R P/N>=1 since t0>=.93>K-1. The bound in the statement follows, using H²(R P/N)²=P^4/N². The usual elementary divisor estimate tau(n)<<_eta n^eta for every fixed eta>0 follows by bounding each local ratio (a+1)/p^(eta a) by 1 for primes p>=2^(1/eta) and a finite uniform constant for each smaller p; also log P<<_eta P^eta. Hence the stated O_epsilon estimate and power saving. The naive local bound counts e1 and then four subsequent choices with alternating degree <=1+P/R,1+P/Q; it has exponent E*P^(4-2s0). Subtracting the new exponent leaves 2W-.4W=1.6W.

The same completion obeys another exact congruence useful for future refinements. Put X=q1*p1*d1-q2*p3*d2 and Z=q3*p3*d5-q1*p2*d6, both of magnitude <=H. Then

    p2*d3*d5*X + p3*d2*d5*Y + p1*d2*d4*Z = 0.

Expansion cancels q2 and q3 terms directly and cancels q1 by the residual product equality. This is a bounded-integer homogeneous relation in actual defects, not an additive equality among the original row primes.

## First unsupported estimate / gaps

The split-lift cycles and long rainbow cycles can coexist because they are DIFFERENT cycles; projection need not give simple cycles of length <=32. The crossed-C6 saving is against an upper bound, not a sufficient comparison with a true cycle-count lower bound. Even assuming E on the scale P/log P, in a dyad with K=5/3, s0=1.50, t0=.95, W=1/6, the crossed upper exponent is 5-2K+.4W = 1.7333..., whereas the ordinary closed 6-walk lower exponent is 6-3s0 = 1.5. Also the lower includes backtracks and type (a). Thus no density contradiction or uniform bound on J10+J11+J12 is obtained. It remains open to improve the crossed bound and separately control mark-lifted cycles or force an actual intersection of the two packing mechanisms. V_(16,rest)^+<=.296 and Lemma Omega remain open.

## Quantitative gain (or quantified obstruction)

Fivefold extension of the automatic integer balance scale via mark-splitting, with uniform explicit length32 and sparse core exponent .9991, in the entire dominant-marked domain previously carrying >.04875 mass in the PD(A) reference (108ff29; not arithmetic mass). On the asymmetric subregion the original six-cycle configurations now split into two disjoint arithmetic classes with a new power saving in the crossed class. The previously obtained rainbow cycles have no matching primary marks; the new lifted trails have perfectly matching primary marks and residual products. Neither class is asserted to dominate the other.

## Next action / bibliographic coverage

Primary proof source revisited: Hoory, *The Size of Bipartite Graphs with a Given Girth*, JCTB 86 (2002) 215–220, Theorem 1 and Corollary 1, pp.216–217, DOI 10.1006/jctb.2002.2123, https://www.sciencedirect.com/science/article/pii/S0095895602921234/pdf#page=2. Its nonreturning walk estimates use part-size/degree data; section A gives the direct elementary pruned version, not an assumption of regularity. Althöfer et al., *On sparse spanners of weighted graphs*, DCG 9 (1993), Algorithm SPANNER and Lemmas 1–2 as already audited in 54b48b9: here the greedy criterion is applied to lifted unweighted vertices. The old arithmetic graph was not split by p, so the residual exponent and the C6 completion analysis are new. Corrádi–Kátai/Hughes moving-height dispersion does not follow from these purely fixed-height congruences. A useful next step is summing the simultaneous X,Y,Z plane constraint in C against short prime AP counts (not assuming independent congruences).

Companion exact Python checks the color dichotomy over all 4^6 strings (48 balanced r-proper strings, 24 per type), rational exponent margins and 300 elementary completion-count diagnostics. No claim of finite arithmetic counterexample or realization is inferred from these synthetic data. Lean/lake unavailable. No paid API calls, reruns, main or workflow modifications. Goldbach not solved.

# Mur II: sparse arithmetic reconstruction across the complementary high-score groups

- Author (lane): ChatGPT arithmetic/combinatorics, for PI Idriss Olivier Bado.
- Date: 2026-12-31 UTC.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 597832a42794d4f0e676b61f62922314ed99ebdc.
- Task: issue #1; complementary groups 10--12 of V_(16,rest)^+, after the I-band cap.
- Status: deterministic uniform graph theorem and quantitative relaxed-lift obstruction, not a bound on arithmetic high-group mass. No new assumption or claim of closure of Ω/Mur II/Goldbach.
- Dependencies: 322c6ec5c9194fb41b247755e3b1e6ad006cc4bd (PD(A) group obstruction); 0d9e9e326f3fd0e5ba592c382ccec3dbd3e5d16d (earlier fixed D-region cycle spanner); 919c5493060d11137aaa5b6a784070420e7f9a5d (conditional PD residual factorial law); prior adaptive-cycle-gcd proof (for comparison, not used in new bound). The local zero-kernel caps are not assumed. Sources below rechecked at proof level.

## Statement

Let P prime, N even, K=log_P N in [5/3,42/25], and m=pi(P)-1. Retain actual pairs of distinct primes sqrt(P)<q<r<=P, with q*r | (N-ell) for 3<=ell<=P prime. Write u=log_P q, t=log_P r, s=u+t, w=K-s. As in 322c6ec5, h=.93, delta=1/3000, and g=ceil(16W), where

    W=min(u,h)+min(t,h)-h+(2h/3-s/2)_+ 1_{s<=K-.5}.

In the rest core s>1.10, s<=K-delta, groups g=10,11,12 imply s>1.4925 (the insurance branch is strictly below .5625). Retain those groups and t<=.9991 in three regions, with a boundary assigned to either eligible region only:

    R3: 1.4925 < s <= 1.4999                 (cycle half-length j=3)
    R4: (3K+1)/4+.0001 <= s <= 1.58          (j=4)
    R6: 1.58 <= s <= K-delta                 (j=6).

At K=5/3 the only interior gap in s is (1.4999,1.5001); the cutoff is uniform in K, allowing the gap to grow to .0102 at K=1.68. Let E be the genuine number of retained incidences. Since s>1.4925 and s+.5>K, each incidence gives a unique row and each row at most one such pair. In each of the three regions split by half-open q,r dyads and form the actual bipartite prime graph. There is a subgraph S, chosen purely from topology, dyad tags and region tags, such that

    |S| <= 168 P^(14999/15000) (1+floor(log_2 P))² = o(m),          (1)

uniformly for P>=8^6000, and each omitted edge closes a balanced arithmetic cycle of length at most 12 with a kept simple path of at most 11 edges. Every omitted cofactor v_e=(N-ell_e)/(q_e r_e) is reconstructed by alternating products/quotients of cofactors on its path; moreover the row position ell_e itself is reconstructed exactly by an alternating product/quotient of N-ell_f on that path.

**New position relation, independent of any factor law:** with X_e=ell_e/P, for every omitted edge and its corresponding odd-length path f_1,...,f_l,

    |X_e - (X_f1-X_f2+...+X_fl)| <= eta=12P/N <=12 P^(-2/3).       (2)

Thus the vector of true positions lies within Euclidean distance eta sqrt(E) of a fixed subspace of dimension at most |S| depending only on coarse graph topology and tags. This does not require actual prime vertex labels in the reconstruction matrix. If a proposed joint model conditions on topology and dyad tags, but not on the actual primes or positions (the latter would make independence impossible trivially), it must preserve the exact and approximate relations.

At the lower endpoint K=5/3, the limiting PD(A) field of 322c6ec5 has retained normalized unordered mass at least .21850566349422 > .21, versus >.221 certified for all three groups. This captures the major complementary-band obstruction rather than only the small fixed D rectangle of the older spanner result.

## Proof or derivation

### A. Automatic balance to varying girth and odd-length walk bound

For any simple alternating cycle of length 2k, k<=j, the products of the actual prime-pair denominators on both matchings agree; call the common denominator M. If s_e>=a then M>=P^(ka). Consequently the integer difference of alternating cofactor products has absolute value at most

    [N^k-(N-P)^k]/M <= k P^[1-K+k(K-a)].

For each region jW0-(K-1)<=negative margin, W0=K-a. In R3 take a=1.4925: at largest K it is <=-.1175; in R4 take a=(3K+1)/4+.0001: exactly -.0004; in R6 take a=1.58: <=-.08. Since K-a>0 for a nonempty region, the same upper margin holds for all k<=j. P>=8^6000 makes each bound <1. Thus the products are equal. Multiplying by M also gives the exact product identity for N-ell_e.

For clarity, roles q,r are bipartite copies even if some prime occurs on both sides; the two matching denominators still agree. The graph is simple, since qr>P fixes at most one ell in [3,P]; the global row bound follows since any third prime >sqrt(P) would make a product >N.

Within each region and dyad insert edges in any fixed topology-based order, skipping an edge if there is a kept path of length <=2j-1. The kept graph contains no cycle of length <=2j; its last inserted edge would have been skipped. It remains to prove a uniform bound on its size without assuming all longer cycles balance.

Let z be its edge count and L,R its (nonzero) vertex counts on the q and r sides. If z<=8(L+R), done. Otherwise remove vertices of degree <z/(4L), <z/(4R) on their respective sides, losing <=z/2 edges. In the remaining graph the min degrees exceed 2. The number of non-backtracking walks of length j from a left root is at least

    (z/(8L))^ceil(j/2) (z/(8R))^floor(j/2).

These paths are simple and have distinct endpoints: any repetition or two distinct paths to one endpoint would create a cycle of length <=2j. When j even, the endpoints are left, at most L; when j odd, right, at most R. Thus

    z <= 8(L+R+sqrt(LR)*L^(1/j))         if j even,
    z <= 8(L+R+(LR)^((j+1)/(2j)))        if j odd.

For a nonempty dyad/region choose any actual edge of exponents u,t. Then L<=2P^u, R<=2P^t, LR<=4P^s. Both u,t<=.9991. For the third term the respective P exponents are

    R3: 2s/3 <= 14999/15000,
    R4: s/2+u/4 <= 5s/8 <= .9875,
    R6: s/2+u/6 <= 7s/12 <= .98.

Its constant is <3 in each case. Hence each graph has z<=56P^(14999/15000) and at most 3(1+floor(log_2 P))² graphs are used. This proves (1), with o(m) by PNT, although the exponent saving is small and no practical threshold is inferred. Paths reconstruct both cofactor and N-ell labels by the earlier balanced cycle identity. It is not a result about cycles longer than the selected girth.

### B. New linear row-position estimate and conditional covariance

The exact row product identity on the cycle gives an alternating sum of log(1-ell/N) equal to zero. For x in [0,1/2], the power series gives |log(1-x)+x| <= x². Hence the alternating sum of ell values has absolute value <=2j P²/N, proving (2). This is not a claim of exact additive balance. The genuine finite C4 in 0d9e9e3 (P=1000003, N=10119771550, q=28097,28099, r=120047,120049, cofactors all 3) is in group 11, and its row positions (889873,721291,169591,997) have alternating sum -12. The companion verifies the actual primality and group classification without floating logarithms. Thus using exact additive balance instead of (2) would already fail at a genuine example.

Write Y=B X_S, with rows of B defined by the alternating path (and identity rows on S). Then ||X-Y||_2²<=eta² E deterministically. In any conditional law supported on these identities for a fixed coarse graph topology, dyads and N (but variable actual prime vertex labels), let Sigma=Cov(X). Suppose each position has variance >=1/13 (as would hold asymptotically for uniform discrete prime marginals by PNT/partial summation). Since X in [0,1], variance <=1/4. For omitted edge e,

    Var X_e = sum_i (-1)^(i-1) Cov(X_e,X_fi) + Cov(X_e,X_e-Y_e).

The last covariance is at most eta/2 in absolute value, by Cauchy--Schwarz. For eta<1/1200, at least one path covariance has absolute value >=(1/13-eta/2)/11 >1/150. These give at least E-|S| distinct unordered pairs (one omitted and one kept edge). Furthermore let Pi be orthogonal projection onto range B, of rank <=|S|. Since (I-Pi)Y=0,

    tr((I-Pi) Sigma) = E ||(I-Pi)(X-E X)||² <= E eta²,

where the last E outside eta² denotes number of edges, not expectation. (Equivalently center X-Y and use contractivity of projection.) Therefore tr(Pi Sigma)>=(1/13-eta²)E, and Hilbert--Schmidt Cauchy--Schwarz gives

    sum_{e != f} Cov(X_e,X_f)^2 >= (1/13-eta²)^2 E²/|S| - E/16.   (3)

This is an approximate-rank transfer for positions; ordinary covariance of unrelated edge labels is not assumed to satisfy any upper bound.

### C. Exact entropy obstruction, including without replacement

For an abstract lift given the coarse graph topology, dyad and region labels, N and P, assign E distinct row primes uniformly **without replacement** from the m available. There are (m)_E injections. Conditioning on |S| assigned labels, the exact balanced product identity determines every remaining label uniquely. Hence the probability of satisfying all identities is <=(m)_{|S|}/(m)_E =1/(m-|S|)_{E-|S|}. If E>=.21m this is exp(-Omega(m log m)) because |S|=o(m). Unlike independent row sampling it avoids trivial duplicates. This only refutes a particular uniform-position conditional lifting rule, not an arbitrary dependent lift.

The older cofactor-mark result also strengthens on this domain with a block-dependent mark band. In a dyad Q<=q<2Q, R<=r<2R, put V=K-log_P(QR)>=delta. Every w_e=K-s_e lies in [V-log_P 4,V], so w_e>V/2 at the displayed threshold. Count multiplicities of cofactors' prime exponents in (V/8,V/4]. The conditional PD(w_e) law gives first and second ordered factorial moments log2 and (log2)^2, since two marks total <=V/2<w_e. Thus variance log2>2/3 and maximum atom <.7, by P(M>=1)<=log2<.7 and P(M=0)<=1-log2+(log2)^2/2<.7. This band depends only on the conditioned dyad, not on a hidden exponent in a single edge. For arithmetic cofactors one has log_P v_e<=V, so count <=8. On every omitted path the valuation sum is exactly the alternating combination of kept counts. Under a hypothetical coupling supported on the identities and keeping these conditional margins, the conditional mark covariance rank is <=|S|, with off-diagonal square sum >=4E²/(9|S|)-.49E and a path pair absolute covariance >2/33 for each omitted edge. Conditional independent mark sampling has probability <=(.7)^(E-|S|) of satisfying all identities. These are statements about conditional margins under coarse topology, NOT assertions that one-row PD(A) already implies them or that they hold for actual arithmetic. If one conditioned on all actual q,r,N instead, each row is already deterministic by qr>P, rendering such an independence test trivial; the coarser conditioning here makes the specified lift test non-tautological.

### D. Exact lower mass of relevant PD field

As in 322c6ec5, at K=5/3 the PD(A) unordered density is j(u,t)=3(1_{u>=2/3}/t+1_{t>=2/3}/u). For D=2400 and cell lower corner (i/D,j/D), only count complete interior cells with j>i, upper s<=K-delta, upper t<=.9991, complete containment in one R3,R4,R6 region, and the entire clipped weight in one of groups 10--12. The minimum reciprocal-density cell contribution is

    3*1_{3i>=2D}/(D*(j+1)) + 3*1_{3j>=2D}/(D*(i+1)).

Round each term downward at denominator 10^14. Integer lower numerators by region half-length and group are

| group | R3 | R4 | R6 | total |
|---|---:|---:|---:|---:|
|10|726395309486|7595045344689|465791224357|8787231878532|
|11|0|2644335233253|5722260890027|8366596123280|
|12|0|0|4696738347610|4696738347610|

The total 21850566349422/10^14>.21 is certified using the exact clipped kernel, not the whole area above s=1.4925. Closed boundaries do not affect this diffuse law. At K approaching 5/3 from above the limiting field remains covered (the moving region cutoff converges and the used grid has strictly positive slack except possible null boundaries).

## First unsupported estimate / gaps

The new group-wide compression theorem does not bound the number of actual edges: a correlated row-position assignment may satisfy all the identities. No upper bound on conditional covariance is known here, and one-row factorial/PNT/BV information does not imply conditional variance or independence on a shared topology. The required arithmetic estimate J10+J11+J12<.149 remains open, as does V_(16,rest)^+<=.296. The actual unbalanced-cycle packing of 597832's preceding notes applies to longer cycles and need not contradict these much shorter balance identities. One must not infer all-cycle balance or take a union bound over all possible unknown graphs against unproved random-label hypotheses.

## Quantitative gain (or obstruction)

Previous cycle compression was proved on a fixed high-asymmetric rectangle testing >=.02475 PD mass. The new theorem covers >.2185 PD mass *inside the groups responsible for the global variance obstruction*. It adds exact row-position reconstruction and approximate real linear rank/covariance conditions with uniform error <=12P^(-2/3), including a random-permutation test without replacement. A literal exact additive relation is false, as verified by the earlier genuine C4.

## Proof-oriented bibliography and coverage

Althöfer, Das, Dobkin, Joseph, Soares, *On sparse spanners of weighted graphs*, DCG 9 (1993), pp.84--85, Algorithm SPANNER and Lemmas 1--2, DOI 10.1007/BF02189308, reopened primary PDF via https://link.springer.com/content/pdf/10.1007/BF02189308.pdf#page=4. We use its elementary unweighted greedy spanner, whose full proof is above. Hoory, *The Size of Bipartite Graphs with a Given Girth*, JCTB 86 (2002), Theorem 1, Corollary 1, pp.216--217, DOI 10.1006/jctb.2002.2123; reopened primary PDF https://www.sciencedirect.com/science/article/pii/S0095895602921234/pdf#page=2. Its non-returning walk bound is for min degree >=2, with nL and nR controlled by separately weighted degrees. The pruning and longest-walk counts in section A supply our particular uniform odd/even version directly. No transfer of an unproved graph inference. Bharadwaj--Rodgers, arXiv:2402.11884v4, Lemma 8 Eqs. (6),(7), conditional factorial law already derived for abstract PD(A) in 919c549, not applied to moving N arithmetic distribution. Hughes arXiv:2612.15815v1 Theorem 12, re-read primary https://arxiv.org/html/2612.15815v1, controls sums at x<ah-nu<=2x summed over h with fixed nu and constants depending on nu, in specialized multiplicative bands; no transfer to the moving reflected target or the graph-conditioned joint position law follows. No unverified theorem from the preprint is used.

## Next action and verification

Seek actual two-row/short-path bounds with variable hidden prime labels but shared dyad/topology data, especially control of off-diagonal covariance or of prime positions along balanced path cycles. The exact product identity should be carried through any arithmetic joint lift; the approximate linear relation is available separately for real-valued methods. Companion checks rational exponent margins, certified PD cell lower bounds, factorial/covariance constants and finite C4; no Lean/lake executable. No additional paid call, rerun, main/workflow or budget change.

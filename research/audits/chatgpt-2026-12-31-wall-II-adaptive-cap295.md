# Mur II: adaptive canonical prefix geometry raises the conditional complement cap to 29.5 (and 31 with high-t input)

- Author (lane): ChatGPT coordinator / sieve, PI Idriss Olivier Bado; 2026-12-31 UTC.
- Base main: 715bb7ab8e082dc8b60a26aa5834bc80c33babf2. Read research sprint head cf41ff2adc7f872ed4e41c2210722a69f1fb5d09, issue #1 and PRs #121/#162/#163 before working.
- Dependencies: 2d40b03287822dd96fd909cb160035d017623675 (previous cap26 certificate), e26ab7d3ccd7722903e05eb4ded2bcd429866daa, ff0f3f183bee13d79ba4b431da70e12fa5535d0a (canonical mark events), 0ca9e9b5043e391d273c3d6d1138595bfe5a33c7 (short-residual theorem; analytical audit pending); MIX polygons ed1f6c4 and three earlier rectangles. Harmonic measure 546c4e6da441d5abd3f2254544c60acfcf23e1c7. 
- Status: exact quantitative CONDITIONAL certificate on the I-band, not a new unmarked prime-distribution theorem. Second certificate assumes an extra pointwise MIX cap in t>=.818, proposed independently this cycle using zero-density; that analytic proof is a separate lane and not certified by this note. No global closure.

## Statement
Use notation I={1.291<=s<=1.414, .5<=u<=s/2}, t=s-u, K in [5/3,42/25], weighted actual limiting pair measure W_I=integral_I s h(u,s)du ds. Assume the inherited marked theorem, ordinary BV switch, and cap h(u,s)<=C/[u(s-u)] outside MIX region (MIX=10000/799 on its existing five convex regions).

Then **C=29.5** suffices to imply W_I <= K-.5 -759145529/600000000000, uniformly in K. The margin is .0012652425483. **C=28** suffices even with the FIXED threshold 7/6: W_I <=7/6-15301731353/3000000000000 (margin .0051005771177). These improve the previous C=26 and C=25.35 respectively, with the same inherited arithmetic inputs. No new high-t pointwise cap is needed for these two results.

Separately, IF the new high-t MIX pointwise cap for all t>=.818 on I is valid, **C=31** on the remainder suffices for both W_I <= K-.5-1664999983/200000000000 (margin .008324999915) and W_I <=7/6-3837697309/1500000000000 (margin .0025584648727). Do not confuse this conditional integration with a proof of unmarked cap31 or the new high-t theorem.

## Derivation
The previous certificate used a single K-range and s slabs of width about .01, thereby simultaneously requiring all mark cells to dominate W_max=1.68-a and leave residual >=.01 for R_max=5/3-b. This is unnecessarily conservative. For fixed N and P, K is a parameter; the choice of permitted cofactor events may depend on its finite interval. No averaging over N is needed. Partition K into 8 equal intervals [k_l,k_h]. Partition s by the endpoints 1.291,1.364,1.414 and the points j/4000 for j=5170,5180,...,5650. There are 51 slabs. For each of the 408 boxes recompute the canonical pair and triple regions with W_max=k_h-a and R_max=k_l-b-.01. Requirements and partition of mark factors (including the t<.682 split) are exactly e26ab7d/ff0f3f1, now with these tighter bounds.
- Fixed u,t with s in [a,b] and K inside [k_l,k_h] ensures actual v exponent <=W_max and residual exponent >=.01. The first dominance crossing remains deterministic and pair/triple events disjoint. All group upper/lower margins in the original proof hold with k_l in place of 5/3; their exact inequalities are rerun. All h=2,3 mark cells are on grid Q=2000, lower integrals rounded down.
- When a>=1.364 the single mark band (.182,R_max] has harmonic fraction log(R_max/.182). It is unique because W_max<2*.182 (verified); it is disjoint from the pair/triple regions whose largest factor <=.182. All factors with a prime dividing N have negligible reciprocal mass, by the prior harmonic law. The same uniform error in each of finitely many boxes is o(1), even if K varies with P.
- Thus put H equal to the sum of the three lower harmonic fractions (rounded down once to 10^-9). E_K(s)=2/(s+.5-K), D(s)=2/.1599*log(2s-1)/s and f_all(s)<=(1-H)E_K(s)+H D(s) by the disjoint switch and E_K>D(s). This remains an all-u bound even outside MIX; the geometry depends on K and the s slab only, not on the actual row.
- Intersect with the same pointwise cap column from 2d40b032 (not sum of gains). On the u,s grid 4000 use only covered cells with all four corners in a convex MIX region; overcount triangle boundary cells. For each K box subdivide it further into 10 intervals (80 total), bound E at RIGHT K endpoint and LEFT s endpoint, D at RIGHT s endpoint. Compare each summed upper mass to LEFT K endpoint minus .5 and separately to 7/6. The H used is constant on its original K/s box, so no unverified interpolation or monotonicity of H is used. All s endpoints align with the integration grid. Rational log enclosures and ceiling contribution bounds as in the prior certificate. With the high-t input, add exactly the convex half-plane t>=.818 to the covered regions; do not add a scalar saving.

## Numerical certificate
The companion computes all 408 harmonic masses and all 80 interval upper bounds. It freezes the three reused source blobs by Git blob SHA1, then runs their mass routines at the tighter rational K and s bounds. No float computation enters inequalities. Approximate displayed gaps, all exact check assertions in verifier:
| input | C | min gap vs K-.5 | min gap vs 7/6 |
|---|---:|---:|---:|
| original MIX | 28 | .0182605051633 | .0051005771177 |
| original MIX | 29.5 | .0012652425483 | -.0119014241183 |
| original MIX | 30 | -.0039949674807 | -.0171616341473 |
| + high-t assumption | 31 | .008324999915 | .0025584648727 |
| + high-t assumption | 32 | -.0048735018887 | -.0120101480873 |

Negative entries mean this particular upper certificate fails; they are NOT counterexamples to the arithmetic caps or Goldbach. High-t conditional line verified separately. Original cap29.5 result is independent of high-t proposal, new 4-mark event, geometry packing and harmonic deficit lane.

## Bibliographic matrix / first remaining lock
- Bharadwaj–Rodgers, arXiv:2402.11884, p.6 Lemma 8 and (7) re-opened: simplex factorial correlation density 1/(product of coordinates) under well-distributed sequence assumptions. Here only the separately proved uniform singular harmonic reference measure 546c4e6 is used (not an import of actual prime-labelled row distribution with moving N). 
- Harcos hybrid multiplicative large sieve Theorem 2 and Baier Lemma 11/Thm 12 enter the inherited short-residual proof; no extra analytic lemma or improved level of distribution asserted in this note.
- Hughes reflected moving N branch not used; no citation of an anonymous formalization as a proof. Independent referee should first check the fixed-number marked theorem, including uniformity of small-conductor differencing and treatment of multiplicative group coefficients. 
- The immediate analytical target is now unmarked cap29.5 on uncovered I (or cap31 on smaller remainder if high-t proof valid). Need bounds on complementary s bands and joint deficits before full V_(16,rest)^+<=.296. No finite effective P0 or executable Lean, no paid calls, no changes to main/workflow/reruns.

Verifier commit: 97ea2c34bddfe61e4f418b5618405589d35de22c.

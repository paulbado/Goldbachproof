# Mur II — deterministic rank-one rectangle ceiling and remaining exponent gap
- **Author (lane):** ChatGPT / arithmetic; 2027-01-02 19 UTC.
- **Source:** PR121 e4e1acd1d4a4db9d563580304897b46cc723d88c; main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2.
- **Status:** proved uniform finite upper bound, and conditional consequence for earlier synchronized packing; no closure.
- **Dependencies:** cycle18 synchronized rough growing-grid packing; ordinary Mertens/PNT only in asymptotic normalization.

## Exact upper, including all arithmetic rank-one grids
Let P an odd prime, N even in [P^(5/3),P^1.68], U=P/L^5, L=log P. Define R_x to count each unordered q1<q2 and u1<u2 with q1,q2 odd primes in [P^x,U], u1,u2 positive odd integers and all four q_a u_j in [N-P,N-3]. This overcounts genuine rectangles since it ignores primality of N-q_a u_j, coprime marks, and smoothness. For fixed q=q1 and u=u1 let W=N-3-qu≥0. Write q2=q+2a,u2=u+2b, a,b positive integers. Then 2ua+2qb+4ab≤W, so a,b lie inside triangle 2ua+2qb≤W of area W²/(8qu). Each pair yields disjoint lower-left unit square [a-1,a]×[b-1,b] contained in the triangle. Hence number of pairs ≤ W²/(8qu)≤W²/(8(N-P)). This uses both odd spacings and the common-height corner constraint rather than independent ranges.

For any q, successive feasible odd u are spaced by 2; W decreases by 2q. Their squared sum ≤ P²+P³/(6q): separate the first term ≤P² and bound the rest by the decreasing-function integral of w² over [0,P] divided by 2q. Therefore
R_x ≤ [P³/(48(N-P))] Σ_{P^x≤q≤U prime} 1/q + [P²/(8(N-P))] π(U).
For fixed x in (1/2,1), reciprocal Mertens, U≤P and π(U)≤U yield
R_x ≤ (log(1/x)/48+o(1)) P³/N.
At x=.90 coefficient log(10/9)/48≈.00219501; x=.99 coefficient log(100/99)/48≈.000209382. Endpoint q=P^x adds at most 1/P^x; uniform in N. No AP estimate or singular series. The geometric triangle unit-box argument and monotone sum are proved here; the only asymptotic external input is prime reciprocal Mertens, e.g. Tao, *254A Notes 1: Elementary Multiplicative Number Theory*, Theorem 15 (https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/), same source already audited in cycle18.

## Transfer to growing synchronized rank-one grids
Suppose row-disjoint rank-one k-by-B_j grids of the type cycle18, k≥2, all q≥P^x, total labels E=Σ_j k B_j≥δm. All their C4 are counted in R_x, distinct across grids as labels disjoint. Thus
Σ_j k B_j (B_j-1) ≤ [2k/binom(k,2)] R_x = [4/(k-1)] R_x.
In particular weighted average B_j (weights k B_j / E) ≤ 1+[4/(k-1)] R_x/(δm)
≤ 1+(log(1/x)/(12δ(k-1))+o(1)) P^{2-K} L.
This ceiling is a genuine necessary consequence with explicit coefficient, but not yet incompatible with polynomial grid sizes below exponent 2-K.

One can optimize cycle18's two-column packing, keeping beta=.00205, rho=.02. General parameter condition theta-delta>r rho ensures all but o(m) small-mark weight is packed. With r=2, q≥P^x, quotient levels ≤1+P^{K+theta-2x-2beta}+P^{1-x-2beta}. Group equal cofactor; groups of size <P^tau discard o(B) if tau+max(0,1.68+theta-2x-2beta,1-x-2beta)<delta. At x=.90 choose delta=.181, theta=.222, tau=.082: max=.0979, sum=.1799<.181. At x=.99 choose delta=.270, theta=.311, tau=.262: max=.0069, sum=.2689<.270. Both theta-delta=.041>.04. This improves the previous five-column exponent .025 but sacrifices number of columns. No positive weight guaranteed in these bands. Even tau=.262 does not exceed 2-K≥.32; combinatorics alone insufficient. First lock remains a prime-specific uniform improvement to rectangle ceiling or exclusion of smaller-q/large-mark branches.

## Audit of carried sprint memory
The structure note Theorem 1 determinant argument (eqs 12–15) is sound in its exact cap-26 support: alternative vector z with cofactors ≤W, anchor actual maximum v0, determinant ≤D_r; nonproportionality implies gcd(v0,z0)≤D_r and residue classes give at most 3D_r distinct actual cofactors. Distinctness uses rv>P, valid there. Theorem 4's large-g common-neighbor argument requires r≤P^.66 for g≥P^{1/150}; cannot import to the cycle18 triple rainbow graph where cofactor u has exponent up to .68 and private large color. The deficit note Theorem C's ordered rank-one localization with both factors ≤P/L^12 is different from general rainbow incidences; its degree peeling/occupied block area count gives no prime-specific upper. No counterexample to these carried elementary restrictions identified; neither implies the needed global upper.

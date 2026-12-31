# Omega: unconditional two-parameter maximal large sieve
- PI Idriss Olivier Bado; ChatGPT harmonic lane; 2026-12-31 20 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint ccd2031a2d1e4a3f3cffe7ae652ad5619852f1fa; issue #1, Claude #170/#171. Extends earlier omega-factorable-uniform and omega-short-window-saturation notes.
- Status: partial classical theorem pending referee; no pointwise Omega or Mur II. Lean unavailable. No paid calls/rerun/main edit.
- Dependency: Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), 119–134, Thm 1 (1.4), §2 duality, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf; Chebyshev; PNT and weighted Mertens.

For P>=4, .5<=theta<=1 put R=sum_(sqrt(P)<q<=P^theta prime) log(q) #{odd primes ell<=P:ell=N mod q}; C(P,theta)=m(P)/P * sum_(sqrt(P)<q<=P^theta prime) log(q)/q, m(P)=#odd primes<=P. For ANY H-consecutive integer interval I and 4<=A<=B, absolute implicit constant:
    sum_(N in I) sup_(A<=P<=B,.5<=theta<=1) |R/P-C|^2
      << (H/A+B) log(2B)^7.                             (M)

Proof. First Y<=P<=2Y. Partition q in (sqrt(Y),2Y] into disjoint truncated shells [Q,2Q), Q=2^j sqrt(Y), Q²>=Y. For subblocks U of shell primes and V of odd prime labels <=2Y let
D(U,V;N)=sum_(q in U) (log q)/q sum_(1<=a<q) e(aN/q) sum_(ell in V)e(-a ell/q).
By orthogonality this is exact centered incidence. Reduced fractions a/q are circle-separated >=1/(4Q²). Dual MV on I gives
    sum_N |D|² <= (H+4Q²) sum_(q in U,a!=0) (log q/q)^2 |sum_(ell in V)e(-a ell/q)|².
Forward MV on all shell fractions and integer labels 1..floor(2Y) bounds unweighted coefficient energy by (2Y+4Q²)|V|. Both inequalities permit arbitrary I location, via phases.
Pad ordered prime lists with zero entries to powers of two; dyadic trees have depths D_q,D_l<=2+ceil(log_2(2Y)). Any prefix decomposes into at most D_q or D_l disjoint blocks. At fixed pair of levels sum dual bound over all rectangles, merging U first then applying forward bound separately per V. Since (2Y+4Q²)/Q²<=6 and sum_V |V|=m(2Y)<<Y/log(2Y), we get
    sum_(rectangles at fixed levels) sum_N |D|² << (H+Q²)Y log(2Y).
Bilinearity and Cauchy over at most D_q D_l rectangles, followed by summing over all levels, cost at most (D_q D_l)^2. Hence
    sum_N max_(prefixes U,V)|D|² << (H+Q²)Y log(2Y)^5.
In each shell admissible q interval is difference of two prefixes, ell endpoint one prefix. Sup of centered R/P <=2/Y times sum of shell prefix maxima. Cauchy over O(log(2Y)) shells and sum Q²<<Y² gives norm squared <<(H/Y+Y)log(2Y)^7. Cover [A,B] by [2^j A,2^(j+1)A] for 2^j A<=B. Max squared <=sum of squares; sum 1/Y<=2/A, sum Y<=2B. This proves (M).

Consequence. For X<=N<=2X, 5/3<=log_P N<=2-epsilon, fixed 0<epsilon<=1/3, choose A=X^(1/(2-epsilon)), B=(2X)^(3/5). One common exceptional set across all eligible P and theta at tolerance t has cardinality << t^-2(H X^(-1/(2-epsilon))+X^.6) log(2X)^7. For H comparable X and t=X^-kappa, 0<kappa<.2, this is O(X^(.6+2kappa)log^7 X), sublinear. Shrinking tolerance relative to exact C, NOT theta-.5; by PNT with remainder and weighted Mertens, C=theta-.5+O(1/log P) uniformly theta. Thus for fixed 0<eta<2/3, sufficient Omega bound R(P,1,N)<=(K-.5-eta)P holds for every eligible P outside O(X^.6 log^7 X) heights for large X. This removes F, not an improvement of its earlier conditional exponent .48912.
First lock: eliminate exceptional heights or prove deterministic pointwise weighted incidence. No guarantee for a specified height; no Goldbach closure. New maximal two-parameter bound avoids interpolation loss and covers full q<=P without factorable F or moving-target Hughes.

## Numerical regression
Python fractions and float logarithms: 2552 rectangular-prefix cases checked for P=17,31,67,127, eleven even N in [2P,2P+20], every modulus prefix and label prefixes 0,1,floor(m/2),m. Direct centered incidence agrees with sum over dyadic rectangles to 1e-10. This verifies the decomposition, not the asymptotic estimate. No counterexample to this identity. Lean/lake unavailable. The large-sieve absolute constant is not extracted, as noted; effectivity still open.

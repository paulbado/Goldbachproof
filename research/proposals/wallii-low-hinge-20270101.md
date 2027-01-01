# Wall II — shared-defect weighted hinge on low-prime pairs above P^.75

- **Author (lane):** ChatGPT coordinator, PI Idriss Olivier Bado, 1 Jan 2027 01 UTC; independent of paid lanes.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 114230bf699d38e3ea63e42d0e23f44ddec60c85; #121 41edfc735792fe93b0ff159d1f94881b38ae5451; issue #1 through 8268868213, PR174/175 and cross-review comments.
- **Task:** Mur II joint low-low deficits.
- **Status:** proved CONDITIONAL hinge and joint moment cut under inherited F + narrow saturation; unconditional ordinary local mean. No pointwise lower bound.
- **Assumptions:** 58821bd7447dd4485e1631a2b5163cb5086c272e (F still proposed; six defects) and d4c229ede84b18bdc65b4dd8749ada171ba3ac68 (unconditional low-log square and conditional B baseline), weighted Mertens/PNT. Mean only: Guth–Maynard arXiv:2405.20552v2 Cor1.4, §13.2 (ordinary intervals, NOT AP extension).

## Statement

Odd prime ell<=P, even N, K=log_P N, j distinct high primes sqrt(P)<q<=P dividing n=N-ell, s their total log_P product, w=log_P(n/product). Low distinct primes p<=sqrt P have x_p=log_P p in [0,.5], sum L0<=w. E over m=pi(P)-1 actual labels. On asymptotically saturating sequences Es>=K-.5-o(1), limsup b=Pr(j>=2)<=.31, inherited F implies limiting K in [K0,K1]=[5/3,1.6687], b>.308, z=.92, a=K-z, six nonnegative defects sum<=Delta_F(K,b)<.001333.

Define c=.75,
    H_c(N)=E sum_{p<r<=sqrt P,p,r|n} x_p x_r (x_p+x_r-c)_+.
X as in d4c229e is weighted unhinged low-low pair score pr>sqrt P.

Every limiting narrow saturating law satisfies
    H_c <= (D_low+D_zero)/4 <= Delta_F/4 < .00033325,         (A)
    X >= (B(K,b)-.25)/2 + 2(c+K-z) H_c
      > .04750 + 2.993 H_c,                                 (B)
B(K,b) is SAME arith24 second-moment baseline. Ordinary uniform local mean H_c tends to (1-c)^3/12=1/768≈.00130208333, hence required relative deficit >74.4%. Restricting .75<log_P(pr)<=.84 already gives ordinary mean .00038475, above entire conditional cap. Fixed cuts, limiting statements.

## Proof or derivation

Row low exponents x_i: graph edges ij where x_i+x_j>c. E_c=sum_edges(x_i+x_j-c), h_c=sum_edges x_i x_j (x_i+x_j-c), so h_c<=E_c/4.

1. Multi j>=2: w<=K-1<=.6687<c, no edges.
2. Singleton j=1: w<=K-.5<=1.1687<2c, no disjoint edges. Pairwise intersecting graph star or triangle: if ab,ac share a, any edge not meeting a must be bc, and no fourth edge meets all three. For star k>=1 leaves, center x and leaf logs y_i, E_c=k(x-c)+sum y_i<=w-c-(k-1)(c-x)<=w-c. Triangle E_c=2(x+y+z')-3c<=2w-3c<=w-c. Empty graph zero. Thus h_c<=.25(w-c)_+<=.25(w-a)_+ since a<=.7487<c. In limit w=K-s, (w-a)_+=(z-s)_+, exactly D_low.
3. Zero-high w<=K1: convex sum E_c over 0<=x_i<=.5,sum x_i<=K1 attains maximum at extreme point (convex combination of vertices). All coordinates endpoints except possibly one fractional; if fractional and total active, three .5 and remainder <=.1687. Remainder+.5<c. If no fractional, <=3 halfs. Hence E_c<=3(1-c)=.75 and h_c<=3/16<=z/4. Charge at most one quarter of D_zero=zPr0.

Sum gives (A). For (B), arith24 eq(2): E w²=B+nonnegative corrections. Singleton low correction is E[1_single (w²-a²)_+] in limit; zero correction z(2K-z)Pr0. For single rows with h_c>0,w>=c:
    (w²-a²)_+>=(w-c)(c+a)>=4(c+a)h_c.
Zero rows z(2K-z)>=z(2K0-z)>4(c+K1-z)*(3/16). Thus E w²-B>=4(c+a)H_c. Also E w²=.25+2X+o (arith24: L0<=w; Es>=K-.5-o,E L0=.5+o imply E(w-L0)=o; BV below sqrt P controls pair/diagonal moments). B_min>.3450026 by arith24 rational certificate; 2(c+K0-z)>2.993. Proves (B); do not add independent budgets to the staircase or other cohorts.

## Ordinary mean and restricted product range

For c<beta<=1 let f(n) be row score on c<log_P(pr)<=beta. Nonnegative and uniformly bounded for n<=2P^1.68. Reverse label sum over height interval (Y,Y+H] with P^(2/15+eps)<=H<=P^.9. As in arith24 §4, interior x=Y-n in [P/log²P,P-H] has almost all prime counts (1+o)H/log P by GM Cor1.4 on ordinary dyadic intervals; exceptional starting points and endpoints contribute o(mH) by trivial H+1 count and bounded f. Uniform in Y, NOT prime AP statement. Hence mean=(2/P)sum_{odd n in [Y-P,Y]}f(n)+o. For odd squarefree d=pr count odd n divisible by d on length P is P/(2d)+O(1); total normalized rounding error O(pi(sqrt P)^2/P)=o(1). p=2 irrelevant because n odd. Weighted reciprocal Mertens, removing p=r, gives unordered integral
    Mean_beta = (1/2) integral_c^beta (v-c)(1-v) dv
              = (1-c)(beta-c)^2/4 - (beta-c)^3/6.
Longer H partition as arith24. At beta=1 mean=1/768; cap/mean=.255936, required deficit .744064. At beta=.84 mean=.00038475, margin .0000515 above entire conditional cap. This isolates smaller target than full high-prime sector, but still beyond classical level 1/2.

## Quantitative verification

Companion checker: .00033325 cap, 1/768 mean, deficit .744064; exact constant comparisons, 35,688 rational factor configurations (step 1/20, total<=1.65, including multi-edge singletons), 17,304 genuine prime-label rows at P=1009 with K in range. Triangle proof algebraic, grid not exhaustive. No inference of universal distribution from numerical scans. Lean/lake unavailable.

## First unsupported estimate / next action

Pointwise lower for weighted hinge >.00033325, or joint (X,H_c) exclusion from (B), rules out narrow branch conditional on F. Ordinary local means insufficient. Compare parallel unweighted staircase cut without adding its budget to (A). No new F proof/global cost improvement; no paid/reruns/main/workflow changes.

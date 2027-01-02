# Mur II — BV-corner moments and monotone transport dual

- Lane: arithmetic/combinatorics, PI Idriss Olivier Bado, 1 January 2027, 05 UTC.
- Source: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 69cae22d66d6118049a7c6af5a4733a3b29b1b5e and sprint 2af6063368933daaf08f8e957ad0e532ebf089f7; issue #1 through 8273108429, PR #176/#177. Mathematical parents: F/six-defect interface 58821bd7447dd4485e1631a2b5163cb5086c272e; angular02, angular03, arith03/04, angular04.
- Status: proved stronger conditional necessary angular excess with F/narrow-saturation assumptions; unconditional genuine-statistic sparse counts. Pouly cap separately provisional. No closure of Mur II, F, Omega or Goldbach. No paid API/rerun/main/workflow change. Lean/lake unavailable.
- Checker: arith05-corner-moment-transport-20270101.py.

## BV-corner moments

Use angular02's notation: P prime, N even, P^(5/3)<=N<=P^B (fixed B), expectation over m=pi(P)-1 odd prime labels ell<=P, t_p=log_P p, S=S_c=sum_{p<=P^c, p odd prime, p|N-ell} t_p. For fixed c>0 let Y=S/c. Define M_0=1, M_k=sum_{j=1}^k binom(k-1,j-1) M_{k-j}/j, the complete reciprocal moment, not a claimed law of Y. Set T_d=(max(0,d-1/(2c)))^d/d!. For each fixed k with kc<1, uniformly over heights,

    M_k - sum_d Stir(k,d) T_d - o(1) <= E Y^k
    <= M_k + sum_d Stir(k,d)(2/(1-dc)-1)T_d + o(1).

Stir(k,d) counts partitions into d blocks, 1<=d<=k. Thus degrees up to 10 are usable for c=.068,.069,.071,.074 even though 8c,9c or 10c exceed .5.

Proof: group equal primes among k labelled positions. For partition block sizes r_i, the normalized weighted reciprocal measures converge by Mertens to y_i^(r_i-1) dy_i on [0,1], y_i=t_p/c. Distinctness removes o(1): largest reciprocal atom tends to zero (split finitely many small primes and large primes), total masses bounded. Full reciprocal contribution per partition prod_i 1/r_i; grouping the block containing position 1 yields M_k. Below sum_i c y_i=.5, ordinary BV gives equality of true and reciprocal contributions away from a fixed epsilon strip; each product modulus has <=k! representations per partition, weights <=1. The strip has reciprocal and true mass O_k(epsilon) by product Mertens and bounded compact BT; let P tend to infinity then epsilon to zero. In omitted region put x_i=1-y_i. Density prod y_i^(r_i-1)<=1 and region contained in nonnegative simplex sum x_i< d-.5/c, volume T_d. BT gives true contribution at most (2/(1-dc)+o(1)) times reciprocal mass, and true contribution nonnegative. Nonreduced q contribute o(1) since total distinct tuples O_k(P^(dc)), <=d labels per tuple and dc<1; reciprocal mass of tuples having a prime divisor of N is o(1) since sum_{p|N,p<=P^c} t_p/(p-1)=o(1) uniformly (split at P^epsilon, Mertens below, sum_{p|N}t_p<=B above). Summing lower and upper errors per partition proves theorem. No independence nor beyond-BV estimate invoked. For Q(x)=sum q_j x^j, x=Y/3, obtain expectation lower by dividing lower moments by 3^j for positive q_j and upper moments for negative q_j. All parameters fixed.

## Direct transport dual

On each limiting narrow-saturation law in angular02/arith04: K in [K0,K1]=[5/3,1.6687], b=Pr(M) in (.308,.31], M is multi-row (>=2 distinct high primes); E w=.5, 0<=S<=w<=K and V_c=E[(w-.5)S]. Inherited multi cap on [0,u], u=.072: nu(dw)=2dw/(.5-w). Inherited F high singleton cap t in [z,1], z=.92: Gamma_K(t)=12/[t(6-K-3t)], with w=K-t. Outside high singleton and multi rows w>=K-z. Write a_i=K_i-z, Gamma_1=Gamma_K1.

Find increasing piecewise-linear G, rational lambda, polynomial Q such that for EVERY 0<=S<=w<=K1,

    (w-.5)(S+lambda) >= Q(S/(3c))+G(w).                (D)

Then V_c>=E Q+E G since E w=.5. Lower bound E G by

    int_0^u G(w) nu(dw)+(.31-nu([0,u]))G(u)
    +int_z^1 G(K0-t) Gamma_1(t)dt
    +(.69-int_z^1 Gamma_1(t)dt) G(a1).                 (R)

Proof: on M expand bG(u)+E[(G(w)-G(u))1_M]; outside [0,u] correction is nonnegative; inside difference <=0 so upper cap yields lower. On non-multi rows expand (1-b)G(K-z)+int_z^1 [G(K-t)-G(K-z)]d tau(t), as a lower bound; integrand nonpositive, replace tau with Gamma_1. In combined bound b coefficient G(u)-G(K-z)<=0, minimize b=.31. Then positive integral use K0, negative endpoint coefficient .69-int Gamma_1<0 (checker) use K1. No defect budget consumed, no square compensation or B0 required.

Exact verification: for fixed S the slack in (D) affine in w on each knot cell intersected with [S,K1], so minimum at fixed knot w_j or diagonal w=S. On each fixed knot check slack polynomial for x=S/(3c) in [0,w_j/(3c)], on diagonal check polynomial on each knot interval. Strictly positive rational endpoints and zero exact real roots by Sturm. 363 intervals per certificate. All G knots/slope monotonicity exact rational; floating search only generates candidates, not used in proof. (R) affine integrals evaluated with log brackets via atanh series j=0,...,31, error <=2v^65/(65(1-v^2)), v=(r-1)/(r+1)>=0, outward rounding 10^-18. Q moment error bounded coefficientwise as above.

## Certified results and next lock

W_{c,h} as angular03 includes sqrt(P)<pr<=P^(.5+h), p<=P^c,r<=sqrt(P), weighted by t_p t_r and normalized by m. Subtract upper tail int_h^c (c-x) C(.5+x)dx with right-endpoint cap on cells 10^-5, exact linear area and outward rounding. MV C(alpha)=2/(1-alpha), published IW C=8/(6-7alpha), provisional PO C=2/(2-2.5alpha); see angular03/04 compact-uniform cap and exceptional-modulus audit. Values displayed rounded, exact comparisons in checker.

| c | cap | h | V lower | tail upper | W lower | baseline ch-h^2/2 | threshold |
|---|---|---|---|---|---|---|---|
| .068 | MV | .02988 | .00477028891269 | .00317812720077 | .00159216171193 | .0015854328 | .001591 |
| .069 | MV | .02995 | .00496645899223 | .00333793013488 | .00162852885735 | .00161804875 | .001626 |
| .071 | IW | .02435 | .00536245581774 | .00392476314756 | .00143769267019 | .00143238875 | .001436 |
| .074 | PO provisional | .01795 | .00595533849630 | .00478396685676 | .00117137163955 | .00116719875 | .0011705 |

With ordinary MV only, narrow reduction to .52988; genuine statistic excess count O_B(P^.05976), moving radii O_B(T^.035856). Published IW cutoff .52435, fixed/moving exponents .0487/.02922. Provisional PO cutoff .51795, exponents .0359/.02154. Comparison radii ratio <=1.0005, subtract lower-cut shell o(1) by BT (angular03), comparison thresholds .001590/.001624/.0014345/.001169 remain above baselines; exact checked. Counts unconditional for genuine statistics, inclusion of limiting narrow saturating sequences conditional on F. Not emptiness, no optimization claim.

All 1452 exact polynomial interval checks and threshold comparisons passed, plus 4000 synthetic row tests. Finite diagnostics are not proof of BV, F or any asymptotic. The new work is not just a parameter sweep: explicit corner error allows degrees beyond strict BV moment cutoff, direct dual uses marginal caps rather than compensated hinges.

Primary sources: R. C. Vaughan, The Bombieri-Vinogradov theorem, p.3 (maximal reduced-residue and prefix), https://personal.science.psu.edu/rcv4/Bombieri.pdf; Montgomery-Vaughan 1973, The large sieve, Thm2 p.121 https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf; Iwaniec 1982 On the Brun-Titchmarsh theorem §1 (1.9), §3 Thms5-6 pp.105ff https://www.jstage.jst.go.jp/article/jmath1948/34/1/34_1_95/_pdf/-char/en (uniform compact-profile derivation in angular03). Pouly/Hexagon preprint profile is separately provisional per angular04/sieve04, not independently verified here. The corner simplex and affine extremization are elementary fully proved above, not external transport theorem.

First unsupported estimate: uniformly W_(.071,.02435)<=.001436, or genuinely prime-specific exclusion of remaining sparse exceptions. With proposed PO cap, W_(.074,.01795)<=.0011705. F, broad b>.31, other bands, Lemma Omega and effectivity remain independent open tasks.

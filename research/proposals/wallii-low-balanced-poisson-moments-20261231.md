# Mur II — low balanced pointwise caps by primitive Poisson and common-zero moments
- PI Idriss Olivier Bado; ChatGPT sieve lane, 31 Dec 2026 23 UTC.
- Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; initial sprint 45b4d5b9b5776c5203d4f99dffae6b6014c9e7bb; issue #1 through 8264629442, #172/#173 read. Dependencies 4d321c58f6ca5a306370a6bb868c7602fe27a466 (switched remainder, label square), d2c88c53418babdad31b948deb2822c00fd79c1d (Poisson), ed30437f04f787c2fb276b45e9c80725a7006d88 and d22e7b et seq. (earlier common-zero kernel). No terminal-band overlap.
- Status: new pointwise partial asymptotic proof proposal plus exact rational margins, independent audit pending. Direct part uses no zero density; enhanced part uses published Montgomery/Huxley; no D/F, unverified 1103 extension, almost-all inference. No global Mur II/Goldbach/effective cutoff. No paid calls/reruns, main/workflow changes; Lean unavailable.
- Primary sources read: Montgomery–Vaughan *The large sieve* Mathematika 20 (1973) Thm1 (1.4) p119 https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf; Montgomery *Zeros of L-functions* Invent. Math. 8 (1969) pp346–354, https://www.mathnet.ru/eng/mat564 first scanned page (4),(5), for aggregate primitive Q>=1,T>=2; Huxley *Large values of Dirichlet polynomials III* Acta Arith. 26 (1975) p438 (2.23) https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf#page=3 and p436 (2.2), q0=1, sigma>3/4, fixed additive epsilon. Ordinary PNT and divisor moments, primitive Gauss identity, Poisson and classical smooth Mellin explicit formula.

## Statement
P→infinity through primes, N even, K=log_P N in [5/3,1.68], prime dyads q~Q,r~R with u=log_P Q,t=log_P R,s=u+t, .5<=u<=t<=.6801, 1<=s<=1.30. Write J=sum_(q,r) #{odd prime ell<=P: qr|N−ell}, H=(pi(P)−1)(sum_q1/q)(sum_r1/r).
Uniformly J/H<=2/lambda_P+o(1), lambda_P=(3−K−s)/3−.00021. This direct cap requires no zero theorem. Further levels obtain J/H<=2/lambda+o(1):

|s band|lambda|
|---|---:|
|1–1.02|.115|
|1.02–1.04|.105|
|1.04–1.06|.100|
|1.06–1.08|.095|
|1.214–1.250|.120|
|1.250–1.270|.110|
|1.270–1.290|.103|
|1.290–1.300|.095|

Min-combine caps. In 1.225<=s<=1.25 the older cap 4000/119≈33.6134 drops to 50/3 (50.4% improvement); overlap extends through 1.30. Direct formula fills omission at low s≈1, table adds [1.214,1.225]. No claim that any profile saturates these upper bounds.

## Switched remainder and primitive Poisson
Only label Selberg square, lcm d<=P^lambda, q,r>d. For d squarefree put b0=(d,N), e=d/b0, v=b0 v1; qrv1=N/b0 mod e unit congruence. Expand characters mod e, primitive f|e, e=fk, Mobius-remove extra unit condition on v1 with c|k; substitute v1=c n. Smooth row W(qrv/N) with integral (1+eta)P/N, smooth dyad weights majorizing primes (log q/log Q and similarly r) and cofactor cutoff equal 1 over attained continuous and discrete range. Let F=P^a, bc=b0c=P^gamma, X=N/(QRbc)=P^x, x=K−s−gamma, a+gamma<=lambda. Normalized polynomials A,B,C lengths Q,R,X, same primitive chi and same time sign. Exact Mellin reduction as audited in 4d321c58 yields relative remainder P^o(1) times sum_(b0|N,k,c|k,F) (Fbc k)^−1 sum_(f~F)sum_chi* integral_|tau|<=P^h |ABC'|, h=K−1+eps, eps=.00001. C' subtracts continuous mode for f=1. Its integral against W equals (N int W)/(bcqr); sum_(c|e)mu(c)/c=phi(e)/e restores exact main (N int W)/d times harmonic q,r sum. Divisor weights and outer sums after 1/k cost P^o(1), arbitrary-power Mellin tail as T=P^h exceeds N/P by fixed power. Hybrid LS by primitive Gauss expansion of MV (1.4) and Plancherel log-localization yields normalized norm squared <=P^o(1)(1+F²T/Z), multiplied in general by raw squared coefficient norm/Z.

New: primitive Poisson on C, not residue-wise second derivative. Gauss factor 1/sqrt(f) times normalized oscillatory integral phase tau log v−2pi jXv/f, smooth compact positive support. f=1 omit exact zero mode, nonprincipal zero mode vanishes. For Y=|tau|>=P^.01, O(fY/X) nonzero possible stationary modes when ratio bounded below. Each integral O(Y^-1/2): split at distance Y^-1/2 from potential derivative root, integrate by parts outside since second derivative comparable to Y. Other modes save arbitrary inverse powers of max(Y,|j|X/f), summable. If ratio small no stationary nonzero mode. X/f>=P^(5/3−1.30−.12)=P^.24666 ensures arbitrary-power tail. Thus
```
|C'|<=P^o(1)sqrt(fY)/X+O(P^-M)           (P)
```
for any fixed M; at |tau|<=P^.01 all nonzero modes power-negligible since f(1+|tau|)/X<=P^(-.2366). This retains sqrt(f) gain over residue-wise second derivative.

Separate hybrid LS on A,B with (P), D=h+2a, exponent after Fbc is .5[(D−u)_++(D−t)_+]−a−gamma+.5(a+h)−K+s+gamma. Bound by
```
E_D=max(1.5a+.5K−1.5+s/2+1.5eps,
        .5a−1+eps+(s+.6802)/2,
        s−K/2−.5+eps/2).
```
Cases both, single (either), neither active. tmax=.6802 permits endpoint slack. For a<=lambda_P both-active <=−.0003; single <=−1/2−K/6+s/3+.6802/2−.000095 <−.0044; neither <−.03332. This proves direct estimate no zero-density.

## Larger levels: power-removal and common-zero assembly
Earlier ungrouped proper-prime-power replacement can fail at D>1.5u. Group proper-power error with C: smoothed Lambda/log Q vs genuine prime polynomial differs at O(Q^(1/2+o(1))) terms, coefficients P^o(1). Convolution with C gives O(Q^(1/2+o(1))X) input pairs, representation multiplicity <=divisor bound P^o(1), normalized coefficient squared norm <=P^o(1)/(Q^(3/2)X). Extra Q^-1/2 in squared norm vs ordinary AC; Cauchy with B gains Q^-1/4, swap for replacing B. High-frequency C continuous term negligible. Mixed exponent before gain
```
E_mix=max(−a−gamma,(h−t)/2−gamma,(h−K+t−gamma)/2,h+a−K/2−gamma/2)
```
(and swap u,t). Max <=.090055 on u,t>=.4999, K<=1.68, a+gamma<=.12. Gain >=.124975 leaves >.0349. This handles polynomial conductor without assuming D<1.5u.

Smoothed Lambda Mellin explicit formula from Re=2 to Re=−1/2: functional equation controls L'/L on latter line by O(log(f(|Im|+3))) using absolute convergence on Re=3/2. Smooth Mellin decay removes distant zeros |gamma_rho|>2T by arbitrary powers and unit-interval zero counts. At |tau|>=P^.01 the pole contribution and distant low ordinates negligible; trivial zeros and contour residual O(P^o(1)/Q), similarly R. Each retained zero term <=P^o(1) Q^(beta−1) (1+|gamma_rho−tau|)^−2. Pair residual with BC by hybrid LS and Cauchy over conductor/time mass <=P^(D+o(1)), exponent after prefactor <=−u−gamma+h/2+(D−K+u+gamma)_+/2. D<=.92001,K−u−gamma>=.866466...,u>=.4999,h<=.68001, margin >.133. Same for B, double residual exponent <−.0797. This avoids reusing old small-conductor guards.

Same-primitive common zero kernel w_rho=(1+|gamma_rho−tau|)^−2 has sum O(L). Since Q^(beta−1), R^(beta−1) both increase in beta, weighted Chebyshev covariance (sum pairwise products of differences) bounds product of weighted sums by (sum w) sum_rho w_rho P^(−s(1−beta)); no zero independence. Stratify beta with width <=1/L, b=1−sigma in [0,.5]; beta<.5 aggregated b=.5 with trivial count. W_b weights of stratum have sup <=P^o(1), integral in f,chi,tau <=constant times stratum count. Exact published count exponent <=D d(b)+o(1), where
```
d(b)=min(2b/(1−b),3b/(1+b),
         max(3b/(2−3b),2b)+.000001 if b<.25).
```
Montgomery minimum picks valid branch (transition b=.2). Huxley (2.23) includes fixed additive epsilon .000001, only b<.25; at b=.25 Montgomery .6 matches min, d(.5)=1; d nondecreasing. No fake pure-log density bound, no VK/Siegel input needed (fixed negative exponents even b=0 at non-direct points).

For k=1,...,5 normalized C^k length O_k(X^k) and d_k raw coefficients; divisor moments d_k²<=d_(k²) and hybrid LS yield integral |C|^(2k)<=P^o(1)(1+P^D/X^k). Hölder against W_b yields after Fbc
```
E_k=−a−gamma−s b+(1−1/(2k))D d(b)+(D−k(K−s−gamma))_+/(2k).
```
Nonincreasing in gamma, so upper at gamma=0. Alternatively pointwise (P) against same zero weights gives
```
E_C=−a/2+h/2−K+s+D d(b)−s b
```
independent of gamma. E_D controls full original integral, not zero stratum: if E_D saves for fixed parameters use it directly; otherwise every b must admit other saving. Certificate proves min(E_D,E_C,E_1,...,E_5)<−.00005 uniformly over each table row, which has exactly that quantifier.

## Rational cover, Selberg conclusion, first remaining lock
Companion dc60dff40b5f0a4123168c3edaca1be8735f70e0 recursively bisects rational closed boxes (K,s,a,b), b separately [0,.25],[.25,.5]. On each box d(b)<=d(b_U), negative product uses −b_L s_L. E_C maximized on K,a endpoints with positive s term s_U. E_k upper at gamma=0 is convex in K,s,a (affine plus positive part of affine), thus maximum on vertices. E_D affine maxima at endpoints. Accept only if some bound <=−1/20000, otherwise bisect. All eight rows PASS with respectively 64,44,60,100,2124,1038,4744,1089 accepted boxes; this is a rational covering, not sample. Strict margins absorb O(1/L) dyadic endpoint slacks/smooth enlargements. No Lean.

As in 4d321c58 §5 finite label square z=P^(lambda/2) exact norm 1/G(z), G=sum_(j<=z)mu²(j)/phi(j)=log z+O(1); y_j=mu(j)/(phi(j)G), inverse lambda_d/d=sum_(d|j)mu(j/d)y_j. Collected LCM coefficients divisor-bounded; small labels ell<=z cost O(z) since only boundedly many q,r>=P^.4999 divide N−ell. Inserting uniform power-saving divisor remainder gives 2/lambda, eta↓0 for smooth dyads. Ordinary reciprocal-prime PNT gives limiting density cap/(ut); unordered q<r once on half-plane. No arbitrary marked cap. First global lock: combine with actual complementary and marked deficit constraints without overlap, establish weighted uniform <7/6. Need independent audit of large-conductor proper-power grouping and Poisson/common-zero assembly. Does not improve global certified cost automatically, no closure. Campaign last known run 53029641861, 12 calls/$7.075790 prior estimate, no new paid calls/reruns in this lane.

# Ω: common local good heights for nearby real cutoffs and progressions
- Author: ChatGPT coordinator / PI Idriss Olivier Bado, 31 Dec 2026 17 UTC.
- Base: main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint e0605386642948cfa760ad3ed247dac1d4bafa0c; #121 8a270d1c88eccba83df4dffe569683f1d4eca720.
- Task: issue #1, moving-cutoff Ω. Status: partial asymptotic proof (i),(iii); (ii) additionally conditional on inherited short AP lemma pending independent review.
- Inputs: PNT/prime Mertens, Guth–Maynard [Cor.1.4](https://arxiv.org/html/2405.20552v2), near-one audit f9ae488b; Montgomery–Vaughan [The large sieve](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf), Thm1, §2 duality, Thm2 (1.10) p.121 short BT; 9804385e89357df693a96644ed830d645e700ac3. (ii) only e0605386 §2 (1), MV III Cor28.2, Khale (3.3), Siegel. No F/D inputs.

## Statement
Fix k≥5/3, k≤2−epsilon, 0<eta<k−1, c≥1 fixed, Q=cP, P→∞ real. E={X+dj:0≤j<M} in [Q^k,P^(2−epsilon)], X,d even, d>0, M≥P^rho, rho<1. B: heights failing R_1(p,N)≤(log_p N−.5−eta)p at some real p∈[P,Q] (R_1 as in 9804385e). D=(k−.5−eta)/c−rho/2>0. Then limsup_P sup_E #B/M≤A(1−rho)/(2D) for (i) d=2,rho>2/15,A=1; (ii) d≤log^B0 P fixed B0,rho>1/6,A=1; (iii) 1/2<rho<1,d≤P^sigma fixed sigma<1−rho, 2^(2 omega(d))≤log^(1−delta0)P fixed delta0∈(0,1), A=2/rho. Uniform all X,d,M,p, empty bands vacuous.

## Proof
T_1 enlarges ell≤Q and sqrt(P)<q≤Q. Positivity R_1≤T_1 for all p; derivative of (log_p N−.5−eta)p=K_p−.5−eta−K_p/log p>0. Failure implies T_1>((k−.5−eta)/c)Q. T_theta restricts q≤Q^theta, .5<theta<(1+rho)/2. Constant mode=(theta−.5+o(1))Q. All q>sqrt(P) coprime d eventually; reduced frequencies da/q spaced ≥Q^(−2theta). Forward LS on dyad q~U≥sqrt(P)/2 gives energy ≤(Q+4U²)m_Q, m_Q=pi(Q)−1, multiply by (log q/q)² and sum dyads yields O(Q log²Q). Dual LS gives sum_E|T_theta−C|²≪(M+Q^(2theta))Q log²Q; fraction T_theta>(theta−.5+h)Q=o(1), h>0 fixed.

Set a(n)=sum_{Q^theta<q≤Q prime}log q 1_{q|n}/log Q, 0≤a≤2+o(1) on relevant n, T_1−T_theta=log Q sum_ell a(N−ell). Split E into blocks M0∈[H,2H], H=ceil(P^rho0), rho0<rho above 2/15,1/6,1/2 respectively; i/ii also rho0<1/2. Block X even, span Y=dM0=o(Q). Remove primes dividing d at normalized O(log d/m_Q). Exact reversal sum_N sum_ell a(N−ell)=sum_{X−Q≤n<X+Y}a(n)A(n), A(n) primes ell≤Q in [X−n,X+Y−n), ell≡X−n mod d, gcd(ell,d)=1. For interval W length Z=Q+o(Q),
    d/(Q phi(d)) sum_{n∈W,gcd(X−n,d)=1} a(n)=(Z/Q)(1−theta)+o(1). (2)
Indeed n=qv, q coprime d, inclusion-exclusion over rad(d) counts Z phi(d)/(qd)+O(2^omega(d)) admissible v. Weighted prime sum error O((d/phi(d))2^omega(d)/log Q)=o(1) by iii or ii via tau(d)≪_eps d^eps; main by Mertens.

i/ii: remove starts x=X−n−1 outside [Q/log^C0 Q,Q−Y−2], C0>B0+4 (i use 4). O(Y+Q/log^C0 Q) n, ≤M0+1 labels each, normalized loss o(1). Apply GM i or e0605386 §2 (1) ii on dyadic R≥Q/(2log^C0 Q), fixed y=Y. ii weighted prime count y/phi(d)+O(y log^−F R), simultaneous units except O(R log^−F R) starts for d≤log^B1 R, R^(1/6+eps)≤y≤R^.99. B1>B0, eps<rho0−1/6; i eps<rho0−2/15 and d=2 all primes odd. Exceptional starts sum O(Q log^−F Q) or O(Q exp(−c' log^(1/4)Q)), n→x injective, trivial M0+1 labels, normalized loss o(1). Regular starts log ell=log Q+O(loglog Q) yield A(n)=(1+o(1))Y/(phi(d)log Q) with F>B0+3. Restore n range [X−Q,X): normalized main error O((d/phi(d))(Y/Q+log^−C0 Q))=o(1). By (2), m_Q log Q/Q→1, weighted block mean tail/Q→1−theta.
iii: BT Thm2 A(n)≤2(Y+2)/(phi(d)log((Y+2)/d)), valid also at clipping by enlargement to interval length Y+2 at positive start. Nonnegative a, whole interval Z=Q+Y+O(1) in (2) gives mean tail/Q≤(2/rho0)(1−theta)+o(1) since log M0=(rho0+o(1))log Q. Let rho0↑rho.
Outside o(1) low-band exceptions failure requires tail/Q>(k−.5−eta)/c+.5−theta−h. Markov, h↓0 then theta↑(1+rho)/2 after P limit proves bound, no endpoint LS claim.

## Quantitative gain
k=5/3, eta=.002, limiting good fraction simultaneously ALL nearby cutoffs: i rho=.134,c=1.2: 4235/8132>.5207; ii rho=.17,c=1.2: 847/1594>.5313; iii rho=.75,c=1.1: 2313/4513>.5125 (d≤P^.24); rho=.8,c=1.2: 577/1027>.5618 (d≤P^.19). 150 exact finite reversal/coprime multiple tests and rational fractions verified; no asymptotic claim from finite tests. Common set over 20% cutoff band, without F, prior all-cutoff result required longer windows.

## First unsupported estimate / next action
Singleton bad height not excluded; no polynomial-wide band or all polynomial moduli; ii short AP lemma awaits independent audit. No effective P0/Lean. Pointwise saturation-dependent upper cap remains. No Mur II/Goldbach closure, paid call/rerun, main/workflow changes.
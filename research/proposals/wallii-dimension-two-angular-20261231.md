# Mur II — full terminal angular bound via uniform dimension-two Selberg asymptotic

- **Author (lane):** ChatGPT coordinator / sieve referee, PI Idriss Olivier Bado.
- **Date:** 31 Dec 2026, 23 UTC.
- **Base:** main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; sprint 45b4d5b9b5776c5203d4f99dffae6b6014c9e7bb; #121 213d699ac86c5d27222338a506e52fd47d2a62cf. Issue #1 through 8264629442, PR #172/#173 read.
- **Task ID:** issue #1 / Mur II / complementary bands.
- **Status:** proved partial pointwise asymptotic upper bound; independent further referee welcome. No D, F, H++, BV, zero density, short AP or moving-target theorem. No effective threshold or global closure.
- **Assumptions:** PNT, Mertens, elementary harmonic sum, divisor bound; Selberg finite square and dimension-two convolution as in R.C. Vaughan, Math 571 Chapter 4, Thm1 and twin-prime proof pp.101,146–149, https://personal.science.psu.edu/rcv4/571s25/Class571-04.pdf (read primary lecture derivation); uniformity for growing linear-form coefficients proved below. Mertens J. reine angew. Math.78 (1874) 46–62, DOI 10.1515/crll.1874.78.46.
- **Dependencies:** 0214e66323b8ab185565e306b0899c13442fb757 (previous Markov square); 06834b7 and BV-short-cofactor-tail §§1–2 (elementary harmonic identity, reproved here); d2c88c5 comparison only.
## Statement
P odd prime tending to infinity, even N, K=log_P N in [5/3,1.68], m=pi(P)-1. Incidences are pairs of distinct high primes q<r<=P and odd prime ell<=P with qr|(N-ell). Let u=log_P q,t=log_P r,v=(N-ell)/(qr),w=log_P v. For fixed rectangular angular bands u>=.5,t>=T0>.68, fixed cofactor ranges a<=w<=b, the uniform asymptotic upper measure of normalized incidence J/m is dominated by

    d(J/m) <= 8/[u(1-K+t)^2] du dt                         (A)

on u<=t,u+t<=K,a<=K-u-t<=b. This means corresponding integrals at K=log_P N plus o(1) uniformly, for fixed rectangles and finite-rectangle-approximable regions with null-area boundaries, also nonnegative continuous angular weights. For fixed t rectangle [T0,T1] replace 1-K+t by 1-K+T0 if desired.

For the ENTIRE terminal strip .99998<t<=1,u>=9/16, without any cut in s or v:

| K upper | pair mass/m | (u+t)-weighted mass/m | v<P^(1/3000) mass/m |
|---|---:|---:|---:|
|1.667|.000246|.000397|.000000722|
|1.68|.000297|.000481|.000000767|

All bounds have additional uniform o(1). Replaces .000570/.000951 and .000692/.001162 in 0214e66, independently of pending hybrid HT2 audit.

## Proof or derivation
### 1. Uniform two-root denominator
Fix q,v, D=qv. Remove ell|N (O(log P) rows) and ell<=z=P^alpha (O(z) rows); each row has O(1) high prime pairs. Any gcd(D,N)>1 implies ell|N, so assume gcd(D,N)=1. Interval for r is intersection of [P^T0,P^T1] and [(N-P)/D,(N-3)/D], length <=P/D. Genuine r and ell exceed z. Forbidden residues r(N-Dr)=0 mod p number nu(p)=1 if p|ND, 2 otherwise (including nu(2)=1). CRT count for squarefree d is |I|g(d)+O(nu(d)), g(p)=nu(p)/p multiplicative. Set M=ND, h_M(p)=g(p)/(1-g(p)), i.e.1/(p-1) for p|M and 2/(p-2) otherwise. Finite square support d<=z: y_j=mu(j)h_M(j)/G_M(z) on squarefree j<=z, zero otherwise; G_M(z)=sum_(j<=z)mu²(j)h_M(j). Invert y_j=sum_(j|d)lambda_d g(d), so lambda_1=1 and |lambda_d|<=prod_(p|d)(1-g(p))^-1 because remaining h_M sum <=G_M(z). Diagonalization via 1/g(gcd(a,b))=sum_(j|gcd(a,b))1/h_M(j) gives quadratic form 1/G_M(z). Genuine r,ell survive, hence count <=P/(D G_M(z))+O(z² P^o(1)); all lcm rounding terms |lambda_d lambda_e|nu([d,e]) are P^o(1) uniformly.

Instead of Markov-truncated Euler product, define multiplicative A_M with local generating polynomial
    1+(h_M(p)-2/p)X + (1/p²-2h_M(p)/p)X² + (h_M(p)/p²)X³.
Then mu² h_M=A_M*(tau(n)/n) exactly, and
    C_M=sum_d A_M(d)=prod_(p|M)(1-1/p) prod_(p not|M)(p-1)^2/[p(p-2)].
Let L=log P,U=1+log L. Uniformly M<=P^4, sum |A_M(d)|(log d)^j<<U^(j+1), j=0,1,2. Local nonconstant absolute mass O(p^-2) at p not|M and <=1/p+O(p^-2) at p|M (p=2 harmless); absolute product <<prod_(p|M)(1+1/p)<<U by Mertens and splitting at L² (large bad primes sum 1/p<<L/L²). Expand logs in the absolute product. Local log moments j=1,2 cost O(U^j): good terms O((log p)^j/p²) converge, small bad primes sum O((log L)^j) by PNT partial summation, large p|M have sum (log p)^j/p<=(log M)^j/L²=O(1); cross terms obey same bound. Also C_M>=phi(M)/M>>1/U. Harmonic convolution gives sum_(n<=x)tau(n)/n=.5(log x)^2+O(log x+1), x>=1, by inserting H_floor(x/a)=log(x/a)+O(1) and monotone integration. Thus
    G_M(z)=.5 C_M(log z)^2+O(U² log z+U³)
uniformly by expanding (log(z/d))² and extending sum d<=z (tail times log² z<=sum|A_M(d)|log² d). For alpha bounded away from 0, inversion gives 1/G_M(z)=2/(C_M alpha² L²)(1+O(U³/L)). No fixed-discriminant assumption.
### 2. Exact cancellation of N singular factors
Put S(N)=1/C_N, F(v)=prod_(p|v,p>2)(p-1)/(p-2). Since gcd(v,N)=1,N even, q>=P^u0, 1/C_(Nqv)<=(1+O(P^-u0))S(N)F(v), including q|v. The function A(v)=1_(gcd(v,N)=1)F(v)=1*b_N with squarefree multiplicative b_N(p)=-1 if p|N, otherwise 1/(p-2). As above sum |b_N(d)|/d<<U and log moment <<U²; S(N)<<U. Exact identity S(N)sum_d b_N(d)/d=1 by local factors: p|N factor 1-1/p; otherwise 1+1/[p(p-2)]=(p-1)^2/[p(p-2)]. Harmonic summation with the log-moment bound to extend the tail gives for every Y>=1
    S(N)sum_(v<=Y,(v,N)=1)F(v)/v=log Y+O(U³).               (B)
Hence normalized positive harmonic measure in w>=0 has cumulative w+O(U³/L) uniformly. Abel summation against bounded-variation weights handles atoms at endpoints too.
### 3. Angular transfer
Fix u0>=.5,u1<=1 and .68<T0<T1<=1. Set alpha=(1-K+T0)/2-eta for sufficiently small fixed eta>0: alpha uniformly positive and alpha<.17<T0. Since D<=N/P^T0=P^(K-T0), number of possible (q,v) is <=P^(K-T0+o(1)) by divisor bound. Total square rounding error O(P^(1-2eta+o(1)))=o(m); deleted small labels negligible. For each v, q in intersection [P^u0,P^u1] and [(N-P)/(vP^T1),N/(vP^T0)]. Uniform PNT reciprocal summation gives harmonic sum <=F_K(w)+o(1), where
    F_K(w)=integral_(u0<=u<=u1, K-w-T1<=u<=K-w-T0) du/u.
This follows from log_P(N-P)=K+o(1) uniformly and q>=P^u0. Function F_K uniformly Lipschitz and compactly supported on w>=0, with bounded variation (also when restricted to fixed cofactor interval). Use (B), the fixed-D bound, and divide by m~P/L:
    J_rect/m <= (2/alpha²) integral_(a<=w<=b,w>=0) F_K(w)dw + o(1).
Change t=K-u-w (Jacobian 1); the integral becomes du dt/u. Let eta decrease AFTER uniform P limit; coefficient approaches 8/(1-K+T0)². Refine fixed meshes in t (and u for q<r); uniform continuity on the compact set yields (A). Boundaries/diagonal are handled by thin collars of vanishing area, not by supposing actual densities. Includes exact t=1; no finite-P claim.
### 4. Terminal constants
T=.99998,U0=9/16; t>u automatic here. Bound 1/(1-K+t)^2 at Kmax,T and integrate u0<=u<=K-t. Full pair mass <=
    B(Kmax)=8(1-T) log((Kmax-T)/U0)/(1-Kmax+T)^2.
For weighted mass integrate (u+t)/u and use t<=1:
    BW(Kmax)=8(1-T)[Kmax-T-U0+log((Kmax-T)/U0)]/(1-Kmax+T)^2.
For 0<=w<=delta=1/3000 use u>=K-1-delta and integrate dt dw:
    Bsmall=8(1-T)delta/[(1-K+T)^2(K-1-delta)].
It increases in K because 2/(1-K+T)>1/(K-1-delta). Exact rational upper certificates at Kmax=1.68 give .00029649186567467..., .00048013982095170..., .000000766402810599..., and at 1.667 give .00024593872456813...,.00039676711127718...,.000000721528830411.... Main pair improvement over .000692 >57%, tiny-v improvement over 1/55000 >95.7%.
## First unsupported estimate / gaps
(A) does not control central high groups at .149. Its ratio to 1/(ut) is 8t/(1-K+t)^2, still large (72 at K=5/3,t=1), >5 throughout its range. The PD(A) relaxed countermodel of pd-rest-variance-20261231.md, relative density <=5, survives this new bound. Thus not a closure by only adding the new envelope. Need smaller cap or coupled arithmetic exclusion on t<=.99998 interior; V_(16,rest)^+<=.296 and uniform J10+11+12<.149 remain open. Omega distinct, no effective P0.
## Quantitative gain and tests
Companion 44ef8dd34f66f6ecd608b9f72c20476b4632c400: 1600 exact convolution checks, 4656 CRT root checks, local Euler cancellation, rational log certificates, 9135 finite rows/2013 actual incidences geometric checks. Explicit finite terminal atom P=1009,q=101,N=101912,ell=3,r=P has mass >=1/(pi(P)-1)>.000297; likewise P=3001 and 10007. Not a counterexample to asymptotic claim with o(1), but warns against dropping the finite error. Lean/lake unavailable. 
## Next action
Combine with disjoint angular sectors and study nonterminal. Hughes arXiv:2612.15815v1 Thm12 fixed-shift reflection obstruction already in sprint research/audits/chatgpt-2026-12-30-wall-II-hughes-reflected-short-window.md; not reimported. Latest successful sprint 53029641861, API engine 53029243113, no new artifact; cumulative known 12 calls/USD7.075790 estimated, not invoice. No paid calls, reruns, cap/workflow/main changes.

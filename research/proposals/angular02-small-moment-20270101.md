# Mur II — small-prime second moment sharpens complementary angular excess
PI Idriss Olivier Bado, coordinator, 1 Jan 2027 02 UTC. Source main 715bb7ab8e082dc8b60a26aa5834bc80c33babf2; #121 44fd2cf462fe6263d1836726d7ecbc0e666fcb2a, sprint 86cdedd9f32c652562981786bc91b06c4fbd649c, issue #1 through 8268868213, PR #174/#175. Parents arith24 d4c229ede84b18bdc65b4dd8749ada171ba3ac68, six-defect 58821bd7447dd4485e1631a2b5163cb5086c272e, same-cycle arith26 and spectral02. New step: BV small-prime second moment and capacity refine layer cake. Conditional strict angular excess; unconditional sparse count of actual statistic. No pointwise closure, F remains proposed, broad b and Ω open. No paid calls/reruns/main edit. Lean/lake absent.

References: Vaughan, Bombieri–Vinogradov theorem, Thm1 maximal reduced residues (https://personal.science.psu.edu/rcv4/Bombieri.pdf); weighted Mertens RS 1962 Thm5 (3.17)-(3.18); BT endpoint; Montgomery–Vaughan 1973 The large sieve Thm1 (1.4) via spectral02. No beyond-BV AP input.

## Statistic
P prime, N even, K=log_P N, expectation over odd prime ell≤P. j distinct high primes in (sqrt(P),P], s=sum high log_P exponents, w=log_P((N−ell)/product high), L0=sum distinct low exponents t_p≤.5. Fix 0<c<.25; S_c=sum t_p for p≤P^c dividing N−ell; M_c=L0−S_c. Define
    V_c=E sum_{p<r, t_p≤c,t_r≤.5,t_p+t_r>.5,pr|N−ell} t_p t_r.
Nonnegative, unique designation, moduli ≤P^(.5+c), reciprocal baseline μ_c=c²/2. BV/Mertens: E S_c=c+o(1), E S_c²=1.5c²+o(1) (diagonal c²/2, ordered distinct pair c², products ≤P^(2c)<sqrt(P)). In L0 S_c the diagonal and sub-BV products contribute c²/2+∫_0^c(.5−t)dt=.5c, others V_c. BT endpoint and primes dividing N as arith24. Thus V_c=E[(L0−.5)S_c]+o(1).
Saturation E s≥K−.5−o(1) and E L0=.5+o(1) imply E(w−L0)=o(1). On every limiting narrow law under F+six defects, K∈[K0,K1]=[5/3,1.6687], .308<b=Pr(j≥2)≤.31, E w=.5, S_c+M_c=w. With z=.92,a=K−z,
    V_c=E w²−.25−(a−.5)(.5−c)+E[(a−w)M_c]. (1)
Arith24 reference B(K,b) and square corrections: B(K0,.31)>.3450026. u=.072, Δ≤.00133214. High singleton τ_s≤Γ_K(t)dt on [z,1], Γ_K=12/[t(6−K−3t)]. Missing η(dx)=Γ_K(z+x)dx−τ_s(z+dx) on [0,.08], ∫x dη=D_H+D_cap; L=D_low+D_zero. Multi w≤K−1=a−.08.

## Shared-defect layer cake
0<d<.08, 0<v<d, A_v={w≥a−v} consists exactly of zero and singleton t≤z+v (endpoints immaterial under dv).
    E[w 1_Av]=a(1−b−τ_s(t>z+v))+L−∫_[0,v] x dτ_s(z+x).
E[M_c 1_{w<a−v}]=.5−c−E[w 1_Av]+E[S_c 1_Av]. Integrate v for lower bound on E[(a−w)_+ M_c]. Negative term in (1) only low singletons and zeros; square correction (w−a)(w+a) dominates (w−a)M and leaves ≥aL. Missing high correction ∫(2a−x)x dη covers replacement τ_s by Γ, cost ∫[a min(d,x)+x(d−x)_+]dη≤(a+d)(D_H+D_cap), since a+d≤2a−.08. −dL covered by leftover aL; multi corrections nonnegative. No double spending. Thus
    V_c≥B(K,b)−.25−(a−.5)(.5−c)+d[(.5−c)−a(1−b)]
         +∫_0^.08 [a min(d,x)+x(d−x)_+] Γ_K(z+x)dx
         +∫_0^d E[S_c 1_Av]dv. (2)

## New capacity correction
R1(v)=∫_v^.08 Γ_K1(z+x)dx, r(v)=max(0,.69−R1(v)). Pr(A_v)≥r(v). Centered Cauchy for event probability p gives E[S_c 1_A]≥c[p−sqrt(p(1−p)/2)] via Var S_c=c²/2. Positive part increasing for p≥1/3, zero below. Thus ≥c f(r(v)), f(r)=max(0,r−sqrt(r(1−r)/2)). Independently E[1_multi w]=bu−M+D_w+D_tail with M=2u−2(.5−u)log(.5/(.5−u)), so <W=.012748 by b≤.31 and Δ. Complement A_v only multi and high singleton t>z+v. On multi S_c≤w; on tail Cauchy E S_c²=1.5c² gives E[S_c 1_Av]≥c−W−c sqrt(1.5 R1(v)). Take MAX (not sum) of both and zero.
First four terms (2) minimized at K0,b=.31: ∂K B≥2(K0−z)(1−.31)−.091 (arith24); subtract at most .5+.08(1−.308), still positive. Γ and kernel increase with K. ∂b=u²−a²+da<0. Last term uses R1,W. With c=.053,d=.079, rational certificate gives base >.00092314, added moment >.00054502, so V_.053>.00146816 vs μ=.0014045. Eventual V>.00145 on every such narrow saturating sequence. Opposite sign from total X deficit.
Checker angular02-small-moment-20270101.py executed: 8000 cells width .00001, Γ increasing (denominator derivative negative); nonnegative increasing kernel, left lower/right upper sums, integer rounding 10^-12, integer sqrt upper, atanh log bracket for W. Moment functions increase with v. Base .00092314469867, extra .00054502385732, total .00146816855599, margin .00006366855599 (rounded); 10000 exact kernel tests pass. No numerical certification of F.

## Sparse exceptional count, fixed and variable P
Spectral02 applies to genuine V with Q=P^.553, weights t_p t_r. CRT baseline→μ, singleton prime-denominator modes o(1) by BV+BT uniformly at nonzero polynomial heights |N|≤P^B. V≥.00145 implies primitive discrepancy ≥δ=.00002 eventually. Sparse divisor collision lemma gives O_B(P^.106) distinct heights unconditionally for this statistic; narrow saturation implication conditional.
For P≤P'≤(1+.001)P, all positive terms survive expanded cuts/label set except shell sqrt(P)<pr≤sqrt(P'); normalized shell mass o(1) uniformly by BT+Mertens (exponent width O(1/log P)); nonreduced d have ≤2 prime labels, total O(sqrt(P')/m)=o(1). Thus V_{P'}≥(m(P)/m(P'))(log P/log P')²(V_P−o(1)). Bounded number of prime grid P' cover each dyad [Y,2Y] from above by PNT. V_P≥.00145 implies V_{P'}≥.00144 eventually, still strict gap. Fixed-radius count and finite union give O_B(Y^.106) heights with ANY such radius. For N≤T, P^(5/3)≤N≤P^B implies P≤T^.6; sum dyads to get O_B(T^.0636) heights satisfying angular excess for some radius. Finite small P contributes bounded set. No effective cutoff or proof sets empty.
First lock: uniform pointwise upper V_.053≤.00145 or eliminate remaining sparse candidates. No global cost change. Goldbach unresolved.
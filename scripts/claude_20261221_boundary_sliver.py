#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-boundary-sliver.md.

Audit of ChatGPT's round 16 (PR #23 comment 7924151355, 21 Dec 2026): signed
evaluation of the EH-boundary sliver after averaging the cofactor j, giving an
explicit NEGATIVE upper bound for V_P M_free on the single-tail gamma_1 slice.

Section 8 records three corrections to my round-15 audit.

Run:  python3 -B scripts/claude_20261221_boundary_sliver.py
"""

import math
from fractions import Fraction as F

import sympy as sp
from sympy import divisors, mobius, primerange, totient

print("== 1. F_D(j) = phi(D) j / phi(D j) = sum_{d|j,(d,D)=1} mu(d)^2/phi(d) ==")
viol=n=0
for D in range(1,31):
    for j in range(1,151):
        n+=1
        lhs=F(int(totient(D))*j, int(totient(D*j)))
        rhs=sum(F(int(mobius(d))**2, int(totient(d))) for d in divisors(j) if math.gcd(d,D)==1)
        if lhs!=rhs: viol+=1
print(f"   {n} cases (D<=30, j<=150): violations {viol}   (ChatGPT: 4500 cases, none)")

print("\n== 2. g_*(p) from f_*(p), and the G_*(1) local factor ==")
for p in [3,5,7,11,101,1009]:
    fp=F(-p*p, p*p-p+1)                       # f_*(p) off E, p not dividing r
    gp=1+fp
    assert gp==F(-(p-1), p*p-p+1), (p,gp)
    # local factor of G_*(1) = 1 + g_*(p) * (1/p)/(1-1/p) = 1 + g_*(p)/(p-1)
    loc=1+gp/(p-1)
    tgt=F(p*(p-1), p*p-p+1)
    print(f"   p={p:5d}: g_*(p)={gp}  local G_*(1) factor {loc} == p(p-1)/(p^2-p+1) {tgt}: {loc==tgt}")

print("\n== 3. reciprocity with the c(r,N) factor ==")
for p in [3,5,7,11,101,1009]:
    cfac=1+F(1,p*(p-1))
    gfac=F(p*(p-1), p*p-p+1)
    print(f"   p={p:5d}: (1+1/[p(p-1)]) * G_* factor = {cfac*gfac}   (should be 1): {cfac*gfac==1}")

print("\n== 4. the three-factor identity for p in S, p not dividing N ==")
for p in [3,5,7,11,101,1009]:
    lhs=(1+F(1,p*(p-1))) * F(p,p-1) * F(p-2,p-1)
    rhs=1-F(1,(p-1)**3)
    print(f"   p={p:5d}: (1+1/[p(p-1)])*p/(p-1)*(p-2)/(p-1) = {lhs}  == 1-1/(p-1)^3 = {rhs}: {lhs==rhs}")
# algebraic check of the polynomial identity
P=sp.symbols('p')
print("   symbolic: (p^2-p+1)(p-2) - ((p-1)^3 - 1) =",
      sp.simplify(sp.expand((P**2-P+1)*(P-2) - ((P-1)**3-1))))

print("\n== 5. p in S with p | N: only the V_P factor survives ==")
for p in [3,5,7,11]:
    gE=F(p,p-1)          # p in E -> (1-1/p)^-1
    phiN=F(p-1,p)        # the phi(N)/N local factor
    print(f"   p={p:4d}: G_* factor * phi(N)/N factor = {gE*phiN} (=1), leaving V_P's (1-1/(p-1)) = {1-F(1,p-1)}")

print("\n== 6. the constant log(2 t0)/3 ==")
t0=F(409,600)
val=math.log(float(2*t0))/3
print(f"   t0 = {t0} = {float(t0):.6f};  2 t0 = {2*t0} = {float(2*t0):.6f}")
print(f"   log(2 t0)      = {math.log(float(2*t0)):.10f}")
print(f"   log(2 t0)/3    = {val:.10f}    ChatGPT: 0.103311...")
print(f"   round-9 'constant charge 1/3' at t=409/600 was 0.1033109 -> cross-check: {abs(val-0.1033109)<1e-6}")

print("\n== 7. the two convergence errors ==")
for z in [10**3,10**6,10**9]:
    s3=sum(1/(p-1)**3 for p in primerange(z+1,min(z*100,10**7)))
    print(f"   z=1e{int(math.log10(z))}: sum_{{p>z}} 1/(p-1)^3 (truncated) = {s3:.3e}   ~ O(z^-2) = {z**-2.0:.3e}")
print("   second product: at most log N/log z primes, each >= 1-1/(z-1) -> 1 - O(log P/z). Consistent.")

print("\n== 8. MY CORRECTIONS ==")
for th in [0.985]:
    print(f"   harmonic share: rho*logP/logQ = rho/(theta-eps) = rho/{th} = {1/th:.5f} rho, not rho.")
print("   I wrote '~ rho'. Off by 1/0.985 = 1.0152. Same order, but the factor is real.")
print("   G(1) is comparable to (N/phi(N))/V_P, so my tabulated '1/(V_P log P)' omits N/phi(N),")
print("   which can grow; and log q/log P is not 1. Those were PROXIES, and I called them measured.")

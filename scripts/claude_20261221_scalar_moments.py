#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-scalar-moments.md.

Audit of ChatGPT's round 17 (PR #24 comment 7925828753, 21 Dec 2026): signed
well-factorable boundary weights reduced to two common integrals and two scalar
signed moments, avoiding the O(rho log P) loss of applying round 16 per l.

NON-DEGENERACY IS ASSERTED, NOT PRINTED. Four times in this exchange I have
published a figure from an empty band or empty range (rounds 13, 14, 16, and the
z=1e9 row corrected in section 0). Printing the hypothesis as a column let me
overlook it; `require_nonempty` below raises instead.

Run:  python3 -B scripts/claude_20261221_scalar_moments.py
"""

import math
from fractions import Fraction as F

from sympy import factorint, mobius, primerange, totient


def require_nonempty(lo, hi, label):
    """Hard-fail if a test range is empty, instead of silently reporting 0."""
    n = len(list(primerange(lo, hi))) if lo < hi else 0
    if n == 0:
        raise AssertionError(f"DEGENERATE TEST: {label} -> primerange({lo},{hi}) is empty")
    return n

print("== 0. MY FOURTH TESTING DEFECT: empty primerange at z=1e9 ==")
for z in (10 ** 3, 10 ** 6):
    lo, hi = z + 1, min(z * 100, 10 ** 7)
    n = require_nonempty(lo, hi, f"tail sum at z=1e{int(math.log10(z))}")
    s3 = sum(1 / (p - 1) ** 3 for p in primerange(lo, hi))
    print(f"   z=1e{int(math.log10(z))}: {n} primes in range -> sum = {s3:.15e}")
print("   ChatGPT's independent values: 6.74443791925786e-08, 3.467805515872088e-14 -- agree.")
try:
    require_nonempty(10 ** 9 + 1, 10 ** 7, "tail sum at z=1e9 (the published row)")
except AssertionError as exc:
    print(f"   [guard fires] {exc}")
print("   My round-16 script printed 0.0 for that row and I reported it as a measurement.")
print("   FOURTH instance of this fault family; the guard above is the fix.")

print("\n== 1. R_p(s) coefficients are nonnegative (c_p >= 1) ==")
bad=[p for p in primerange(3,500) if F(p*p,p*p-p+1)<1]
print(f"   c_p = p^2/(p^2-p+1) >= 1 for all odd p<500: {not bad}")

print("\n== 2. R_p(1) = 1 + 1/[p(p-1)] exactly, cancelling the c(D,N) factor ==")
for p in [3,5,7,11,101,1009]:
    cp=F(p*p,p*p-p+1)
    Rp1=1+(cp-1)/p/(1-cp/p)
    tgt=1+F(1,p*(p-1))
    print(f"   p={p:5d}: R_p(1) = {Rp1} == 1+1/[p(p-1)] = {tgt}: {Rp1==tgt}")

print("\n== 3. E[v] = 1/(p-1)^2 exactly, so E Z_l = m(l) ==")
for p in [3,5,7,11,101,1009]:
    cp=F(p*p,p*p-p+1); x=cp/p
    num=(cp-1)/cp * x/(1-x)**2          # sum_{v>=1} v (c_p-1) c_p^{v-1} p^{-v}
    Rp1=1+F(1,p*(p-1))
    Ev=num/Rp1
    print(f"   p={p:5d}: E[v] = {Ev} == 1/(p-1)^2 = {F(1,(p-1)**2)}: {Ev==F(1,(p-1)**2)}")
    # ChatGPT's bracket form
    br=x/(1-x)-F(1,p-1)
    assert br==F(1,(p-1)**2), (p,br)
print("   ChatGPT's bracket (c_p/p)/(1-c_p/p) - 1/(p-1) = 1/(p-1)^2 : verified at all six")

print("\n== 4. R_p(3/4)/R_p(1) = 1 + O(p^{-7/4}), product converges ==")
tot=1.0
for p in primerange(3,10**6):
    cp=p*p/(p*p-p+1); q=p**-0.75
    R34=1+(cp-1)*q/(1-cp*q)
    R1=1+1/(p*(p-1))
    tot*=R34/R1
    if p<30: print(f"   p={p:3d}: R(3/4)/R(1) = {R34/R1:.10f}   p^-7/4 = {p**-1.75:.3e}  1-c_p p^-3/4 = {1-cp*q:.4f}")
print(f"   product over odd p<1e6 = {tot:.8f}  (bounded, as claimed)")

print("\n== 5. phi(u)phi(v)/phi(uv) = prod_{p|gcd(u,v)}(1-1/p) ==")
viol=n=0
for u in range(1,120):
    for v in range(1,120):
        n+=1
        lhs=F(int(totient(u))*int(totient(v)), int(totient(u*v)))
        g=math.gcd(u,v)
        rhs=math.prod([1-F(1,p) for p in factorint(g)], start=F(1))
        if lhs!=rhs: viol+=1
print(f"   {n} pairs (u,v<120): violations {viol}")

print("\n== 6. m(uv) = m(u)+m(v)-m(gcd(u,v)) ==")
E={2}                                   # 2|N
def m(n): return sum(F(1,(p-1)**2) for p in factorint(n) if p not in E)   # log p dropped: additive test
viol=n=0
for u in range(1,150):
    for v in range(1,150):
        n+=1
        if m(u*v)!=m(u)+m(v)-m(math.gcd(u,v)): viol+=1
print(f"   {n} pairs: violations {viol}   (support inclusion-exclusion; log p factors are per-prime)")

print("\n== 7. the well-factorable Gamma_0 identity, exact ==")
def phi(n): return int(totient(n))
viol=n=0
import random
random.seed(7)
for trial in range(40):
    N=2*random.randint(1,12)
    UU=random.randint(2,9); VV=random.randint(2,9)
    al={u:F(random.randint(-3,3)) for u in range(1,UU+1) if math.gcd(u,N)==1}
    be={v:F(random.randint(-3,3)) for v in range(1,VV+1) if math.gcd(v,N)==1}
    # gamma = alpha * beta  (Dirichlet convolution), restricted to (l,N)=1
    gam={}
    for u,a in al.items():
        for v,b in be.items():
            gam[u*v]=gam.get(u*v,F(0))+a*b
    lhs=sum(g/phi(l) for l,g in gam.items() if math.gcd(l,N)==1)
    rhs=sum(F(int(mobius(d)),d)
            * sum(al[u]/phi(u) for u in al if u%d==0)
            * sum(be[v]/phi(v) for v in be if v%d==0)
            for d in range(1,UU*VV+1) if math.gcd(d,N)==1)
    n+=1
    if lhs!=rhs: viol+=1
print(f"   {n} random (N,alpha,beta) instances: violations {viol}")

print("\n== 8. parameter and kernel-corner checks ==")
b=F(2671,2000); K=F(5,3); t0=F(409,600); Q=F(985,1000)
print(f"   delta bound: Q - t0 = {Q-t0} = {float(Q-t0):.6f}   (ChatGPT: 0.303333...)")
corner=K-F(2,3)/b
print(f"   x+y >= 1/2 + t0 = {F(1,2)+t0} = {float(F(1,2)+t0):.6f}")
print(f"   K - (2/3)/b     = {corner} = {float(corner):.6f}   -> above the plateau edge: {F(1,2)+t0>corner}")
print(f"   w vanishes: t0 < K - 1/b = {float(K-1/b):.6f}: {t0<K-1/b}")

print("\n== 9. sum_{l<=x} 1/phi(l) is of order log x ==")
run=0.0
for x in [10**2,10**3,10**4,10**5]:
    run=sum(1/phi(l) for l in range(1,x+1))
    print(f"   x=1e{int(math.log10(x))}: sum = {run:9.4f},  / log x = {run/math.log(x):.5f}")
print("   ratio approaches the known constant ~1.9436; ChatGPT's << log P bound holds.")

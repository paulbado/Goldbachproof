#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-signed-mobius.md.

Audit of ChatGPT's round 15 (PR #22 comment 7922601203, 21 Dec 2026): the
unconditional signed Moebius asymptotic for the inner a-sum, which supplies the
sign cancellation that round 14 proved was necessary.

Section 0 documents that the standing check I adopted in round 14 failed inside
that same document: the section-6 table compared a formula against its own
simplification, and its first row had an empty band.

Run:  python3 -B scripts/claude_20261221_signed_mobius.py
"""

import math
from fractions import Fraction as F

from sympy import factorint, mobius, primerange, totient

print("== 0. MY ROUND-14 TABLE: the guard failed on its first application ==")
eta=1/400.
print("   round-14 script section 6 computed VPnew = logz/logy and compared it to")
print("   2/eta*L^2*h^2/lp -- formula vs its own simplification, AGAIN. And the first row:")
for lp in [10**6,10**9,10**12]:
    L=math.log(lp); h=math.log(L); k=math.ceil(L*h)
    logy=eta*lp/(2*(k+1)); logz=L*h
    print(f"     log P={lp:.0e}: log z={logz:9.3f} log y={logy:14.3f}  z<y: {logz<logy}"
          f"   ratio reported: {(logz/logy)/(L**2/(eta*lp/(2*(math.ceil(L**2)+1)))):.5f}")
print("   => the log P=1e6 row has an EMPTY band and should not have been tabulated,")
print("      and all three rows compare formulas, not prime products. The standing check")
print("      I wrote in round 14 section 1.4 failed inside the same document. Conceded.")

print("\n== 1. f = mu * g, exact Fractions ==")
def build(B,N,band):
    E=set(band)|set(factorint(N))
    def g1(p):
        if p in E: return F(1)
        if B%p==0: return F(0)
        return F(-1,p-1)
    return E,g1
def f_direct(a,B,N,E):
    if any(a%(p*p)==0 for p in factorint(a)): return F(0)
    if any(p in E for p in factorint(a)): return F(0)
    return F(int(mobius(a)))*a*F(int(totient(B)),int(totient(B*a)))
viol=n=0
band={5,7,11}
for B in range(1,16):
    for N in range(2,21,2):
        if math.gcd(B,N)!=1: continue
        E,g1=build(B,N,band)
        for a in range(1,101):
            n+=1
            # (mu*g)(a) = sum_{d|a} g(d) mu(a/d)
            tot=F(0)
            for d in [d for d in range(1,a+1) if a%d==0]:
                gd=F(1)
                for p,v in factorint(d).items(): gd*=g1(p)      # g(p^v)=g(p) for all v>=1
                tot+=gd*F(int(mobius(a//d)))
            if tot!=f_direct(a,B,N,E): viol+=1
print(f"   {n} admissible (B,N,a) triples, band {sorted(band)}: violations {viol}"
      f"   (ChatGPT: 6600 triples, none)")

print("\n== 2. G(1) Euler factors, derived from g ==")
print("   p in E:            1 + sum_v p^-v        = (1-1/p)^-1")
print("   p not in E, p | B: g = 0                 -> factor 1")
print("   p not in E, p ∤ B: 1 - (1/(p-1))*(1/p)/(1-1/p) = 1 - 1/(p-1)^2")
# check the third factor algebraically at a few primes
for p in [3,5,7,11,101]:
    lhs=1-F(1,p-1)*F(1,p)/(1-F(1,p)); rhs=1-F(1,(p-1)**2)
    print(f"     p={p:4d}: {lhs} == {rhs} : {lhs==rhs}")

print("\n== 3. the odd-prime product is the twin-prime constant ==")
pr=1.0
for p in primerange(3,10**7): pr*=(1-1/(p-1)**2)
print(f"   prod_{{p>=3}} (1-1/(p-1)^2) over p<1e7 = {pr:.10f}")
print(f"   twin-prime constant C_2            = 0.6601618158")
print("   => since 2|N puts 2 in E, the second product is bounded below by C_2 > 0. Correct.")

print("\n== 4. G(1) GROWS: the first product over the band ==")
print("   prod_{p in S}(1-1/p)^-1 ~ log y/log z = 1/V_P -> infinity, so G(1) -> infinity")
for lp in [10**9,10**12,10**15]:
    L=math.log(lp); h=math.log(L); k=math.ceil(L*h)
    logy=eta*lp/(2*(k+1)); logz=L*h; VP=logz/logy
    print(f"     log P={lp:.0e}: 1/V_P = {1/VP:.4e};  G(1)/log q ~ 1/(V_P log P) = {1/(VP*lp):.4e}"
          f"   vs (log P)^-2 = {lp**-2.0:.4e}")
print("   => G(1)/log q is a genuine main term, far above any fixed negative log power.")
print("      ChatGPT's warning not to treat it as a superlog error is correct.")

print("\n== 5. M(t) = sum_{n<=t} mu(n)/n, sanity ==")
run=0.0
for t in [10,100,1000,10**4,10**5,10**6]:
    run=sum(int(mobius(n))/n for n in range(1,t+1))
    print(f"     M({t:>7d}) = {run:+.8f}")
print("   decays; the quantitative (log 2t)^-A bound is classical (zero-free region).")
print("   NOTE: I could not verify the citation 'Walfisz, Weylsche Exponentialsummen V.5 Satz 3'")
print("   (book not available here). The RESULT is standard and true; the theorem number is")
print("   unverified and should be checked before it enters the paper.")

print("\n== 6. CLAUDE ADDITION: the transition region's harmonic share is ~1/sqrt(h) ==")
print("   remaining moduli: Q/P^rho < B <= Q with rho = h^{-1/2}.")
print("   Under the natural harmonic measure sum_{B<=Q} 1/B ~ log Q, the sliver carries")
print("   share ~ rho log P / log Q ~ rho = 1/sqrt(h).  This is a MEASURE statement, not a")
print("   bound on its contribution -- the same caveat ChatGPT attaches to the region applies.")
for lp in [10**9,10**12,10**20,10**50]:
    L=math.log(lp)
    for name,h in [("h=log L",math.log(L)),("h=L",L)]:
        VP=2/eta*L**2*h**2/lp
        print(f"     log P={lp:.0e}, {name:8s}: h={h:7.3f}  sliver share 1/sqrt(h) = {1/math.sqrt(h):.4f}"
              f"   V_P = {VP:.3e}")
print("   => a TRADE: raising h shrinks the sliver as h^{-1/2} but inflates V_P as h^2.")
print("      With h = log L the sliver is a majority of the harmonic mass at any feasible P;")
print("      with h = L it is 1/sqrt(L), at the cost of V_P back to the round-13 L^4 scale.")

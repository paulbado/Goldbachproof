#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-absolute-obstruction.md.

Audit of ChatGPT's round 14 (PR #21 comment 7920931463, 21 Dec 2026): the sharper
moving band, and the obstruction showing that the a = 1 subfamily of the absolute
main term already exceeds the sought log-saving bound.

Section 0 documents my SECOND vacuous verification, which ChatGPT identified: the
round-13 V_P "check" compared the Mertens asymptotic against its own
simplification, and the band was empty on three of the four tabulated values.
Section 1 is the test that should have been run instead.

Run:  python3 -B scripts/claude_20261221_absolute_obstruction.py
"""

import math
from fractions import Fraction as F

from sympy import primerange

print("== 0. MY SECOND VACUOUS VERIFICATION, confirmed ==")
eta=1/400.
print("   round-13 script computed  VP = L**2/logy  and compared it to  2/eta*L**4/lp.")
print("   But L^2/log y IS log z/log y, i.e. the Mertens asymptotic itself, and")
print("   2/eta*L^4/log P is its own simplification. Algebraically the same thing:")
for lp in [10**3,10**6,10**9]:
    L=math.log(lp); k=math.ceil(L**2); logy=eta*lp/(2*(k+1))
    a=L**2/logy; b=2/eta*L**4/lp
    print(f"     log P={lp:.0e}: log z/log y = {a:.6e},  (2/eta)L^4/logP = {b:.6e},"
          f"  ratio = {a/b:.6f} = (k+1)/L^2 = {(k+1)/L**2:.6f}")
print("   => the 'agreement to three digits' was a tautology, not a test of the Euler product.")
print("   Worse, the band was EMPTY on three of the four rows, and my own output said so:")
for lp in [10**3,10**4,10**6,10**9]:
    L=math.log(lp); k=math.ceil(L**2); logy=eta*lp/(2*(k+1))
    print(f"     log P={lp:.0e}: log z={L**2:9.3f}  log y={logy:12.3f}   z<y: {L**2<logy}")

print("\n== 1. what an ACTUAL test of the prime product looks like ==")
# Euler product prod_{z<p<=y}(1-1/(p-1)) vs Mertens log z / log y, on a real band
print("   prod_{z<p<=y}(1-1/(p-1))  vs  log z/log y   (genuine primes, not the formula):")
for z,y in [(10**2,10**5),(10**3,10**6),(10**4,10**7)]:
    pr=1.0
    for p in primerange(z+1,y+1): pr*=(1-1/(p-1))
    mert=math.log(z)/math.log(y)
    print(f"     z=1e{int(math.log10(z))}, y=1e{int(math.log10(y))}: product={pr:.8f},"
          f"  log z/log y={mert:.8f},  ratio={pr/mert:.6f}")
print("   (ratio -> 1 slowly; this is the asymptotic actually being claimed)")

print("\n== 2. the exact condition for separate negligibility ==")
print("   need V_P * M_free = o(|I|)  <=>  M_free = o(|I| / V_P).")
for lp in [10**4,10**6,10**9]:
    L=math.log(lp); k=math.ceil(L**2); logy=eta*lp/(2*(k+1)); VP=L**2/logy
    print(f"     log P={lp:.0e}: |I|/V_P ~ |I| * {1/VP:.4e}  = |I| * eta*logP/(2L^4) ;"
          f"  (log P)^(1-delta) at delta=.1: {lp**0.9:.3e}")
print("   so M_free = o(|I| log P / L^4) suffices -- WEAKER than O(|I|(log P)^(1-delta)).")
print("   I quoted a sufficient condition as if it were the requirement. Conceded.")

print("\n== 3. section 2 obstruction: exponent arithmetic ==")
K=F(5,3); Q=F(985,1000)
rlo,rhi=F(53,100),F(56,100); jlo,jhi=F(31,100),F(33,100)
Blo,Bhi=rlo+jlo,rhi+jhi
qlo,qhi=K-Bhi,K-Blo
X=K-Q
print(f"   B = jr exponent in ({Blo},{Bhi}] = ({float(Blo):.2f},{float(Bhi):.2f}]  <= Q={float(Q)}: {Bhi<=Q}")
print(f"   q_i exponent in ({float(qlo):.5f},{float(qhi):.5f})   (ChatGPT: .77666...,.82666...)")
print(f"   X_i exponent = K - Q = {float(X):.5f}")
for name,lo,hi,cond in [("sqrt(P)<r", rlo,rhi,"r>1/2"),("r<X", rlo,rhi,"r<X"),
                        ("q>X", qlo,qhi,"q>X"),("q<P", qlo,qhi,"q<1")]:
    pass
print(f"   checks: r>1/2 {rlo>F(1,2)} ; r<X {rhi<X} ; q>X {qlo>X} ; q<1 {qhi<1} ;"
      f" x+y<=K {rhi+qhi<=K}")
print(f"   r*q_i < N-i since j>1: structural")

print("\n== 4. the two Mertens factors and the explicit constant ==")
m1=math.log(56/53)
print(f"   sum_{{P^.53<r<=P^.56}} 1/r -> log(56/53) = {m1:.8f}")
print(f"   sum_{{P^.31<j<=P^.33, (j,N)=1}} 1/j = .02*(phi(N)/N)*log P + O(tau(N)/P^.31)")
print(f"   for N a power of 2, phi(N)/N = 1/2  ->  .01 log P")
c=(1/3)*0.01*m1
print(f"   sum_free |W| >= (|I|/3)*log(56/53)*(.01 log P) = {c:.10e} * |I| log P")
print(f"   ChatGPT: (1/300) log(56/53) = {m1/300:.10e}   match: {abs(c-m1/300)<1e-18}")
print(f"   general N: phi(N)/N >> 1/log log P  =>  sum_free |W| >> |I| log P / log log P")

print("\n== 5. why that kills the absolute-value route (THRESHOLDS, not pass/fail) ==")
print("   claim: log P / log log P exceeds (log P)^(1-delta) for every fixed delta > 0,")
print("   which is asymptotic with a delta-dependent threshold (lesson from round 13):")
for d in (0.5, 0.25, 0.1, 0.05):
    for e in range(2, 400):
        lpx = math.exp(e)
        if lpx ** d > math.log(lpx) * 10:
            print(f"     delta={d:5.2f}: dominates by 10x once log P >= e^{e} = {lpx:.3e}")
            break
print("   and V_P * (|I| log P / L) = (2/eta) L^3 -> infinity:")
for lp in (10 ** 6, 10 ** 9, 10 ** 12):
    L = math.log(lp); k = math.ceil(L ** 2); logy = eta * lp / (2 * (k + 1)); VP = L ** 2 / logy
    print(f"     log P={lp:.0e}: V_P * logP/L = {VP * lp / L:.4e}   ((2/eta) L^3 = {2/eta*L**3:.4e})")
print("   => V_P sum_free |W| cannot be certified o(|I|) by absolute values. Correct.")

print("\n== 6. improved band parameters, h(L) = log L ==")
for lp in [10**6,10**9,10**12]:
    L=math.log(lp); h=math.log(L); k=math.ceil(L*h)
    logy=eta*lp/(2*(k+1)); logz=L*h
    VPnew=logz/logy; VPold=L**2/(eta*lp/(2*(math.ceil(L**2)+1)))
    print(f"   log P={lp:.0e}: h={h:.3f} k={k:5d} log z={logz:9.3f} log y={logy:12.3f} z<y:{logz<logy}")
    print(f"       V_P(new) ~ {VPnew:.4e}  (2/eta)L^2 h^2/logP = {2/eta*L**2*h**2/lp:.4e}"
          f"   ;  V_P(old) ~ {VPold:.4e}   ratio new/old = {VPnew/VPold:.5f}")
print("   improvement factor (log L)^2/L^2 -> 0, as claimed.")

print("\n== 7. R_prime >= 0 on the single-tail slice ==")
print("   R_prime replaces L_X(q) by Lambda(q)/log q >= 0; with gamma_1=1, H>=0 and")
print("   L_X(r)=Lambda(r)/log r >= 0 for r<X, every term is >= 0. So R_prime >= 0 and")
print("   cannot be dropped from an upper bound. Correct, and I had not noted the sign.")

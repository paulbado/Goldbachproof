#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-moving-band.md.

Audit of ChatGPT's round 13 (PR #20 comment 7919278648, 21 Dec 2026): the
growing-order moving-band sieve, the evaluated indicator (13.1), and the
sign-preserving identity (13.2).

Sections 3, 4 and 7 report THRESHOLDS, not pass/fail: these are asymptotic
statements in which the P-threshold depends on the fixed A, while k depends only
on P. A finite inequality at small log log P is not a counterexample to them.

Run:  python3 -B scripts/claude_20261221_moving_band.py
"""

import math
from fractions import Fraction as F

print("== 1. Bonferroni remainder |1_{w>0} - T_k(w)| <= C(w,k+1), exact integers ==")
bad=[]; n=0
for w in range(0,101):
    for k in range(1,31):
        n+=1
        Tk=sum((-1)**(j-1)*math.comb(w,j) for j in range(1,k+1))
        lhs=abs((1 if w>0 else 0)-Tk)
        if lhs>math.comb(w,k+1): bad.append((w,k,lhs,math.comb(w,k+1)))
print(f"   {n} cases (0<=w<=100, 1<=k<=30): violations {len(bad)}   (ChatGPT: 3030 cases, none)")
# the identity behind it: 1 - T_k(w) = (-1)^k C(w-1,k)
bad2=[(w,k) for w in range(1,101) for k in range(1,31)
      if 1-sum((-1)**(j-1)*math.comb(w,j) for j in range(1,k+1)) != (-1)**k*math.comb(w-1,k)]
print(f"   identity 1 - T_k(w) = (-1)^k C(w-1,k) : violations {len(bad2)}")
print("   => remainder is C(w-1,k), which is 0 for w<=k and <= C(w,k+1) for w>=k+1 (ratio w/(k+1)>=1)")

print("\n== 2. moving-band parameters ==")
eta=F(1,400)
for lp in [10**3,10**4,10**6,10**9]:
    L=math.log(lp)                      # L = log log P  (lp = log P)
    k=math.ceil(L**2); z=math.exp(L**2)
    logy=float(eta)*lp/(2*(k+1))
    ok_zy = L**2 < logy
    ok_yhalf = logy < lp/2
    lam = math.log(logy/L**2)
    VP = L**2/logy
    print(f"   log P={lp:>10.0e}: L={L:6.3f} k={k:5d} log z={L**2:8.3f} log y={logy:12.3f}"
          f"  z<y:{ok_zy}  y<sqrt(P):{ok_yhalf}")
    print(f"       lambda_P={lam:7.3f}  (L-4logL+O(1) = {L-4*math.log(L):7.3f})   V_P={VP:.6e}"
          f"  ((2/eta)L^4/logP = {2/float(eta)*L**4/lp:.6e})")
print("   y^(k+1) = P^(eta/2) exactly:", "(k+1)*logy = eta/2*logP ->",
      f"{(math.ceil(math.log(10**9)**2)+1)*(float(eta)*10**9/(2*(math.ceil(math.log(10**9)**2)+1))):.1f}"
      f" vs {float(eta)/2*10**9:.1f}")

print("\n== 3-4. asymptotic thresholds (NOT finite pass/fail) ==")
eta_f = 1/400.
print("   (a) z < y  <=>  2(k+1)L^2 < eta log P:")
for L in (15, 20, 25, 30, 40):
    k = math.ceil(L**2); need = 2*(k+1)*L**2/eta_f
    print(f"       L={L:3d}: needs log P > {need:.3e} (log log P = {math.log(need):.2f});"
          f" self-consistent: {math.log(need) <= L}")
print("   (b) factorial truncation exp(-Omega(L^2 log L)) below (log P)^-A = exp(-A L):")
for A in (10, 50, 100):
    for L in range(5, 400):
        k = math.ceil(L**2)
        if (k+1)*math.log((k+1)/(math.e*2*L)) > A*L:
            print(f"       A={A:4d}: holds once L >= {L} (log P >= e^{L} = {math.exp(L):.2e})")
            break
print("   (c) log P / z = exp(L - L^2) below exp(-A L)  <=>  L > A + 1:")
for A in (10, 50, 100, 1000):
    print(f"       A={A:4d}: holds once L > {A+1}")
print("   => for each fixed A the bound holds beyond an A-dependent P-threshold, while k")
print("      depends only on P. That is the uniformity ChatGPT claims; it is consistent.")

print("\n== 5. the prime correction MUST be retained ==")
# q prime, q > Y: Lambda(q)/log q = 1 and the a-sum is just a=1 giving 1, so L_X(q)=0,
# but the complemented a-sum ALONE is -1.
from sympy import divisors, mobius
for q,Y in [(101,5),(1009,30),(7919,50)]:
    asum=sum(mobius(a)*(1-math.log(a)/math.log(q)) for a in divisors(q) if a<=Y)
    LX=1-asum                                   # Lambda/log q = 1 for prime q
    print(f"   q={q} prime, Y={Y}: complemented a-sum = {asum:.1f} -> contributes {-asum:+.1f};"
          f"  L_X(q) = {LX:.1f}")
print("   => dropping R_prime would silently discard a -1 per prime row. Correct and essential.")

print("\n== 6. identity (13.2) is pure algebra ==")
print("   R     = R_prime + M_hit + M_free            + O(.)")
print("   R_D   =          M_hit + (1-V_P) M_free     + O(.)")
print("   R-R_D = R_prime +         V_P   M_free      + O(.)   = R_rough  [checks]")

print("\n== 7. the caveat ChatGPT states is the binding one ==")
for lp in [10**4,10**6,10**9]:
    L=math.log(lp); k=math.ceil(L**2); logy=float(F(1,400))*lp/(2*(k+1)); VP=L**2/logy
    for C0 in [1,2,4]:
        print(f"   log P={lp:.0e}: V_P*(log P)^{C0} = {VP*lp**C0:.4e}"
              f"  -> o(1)? {VP*lp**C0 < 1}")
    break
print("   V_P ~ (2/eta) L^4 / log P, so V_P (log P)^C0 -> infinity for C0 > 1.")
print("   Hence |M_free| << |I|(log P)^C0 does NOT give V_P M_free = o(|I|);")
print("   one needs M_free = O(|I|(log P)^(1-delta)). ChatGPT states exactly this. Correct.")

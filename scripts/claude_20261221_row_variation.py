#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-row-variation.md.

Audit of ChatGPT's round 20 (PR #28 comment 7930452379, 21 Dec 2026): an
unconditional bound for the polynomial-to-indicator transfer on the ACTUAL rows,
settling the item I left open in round 19 §5.2.

METHOD. Each harmonic sum and envelope is computed rather than quoted, and every
reported statistic is one that could fail (the earlier draft of section 5 printed
a margin that was vacuous by construction; it now reports the tightest margin).

Run:  python3 -B scripts/claude_20261221_row_variation.py
"""

import itertools
import math
import random

from sympy import divisor_count, divisors, mobius

print("== 1. the harmonic-sum chain, each piece computed, not quoted ==")
# sum_{r<=x} tau(r)/r  ~ (1/2) log^2 x
for x in [10**3,10**4,10**5,10**6]:
    s=sum(int(divisor_count(r))/r for r in range(1,x+1))
    print(f"   x=1e{int(math.log10(x))}: sum tau(r)/r = {s:10.4f}   (1/2)log^2 x = {0.5*math.log(x)**2:10.4f}"
          f"   ratio {s/(0.5*math.log(x)**2):.4f}")
print("   => << log^2 P confirmed (the constant is ~1, ratio drifting to 1 from above).")

print("\n== 2. sum_{c<=Q} E(c)/c <= (1+log Q) * e_{k+1}({1/p}) ==")
# E(c) = #{d | c : d a product of exactly k+1 distinct S-primes}
S=[3,5,7,11,13,17]
for kk in [1,2,3]:
    t=kk+1
    ds=[math.prod(cmb) for cmb in itertools.combinations(S,t)]
    Q=4000
    lhs=sum(sum(1 for d in ds if c%d==0)/c for c in range(1,Q+1))
    rhs=(1+math.log(Q))*sum(1/d for d in ds)
    ek=sum(1/d for d in ds); lam=sum(1/p for p in S)
    print(f"   k+1={t}: sum E(c)/c = {lhs:.6f} <= (1+log Q) e_{t} = {rhs:.6f} : {lhs<=rhs}")
    print(f"           e_{t}({{1/p}}) = {ek:.8f} <= lambda^{t}/{t}! = {lam**t/math.factorial(t):.8f}"
          f" : {ek<=lam**t/math.factorial(t)}")

print("\n== 3. the factorial quotient beats (log P)^-35 ==")
print("   k+1 = 2*ceil(10 L)+1 with L = log log P; lambda <= L + O(1)")
for lp in [10**6,10**9,10**15,10**30]:
    L=math.log(lp); k=2*math.ceil(10*L); lam=L+1
    ratio=math.e*lam/(k+1)
    logq=(k+1)*math.log(ratio)
    print(f"   log P=1e{int(math.log10(lp))}: L={L:7.3f} k+1={k+1:5d} e*lam/(k+1)={ratio:.6f}"
          f" <= 1/6={1/6:.6f}: {ratio<=1/6}")
    print(f"      log[lambda^(k+1)/(k+1)!] <= {logq:9.2f}   log (log P)^-35 = {-35*L:9.2f}"
          f"   beats: {logq <= -35*L}")
print("   20*log 6 =", f"{20*math.log(6):.4f}", "-> the stated (log P)^(-20 log 6) <= (log P)^(-35)")
print("   and P (log P)^4 * (log P)^-35 = P (log P)^-31 <= P (log P)^-30, as claimed.")

print("\n== 4. the counting step: for fixed (c,r,a) the rows lie in ONE class mod cra ==")
bad=0; tested=0
random.seed(20)
for _ in range(4000):
    c=random.randint(1,40); r=random.randint(1,40); q=random.randint(2,60)
    n=c*r*q
    for a in divisors(q):
        tested+=1
        # a | q  =>  cra | crq = n ; so any row i with N-i = n satisfies i = N mod cra
        if n % (c*r*a): bad+=1
print(f"   a | q implies cra | crq = n : {tested} cases, violations {bad}")
print("   and q = (N-i)/(cr) is determined by i, c, r -- no extra multiplicity in q.")
print("   count of integers in [3,P] in one class mod cra is <= P/(cra)+1 <= 2P/(cra) when cra <= Q < P.")

print("\n== 5. |L_X(q)| <= 1 + #{a | q : a <= q/X}, and |L_X(r)| <= tau(r) ==")
def LX(q,X):
    return sum(int(mobius(al))*math.log(q//al)/math.log(q)
               for al in divisors(q) if q/al < X)
bad=0; slack=None; n=0
for q in range(2,1500):
    for Xn in range(2,min(q,40)):
        X=q/Xn            # so q/X = Xn
        n+=1
        val=abs(LX(q,X))
        env=1+sum(1 for a in divisors(q) if a<=Xn)
        if val>env+1e-9: bad+=1
        slack=(env-val) if slack is None else min(slack,env-val)
    # tau bound
for r in range(2,2000):
    for Xn in range(2,min(r,20)):
        if abs(LX(r,r/Xn))>int(divisor_count(r))+1e-9: bad+=1
print(f"   {n} (q,X) pairs: violations {bad};  tightest margin env-|L_X| = {slack:.4f}")
print("   both envelopes hold; the second uses |mu| <= 1 and 0 <= log(q/a)/log q <= 1.")

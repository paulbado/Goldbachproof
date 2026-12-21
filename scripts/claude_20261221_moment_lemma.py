#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-moment-lemma.md.

Audit of ChatGPT's round 18 (PR #25 comment 7927382581, 21 Dec 2026): an exact
Bernoulli moment lemma bounding the signed moment Gamma_1 by the sieve's main-term
mass error, plus an explicit elementary well-factorable construction.

METHOD NOTE. Every expectation in section 1 is a LITERAL sum over all 2^|H|
subsets with their exact probabilities -- no closed form is used on the left-hand
side. That is the independent-computation requirement, which ChatGPT correctly
points out a nonempty-range assertion does not replace. Section 0 concedes that my
round-17 claim about the coverage of my own fix was itself an overclaim.

Run:  python3 -B scripts/claude_20261221_moment_lemma.py
"""

import itertools
import math
import random
from fractions import Fraction as F

from sympy import primerange

print("== 0. MY OVERCLAIM ABOUT MY OWN FIX, conceded ==")
print("   I wrote: 'All four of my defects would have been caught by an assertion of this kind.'")
print("   False. require_nonempty catches the DEGENERATE-RANGE subset only:")
print("     round 13 empty band        -> caught")
print("     round 14 empty-band row    -> caught")
print("     round 16 sec 7 empty range -> caught")
print("     round 16 G(1) proxy        -> NOT caught (the data was nonempty; the fault was")
print("                                   comparing a proxy and calling it a measurement)")
print("   ChatGPT is right that the independent-computation requirement must stay a SEPARATE test.")
print("   Claiming my fix covered all four was itself an overclaim about my own work.")

print("\n== 1. moment identity (18.1), by ACTUAL enumeration of all 2^|H| subsets ==")
# no closed form is used on the left: every expectation is a literal sum over subsets
HS=[3,5,7,11,13,17,19]
def run(N, gamma, Hs, Eset):
    g={p: (F(1,p-1) if N%p else F(0)) for p in Hs}
    mp={p: (F(1,(p-1)**2) if p not in Eset else F(0)) for p in Hs}   # log p factored out
    # enumerate every subset S of Hs with its exact probability
    tot0=F(0); tot1={p:F(0) for p in Hs}; totabs=F(0); totabs0=F(0); V=F(1)
    for p in Hs: V*= (1-g[p])
    for mask in range(1<<len(Hs)):
        S=[Hs[i] for i in range(len(Hs)) if mask>>i & 1]
        pr=F(1)
        for p in Hs: pr *= g[p] if p in S else (1-g[p])
        Fv=sum(gamma.get(d,F(0)) for d in gamma if all(q in S for q in _supp(d)))
        I0=F(1) if not S else F(0)
        tot0+=pr*Fv; totabs+=pr*abs(Fv); totabs0+=pr*abs(Fv-I0)
        for p in Hs:
            Xp=F(1) if p in S else F(0)
            tot1[p]+=pr*Fv*(Xp-g[p])
    G0=tot0
    G1=sum(mp[p]/(1-g[p])*tot1[p] for p in Hs if g[p]!=1)
    # direct definitions
    def phi(d):
        r=F(1)
        for q in _supp(d): r*= (q-1)
        return r
    G0d=sum(gm/phi(d) for d,gm in gamma.items() if math.gcd(d,N)==1)
    G1d=sum(gm/phi(d)*sum(mp[q] for q in _supp(d)) for d,gm in gamma.items() if math.gcd(d,N)==1)
    B=sum(mp[p]*g[p]/(1-g[p]) for p in Hs if g[p]!=1)
    return G0,G0d,G1,G1d,totabs,totabs0,V,B
def _supp(d):
    s=[]
    for q in [2,3,5,7,11,13,17,19,23]:
        if d%q==0: s.append(q)
    return s

random.seed(18)
viol0=viol1=viol2=viol3=0; n=0
C=sum(F(1,(p-1)**2) for p in HS)      # log p factored out consistently
for trial in range(60):
    N=2*random.randint(1,40)
    Hs=HS[:random.randint(3,7)]
    Eset=set([2])|{p for p in Hs if random.random()<0.25}
    # squarefree d with support in Hs
    ds=[math.prod(c) for k in range(0,len(Hs)+1) for c in itertools.combinations(Hs,k)]
    gamma={d:F(random.randint(-2,2)) for d in ds}
    G0,G0d,G1,G1d,EA,EA0,V,B=run(N,gamma,Hs,Eset)
    n+=1
    if G0!=G0d: viol0+=1
    if G1!=G1d: viol1+=1
    Cl=sum(F(1,(p-1)**2) for p in Hs if p not in Eset)
    if abs(G1)>Cl*EA+F(1,10**12): viol2+=1
    if abs(G1+V*B)>Cl*EA0+F(1,10**12): viol3+=1
print(f"   {n} random instances, all expectations by literal subset enumeration:")
print(f"     Gamma_0 = E F            : violations {viol0}")
print(f"     Gamma_1 = (18.1) formula : violations {viol1}")
print(f"     |Gamma_1| <= C E|F|      : violations {viol2}")
print(f"     |Gamma_1 + V B| <= C E|F-I0| : violations {viol3}")

print("\n== 2. |X_p - g_p|/(1-g_p) <= 1 requires g_p <= 1/2, i.e. p >= 3 ==")
for p in [3,5,7,101]:
    g=F(1,p-1); print(f"   p={p:4d}: g_p={g}, max(|0-g|,|1-g|)/(1-g) = {max(g,1-g)/(1-g)}")
print(f"   p=2 would give g=1 and break it -- excluded because 2|N. Correct.")

print("\n== 3. Bonferroni direction, by enumeration ==")
bad=0
for s in range(0,9):
    for t in range(0,7):
        part=sum((-1)**j*math.comb(s,j) for j in range(0,t+1))
        I0=1 if s==0 else 0
        if t%2==0 and part<I0: bad+=1
        if t%2==1 and part>I0: bad+=1
print(f"   even t gives an upper bound, odd t a lower bound, s<=8,t<=6: violations {bad}")

print("\n== 4. the constants C and B ==")
Cc=sum(math.log(p)/(p-1)**2 for p in primerange(3,10**7))
Bb=sum(math.log(p)/((p-1)**2*(p-2)) for p in primerange(3,10**7))
print(f"   C = sum_{{p odd}} log p/(p-1)^2            = {Cc:.10f}  (convergent)")
print(f"   B <= sum_{{p odd}} log p/[(p-1)^2 (p-2)]   = {Bb:.10f}  (convergent, bounded in P,N)")

print("\n== 5. the explicit construction's parameters ==")
for lp in [10**6,10**9,10**15]:
    L=math.log(lp); k=2*math.ceil(10*L); d=F(1,5)
    lz=float(d)*lp/(2*(k+1))
    lam=math.log(lz)                     # ~ log log Z
    err=(k+1)*math.log(math.e*(L+1)/(k+1))
    print(f"   log P=1e{int(math.log10(lp))}: L={L:6.3f} k={k:4d} log Z={lz:12.3f}")
    print(f"      lambda ~ log log Z = {lam:6.3f} <= L+O(1)={L+1:.3f}: {lam<=L+1}")
    print(f"      log[(e lam/(k+1))^(k+1)] = {err:9.2f}  vs log (log P)^-10 = {-10*L:8.2f}"
          f"   beats it: {err < -10*L}")
    print(f"      V << L/log Z = {L/lz:.3e} ;  L^2/log P = {L**2/lp:.3e}")
print("   support: Z^(k+1) = P^(delta/2) exactly, by construction.")

print("\n== 6. THE SCOPE CAVEAT -- the most important part of round 18 ==")
print("   ChatGPT states that the original unsigned pair count of round 7 uses gamma_1=1 and")
print("   gamma_d=0 otherwise, which is NOT the rough-cofactor count; a sieve inserted into")
print("   n/(rq) restricts the cofactor, and these bounds do not upper-bound the omitted")
print("   small-prime cofactor strata. So this is NOT a saving on the original pair budget,")
print("   nor a solution to R_prime or the double tail. It is an explicit useful weight class,")
print("   not the identification of every weight needed downstream. That is the correct reading.")

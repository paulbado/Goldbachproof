#!/usr/bin/env python3
"""Verification for research/audits/claude-2026-12-21-strata-partition.md.

Audit of ChatGPT's round 19 (PR #26 comment 7928947462, 21 Dec 2026): an exact
bounded-coefficient partition of the least-prime cofactor strata, a simultaneous
moment estimate that avoids a pi(Z) loss, and the conservation obstruction that
prevents it from yielding a budget gain.

METHOD. Every expectation is a literal sum over all 2^|H| subsets with exact
rational probabilities; no closed form appears on the left-hand side. Section 0
concedes that my round-18 lambda row reported a formula rather than a prime sum.

Run:  python3 -B scripts/claude_20261221_strata_partition.py
"""

import itertools
import math
import random
from fractions import Fraction as F

from sympy import primerange

print("== 0. MY ROUND-18 lambda ROW: a formula, not a prime sum ==")
eta=F(1,5)
for lp in [10**6,10**9,10**15]:
    L=math.log(lp); k=2*math.ceil(10*L)
    lz=float(eta)*lp/(2*(k+1))                 # log Z
    Z=math.exp(min(lz,40))                      # cap so the enumeration is feasible
    formula=math.log(lz)                        # what I printed as "lambda ~ log log Z"
    if lz<=40:
        actual=sum(1/(p-1) for p in primerange(3,int(Z)+1))
        print(f"   log P=1e{int(math.log10(lp))}: log Z={lz:.3f}; my printed value {formula:.4f}"
              f"   ACTUAL sum_{{3<=p<=Z}} 1/(p-1) = {actual:.4f}   gap {abs(actual-formula):.4f}")
    else:
        print(f"   log P=1e{int(math.log10(lp))}: log Z={lz:.3e} -> Z beyond enumeration;"
              f" my printed value {formula:.4f} is the asymptote only")
print("   I labelled it 'lambda ~ log log Z', so it was flagged -- but it is still a formula")
print("   standing in for the real quantity. The analytic bound lambda <= L+O(1) is what carries")
print("   the argument, as ChatGPT says, so nothing depends on the row.")

print("\n== 1. the mixed partition is EXACT, by enumeration ==")
def e_a(T, S, a):
    return sum(1 for D in itertools.combinations(T,a) if all(q in S for q in D))
def F_t(T, S, t):
    return sum((-1)**a * e_a(T,S,a) for a in range(0,t+1))
def I0(H,S):  return 1 if not (set(S)&set(H)) else 0
def Ip(H,S,p):
    return 1 if (p in S and not any(q in S for q in H if q<p)) else 0

H=[3,5,7,11,13,17,19]
viol_part=viol_up=viol_lo=viol_dir=0; n=0
for k in [2,4,6]:
    for mask in range(1<<len(H)):
        S=[H[i] for i in range(len(H)) if mask>>i&1]
        G0=F_t(H,S,k)
        Gp={p: (1 if p in S else 0)*F_t([q for q in H if q<p],S,k-1) for p in H}
        n+=1
        if G0+sum(Gp.values())!=1: viol_part+=1
        if G0 < I0(H,S): viol_dir+=1
        for p in H:
            if Gp[p] > Ip(H,S,p): viol_dir+=1
        # aggregate upper / lower identities
        up = F_t(H,S,k) + sum((1 if p in S else 0)*F_t([q for q in H if q<p],S,k) for p in H)
        if up != 1 + e_a(H,S,k+1): viol_up+=1
        lo = F_t(H,S,k+1) + sum((1 if p in S else 0)*F_t([q for q in H if q<p],S,k+1) for p in H)
        if lo != 1 - e_a(H,S,k+2): viol_lo+=1
print(f"   {n} (k,subset) cases over 2^7 subsets, k in {{2,4,6}}:")
print(f"     G_0 + sum_p G_p = 1 exactly      : violations {viol_part}")
print(f"     G_0 >= I_0 and G_p <= I_p        : violations {viol_dir}")
print(f"     upper aggregate = 1 + e_{{k+1}}    : violations {viol_up}")
print(f"     lower aggregate = 1 - e_{{k+2}}    : violations {viol_lo}")

print("\n== 2. aggregate coefficient bound 2 ==")
bad=0
for k in [2,4]:
    for trial in range(200):
        u={0:random.uniform(-1,1)}
        for p in H: u[p]=random.uniform(-1,1)
        # coefficient of monomial D in sum_s u_s G_s  is  (-1)^|D| (u_0 - u_max(D))
        for a in range(1,k+1):
            for D in itertools.combinations(H,a):
                c=(-1)**a*(u[0]-u[max(D)])
                if abs(c)>2+1e-12: bad+=1
print(f"   random |u_s|<=1, coefficients (-1)^a (u_0 - u_max(D)): |c| > 2 in {bad} cases")

print("\n== 3. the sign-cancellation identity sum_s E|G_s - I_s| = 2 E(G_0 - I_0) ==")
random.seed(19); bad=0; shown=0
for trial in range(40):
    N=2*random.randint(1,30); k=random.choice([2,4])
    Hs=H[:random.randint(4,7)]
    g={p:(F(1,p-1) if N%p else F(0)) for p in Hs}
    tot_abs=F(0); tot_G0mI0=F(0)
    for mask in range(1<<len(Hs)):
        S=[Hs[i] for i in range(len(Hs)) if mask>>i&1]
        pr=F(1)
        for p in Hs: pr*= g[p] if p in S else (1-g[p])
        G0=F_t(Hs,S,k); d0=G0-I0(Hs,S)
        s_abs=abs(d0)+sum(abs(((1 if p in S else 0)*F_t([q for q in Hs if q<p],S,k-1))-Ip(Hs,S,p)) for p in Hs)
        tot_abs+=pr*s_abs; tot_G0mI0+=pr*d0
    if tot_abs!=2*tot_G0mI0: bad+=1
    if shown<2: print(f"     sample: sum_s E|G_s-I_s| = {float(tot_abs):.3e} = 2 E(G_0-I_0) = {float(2*tot_G0mI0):.3e}"); shown+=1
print(f"   40 random instances, exact rationals: violations {bad}")

print("\n== 4. the first-moment formulas w_0, w_p ==")
random.seed(190); bad0=badp=badsum=badC=0
for trial in range(40):
    N=2*random.randint(1,30); Hs=H[:random.randint(4,7)]
    g={p:(F(1,p-1) if N%p else F(0)) for p in Hs}
    m={p:F(1,(p-1)**2) for p in Hs}            # rational proxy, log p factored out
    V=F(1)
    for p in Hs: V*=(1-g[p])
    v={0:V}
    for p in Hs:
        t=g[p]
        for q in Hs:
            if q<p: t*=(1-g[q])
        v[p]=t
    # literal enumeration of E[I_s M]
    EM={0:F(0)}; EM.update({p:F(0) for p in Hs})
    for mask in range(1<<len(Hs)):
        S=[Hs[i] for i in range(len(Hs)) if mask>>i&1]
        pr=F(1)
        for p in Hs: pr*= g[p] if p in S else (1-g[p])
        M=sum(m[q]*((1 if q in S else 0)-g[q])/(1-g[q]) for q in Hs if g[q]!=1)
        EM[0]+=pr*I0(Hs,S)*M
        for p in Hs: EM[p]+=pr*Ip(Hs,S,p)*M
    w0=-V*sum(m[q]*g[q]/(1-g[q]) for q in Hs if g[q]!=1)
    if EM[0]!=w0: bad0+=1
    for p in Hs:
        wp=v[p]*(m[p]-sum(m[q]*g[q]/(1-g[q]) for q in Hs if q<p and g[q]!=1))
        if EM[p]!=wp: badp+=1
    if sum(EM.values())!=0: badsum+=1
    C=sum(m[q] for q in Hs)
    if sum(abs(x) for x in EM.values())>C: badC+=1
print(f"   40 instances, every E[I_s M] by literal subset enumeration:")
print(f"     w_0 formula : violations {bad0}")
print(f"     w_p formula : violations {badp}")
print(f"     sum_s w_s = 0 : violations {badsum}")
print(f"     sum_s |w_s| <= C : violations {badC}")

print("\n== 5. support and the even-k requirement ==")
for k in [2,4,6]:
    print(f"   k={k}: Z^k = P^(delta k/[2(k+1)]) < P^(delta/2) since k/(k+1)<1 : {k/(k+1)<1}")
print("   k even is what makes G_0 = F_k an UPPER Bonferroni bound and G_p = X_p F_{k-1} a LOWER one;")
print("   with k odd both directions reverse, which is why the construction fixes k even.")

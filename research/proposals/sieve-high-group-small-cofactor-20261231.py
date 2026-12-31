#!/usr/bin/env python3
"""Exact rational exponent/cap certificate; finite incidence diagnostics.
No floating-point number participates in a proof inequality."""
from fractions import Fraction as F
from math import isqrt
from random import Random

K0,K1 = F(5,3),F(42,25)
alpha,eps = F(1,100000), F(1,1000000)
D0=K1-1+eps+2*alpha
lam=F(1599,10000)
wmin=F(1,4000)
smin=F(14924,10000)
umin,tmin=F(5624,10000),F(74615,100000)
beta=F(1,20000)
epsden=F(1,1000000)
rows=[(smin,F('1.495'),4),(F('1.495'),F('1.529'),5),
      (F('1.529'),F('1.551'),6),(F('1.551'),F('1.568'),7),
      (F('1.568'),F('1.580'),8),(F('1.580'),F('1.597'),10),
      (F('1.597'),F('1.608'),12),(F('1.608'),F('1.622'),16),
      (F('1.622'),F('1.635'),24),(F('1.635'),None,3000)]
zmargin=[]; hmargin=[]
for sl,sh,k in rows:
    z=wmin-alpha if sh is None else K0-sh-alpha
    zm=k*z-D0
    hm=sl-(1-F(1,2*k))*F(12,5)*D0
    assert zm>0 and hm>0
    zmargin.append(zm);hmargin.append(hm)
    print("s band",str(sl),str(sh),"k",k,"kz-D =",zm,"s-(1-1/(2k))*12D/5 =",hm)
assert min(hmargin)>F(29,10000)
assert min(hmargin)/6 - epsden*D0 > F(48,100000)
# Large corner: first max branch -alpha, second & fourth below.
assert (K1-1+eps-tmin)/2 < -F(3,100)
assert K1/2-1+eps+lam <= -F(99,1000000)
# At any fixed xi>0, eps'=min(eps,xi/8), and t<=1-xi/2 gives third branch <=-3xi/16.
# Small corner: periodic and Euler discrepancy.
assert wmin-alpha-alpha-beta >= F(18,100000)
assert min(umin,tmin) > 2*alpha+beta
# Products AC and BC exceed D except at most eps+3alpha;
# prime-power squared L2 error of smallest q then suffices.
partner_loss=eps+3*alpha
pp_saving=min(umin/2,3*umin/2-D0)
assert pp_saving-partner_loss > F(16,100)
assert umin - D0/2 - partner_loss/2 > F(22,100)
# Low-t reciprocal area and resulting actual pointwise asymptotic cap.
s0,tau = F(597,400), F(157,200)
mass=(tau-s0/2)**2/(tau*(s0-tau)); cap=2/lam*mass
assert mass==F(961,355448) and cap==F(2402500,71045169)
assert cap<F(339,10000)
assert F(149,1000)-cap > F(1151,10000)
# Full high-region harmonic upper from eff99497's exact covering, using as dependency.
full_cap=F(59395527740771,10**15)*2/lam
assert full_cap < F(744,1000)
print("min k z-D",min(zmargin),"min h coefficient",min(hmargin))
print("low strip cap",cap,"remaining high target", F(149,1000)-cap, "full high sector cap",full_cap)

# Sharper low-strip bracket and row-scale density transfer.
Lc=Uc=F(0)
a=s0/2
for i in range(200):
    l=a+(tau-a)*i/200; r=a+(tau-a)*(i+1)/200
    area=(r-a)**2-(l-a)**2
    Lc+=area/r**2
    Uc+=area/(r*(s0-r))
rounding=10**10
Lc=F(Lc.numerator*rounding//Lc.denominator,rounding)
Uc=F(-(-Uc.numerator*rounding//Uc.denominator),rounding)
assert Lc==F(7873,3125000) and Uc==F(5400013,2000000000)
low_cap=2/lam*Uc
total_m=F(59395527740771,10**15)
density=1-(total_m-Lc)/(F(149,1000)-low_cap)
assert low_cap==F(5400013,159900000)
assert density==F(93305877782507171,184250870000000000)
assert density>F(506,1000)
GM_margin=1-K1+(F(13,15)-F(1,100000))*(tau-F(1,24000))
assert GM_margin==F(2083483,7200000000)>0
print("sharp low harmonic bracket",Lc,Uc,"low actual cap",low_cap)
print("row-scale good density lower",density,"GM margin",GM_margin)

# Finite diagnostics (no claim of asymptotic proof or effective P0).
# Count by actual divisibility and compare to independent row scan for low-strip pairs.
def primes(n):
    p=bytearray(b'\x01')*(n+1); p[:2]=b'\x00\x00'
    for k in range(2,isqrt(n)+1):
        if p[k]:
            p[k*k:n+1:k]=b'\x00'*((n-k*k)//k+1)
    return [i for i in range(2,n+1) if p[i]]
def iroot(n,k):
    lo,hi=0,1<<(n.bit_length()//k+2)
    while hi-lo>1:
        m=(lo+hi)//2
        if m**k<=n:lo=m
        else:hi=m
    return lo
rng=Random(315311)
tests=0
for P in [1009,3001,10007,30011]:
    ps=primes(P); assert ps[-1]==P
    lower=iroot(P**5,3)+1
    upper=iroot(P**42,25)
    s0bound=P**597
    qs=[q for q in ps if q**16>P**9 and q**200<=P**157]
    qr=[(q*r,q,r) for i,q in enumerate(qs) for r in qs[i+1:] if (q*r)**400>s0bound]
    S=set(ps[1:])
    max_ratio=F(0)
    for _ in range(25):
        N=2*rng.randint((lower+1)//2,upper//2)
        n3000=N**3000
        found={}
        for b,q,r in qr:
            ell=N%b
            if ell in S and b**3000*P<=n3000:
                assert ell not in found # high-pair uniqueness
                found[ell]=(q,r)
        if P<=3001:
            independently={}
            for ell in S:
                row=N-ell
                fs=[q for q in qs if row%q==0]
                for i,q in enumerate(fs):
                    for r in fs[i+1:]:
                        if (q*r)**400>s0bound and (q*r)**3000*P<=n3000:
                            assert ell not in independently
                            independently[ell]=(q,r)
            assert found==independently
        max_ratio=max(max_ratio,F(len(found),len(S)))
        tests+=1
    print("finite P",P,"low products",len(qr),"largest sampled normalized count",max_ratio)
print("finite heights diagnosed:",tests,"(50 independent row comparisons)")

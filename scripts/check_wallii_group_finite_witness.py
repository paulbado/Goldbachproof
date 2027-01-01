"""Finite diagnostic only; not a counterexample to an asymptotic theorem.
Uses dyadic envelopes and lower-edge core/rest, H as half of ordered reciprocal products.
"""
import math
from itertools import combinations
from collections import defaultdict
def sieve(n):
    a=bytearray(b'\x01')*(n+1);a[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(n)+1):
        if a[p]:a[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return [i for i in range(n+1) if a[i]]
def run(P):
    ps=sieve(P); m=len(ps)-1; labels=ps[1:]; h=.93
    lp=math.log(P); d=1/3000
    primes=[p for p in ps if p*p>P]
    # square-root dyadic bin
    bins=defaultdict(list); bp={}
    for q in primes:
        i=math.floor(math.log(q/math.sqrt(P),2));bins[i].append(q);bp[q]=i
    lo={i:.5+i*math.log(2)/lp for i in bins}
    hi={i:min(1,.5+(i+1)*math.log(2)/lp) for i in bins}
    rec={i:sum(1/q for q in bins[i]) for i in bins}
    n0=math.ceil(P**(5/3));n1=math.floor(P**1.68)
    top=(-1,None)
    for N in range(n0+(n0%2),n1+1,2):
        K=math.log(N)/lp;H=defaultdict(float);J=defaultdict(float);grp={}
        for i in bins:
            for j in bins:
                if j<i:continue
                s=lo[i]+lo[j]
                if s<=1.1 or s>K-d:continue
                w=min(1,min(hi[i],h)+min(hi[j],h)-h+(max(0,2*h/3-s/2) if s<=K-.5 else 0))
                g=math.ceil(16*w-1e-13)
                grp[i,j]=g; H[g]+=rec[i]*rec[j]*(.5 if i==j else 1)
        for ell in labels:
            a=N-ell
            factors=[q for q in primes if a%q==0]
            for q,r in combinations(factors,2):
                g=grp.get((bp[q],bp[r]))
                if g is not None:J[g]+=1/m
        V=2*sum(max(0,J[g]-v)**2/v for g,v in H.items() if v>0)
        if V>top[0]:top=V,N
    print(P,n1-n0+1,top)
for p in (101,199,499,1009):run(p)
# Verify the four witness values exactly, including all dyad/group endpoints.
from fractions import Fraction as F
from math import lcm
def exact_witness(P,N):
    ps=sieve(P);m=len(ps)-1; labels=ps[1:];h=F(93,100)
    primes=[q for q in ps if q*q>P];bins=defaultdict(list);bp={}
    for q in primes:
        i=0
        while q*q>P*4**(i+1):i+=1
        bins[i].append(q);bp[q]=i
    def add(x,y):return (x[0]+y[0],x[1]+y[1])
    def sub(x,y):return (x[0]-y[0],x[1]-y[1])
    def rat(a):return (F(a),F(0))
    def le(x,y):
        a,b=sub(x,y);d=lcm(a.denominator,b.denominator)
        return P**max(0,int(a*d))*2**max(0,int(b*d)) <= P**max(0,-int(a*d))*2**max(0,-int(b*d))
    def mn(x,y):return x if le(x,y) else y
    def mx(x,y):return y if le(x,y) else x
    rec={i:sum((F(1,q) for q in bins[i]),F(0)) for i in bins}
    H=defaultdict(F);J=defaultdict(F);grp={}
    for i in bins:
        for j in bins:
            if j<i:continue
            product=P*2**(i+j)
            if product**10<=P**11 or product**3000*P>N**3000:continue
            s=(F(1),F(i+j))
            wi=mn(rat(h),mn(rat(1),(F(1,2),F(i+1))))
            wj=mn(rat(h),mn(rat(1),(F(1,2),F(j+1))))
            insurance=mx(rat(0),sub(rat(2*h/3),(s[0]/2,s[1]/2))) if product**2*P<=N*N else rat(0)
            w=mn(rat(1),add(sub(add(wi,wj),rat(h)),insurance))
            g=next(k for k in range(17) if le(w,rat(F(k,16))))
            grp[i,j]=g;H[g]+=rec[i]*rec[j]*(F(1,2) if i==j else 1)
    for ell in labels:
        factors=[q for q in primes if (N-ell)%q==0]
        for q,r in combinations(factors,2):
            g=grp.get((bp[q],bp[r]))
            if g is not None:J[g]+=F(1,m)
    V=2*sum((max(F(0),J[g]-v)**2/v for g,v in H.items() if v),F(0))
    assert N**3>=P**5 and N**25<=P**42 and N%2==0
    assert V>F(3319,10000)
    print('exact witness',P,N,float(V),'H,J',[(g,str(H[g]),str(J[g])) for g in sorted(H)])
for p,n in [(101,2274),(199,7194),(499,31710),(1009,110940)]:exact_witness(p,n)

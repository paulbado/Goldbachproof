#!/usr/bin/env python3
"""Exact constants and small finite tests of CRT and nested-rounding ingredients."""
from fractions import Fraction as F
from math import gcd, prod, isqrt
from itertools import combinations
from random import Random
c,a0,K=F('.071'),F('.001'),F('1.6687')
rows=[
('.02465','.081','.990','1.057','.00144855','.00144852'),
('.01855','.122','.985','1.086','.00114755','.00114752'),
('.02465','.112','.986','1.079','.00144940','.00144935'),
('.01855','.182','.978','1.127','.00114881','.00114879')]
for row in rows:
    h,alpha,lower,upper,threshold,R=map(F,row)
    mu=c*h-h*h/2
    I=h*(6*c*c+6*c*c*h-8*c**3-2*h*h-h**3)/24
    mean=mu+alpha*(I-a0**3/6)
    fmin=1-alpha*c*K; fmax=1+alpha*(K*K/4+mu)
    assert lower<fmin<fmax<upper
    assert mean-threshold>F(7,400000000) and threshold>R
    print('margins h,alpha,min,max,mean',float(h),float(alpha),float(fmin),float(fmax),float(mean))
    # Exact density cancellation.
    for V in map(F,['.02','.1','.3']):
        for logt in [100,200,1000]:
            assert (V-F(1,logt))/(V*logt-1)==F(1,logt)
rng=Random(20270101)
ps=[2,3,5,7]; extra=[11,13]
tests=0
for _ in range(30):
    k=rng.randrange(1,5); forms=[]
    while len(forms)<k:
        a,b=rng.choice([-7,-5,-3,-2,-1,1,2,3,5,7]),rng.randrange(-25,26)
        if gcd(a,b)==1 and all(a*d!=b*c for c,d in forms): forms.append((a,b))
    roots={p:{x for x in range(p) if any((a*x+b)%p==0 for a,b in forms)} for p in ps}
    for r in range(len(ps)+1):
        for s in combinations(ps,r):
            d=prod(s); rho=prod(len(roots[p]) for p in s)
            for start,J in [(0,d),(-19,431)]:
                observed=sum(all(x%p in roots[p] for p in s) for x in range(start,start+J))
                assert abs(F(observed)-F(J*rho,d))<=rho
                if J==d: assert observed==rho
                tests+=1
    for a,b in forms:
        allps=ps+extra
        d=prod(allps)
        roots2=roots|{p:{x for x in range(p) if (a*x+b)%p==0} for p in extra}
        good=sum(all(x%p not in roots2[p] for p in allps) for x in range(d))
        assert good==prod(p-len(roots2[p]) for p in allps)
        tests+=1
print('CRT exact floor/extra-filter tests',tests)
# Toy finite composite support and nested rounding.
P=10000
def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
Z=[n for n in range(3000,P+1) if gcd(n,30)==1 and not prime(n)]
assert Z and all(not prime(n) and gcd(n,30)==1 for n in Z)
U={n:rng.random() for n in Z}
lo={n for n in Z if U[n]<.2}
hi={n for n in Z if U[n]<.5}
m=(len(lo)+len(hi))//2
A=lo|set(sorted(hi-lo)[:m-len(lo)])
assert lo<=A<=hi and len(A)==m
counttests=0
for _ in range(200):
    forms=[]
    k=rng.randrange(1,5)
    while len(forms)<k:
        a,b=rng.choice([-3,-2,-1,1,2,3]),rng.randrange(-5000,10000)
        if gcd(a,b)==1 and all(a*d!=b*c for c,d in forms): forms.append((a,b))
    start=rng.randrange(-4000,7000); J=rng.randrange(50,401)
    vals=[[a*x+b for a,b in forms] for x in range(start,start+J)]
    def ct(C): return sum(all(n in C for n in vs) for vs in vals)
    assert ct(lo)<=ct(A)<=ct(hi)
    n=rng.choice(Z)
    assert abs(ct(A^{n})-ct(A))<=k
    counttests+=2
print('nested labels lower/middle/upper',len(lo),len(A),len(hi),'tuple tests',counttests)

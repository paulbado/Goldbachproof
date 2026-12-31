#!/usr/bin/env python3
"""Rational envelope certificate; finite arithmetic incidence checks, not prime-distribution tests."""
from fractions import Fraction as F
from collections import Counter
from math import ceil
import random

s=F(597,400); delta=F(1,3000); u=F(9,16); a=s/2; c=s-u
cap=F(20000,1599); tau=F('.8135')
eps=mesh=F(1,10**6)
# H exponent, with alternate classical 12/5 density rows when possible.
rows=[
 (F(5,3)+F('.0001'),F('.9623'),F('.9890')),
 (F(5,3)+F('.001'),F('.9632'),F('.9899')),
 (F('1.67'),F('.9655'),F('.9923')),
 (F('1.675'),F('.9705'),F('.9973')),
 (F('1.6775'),F('.9730'),F('.9999')),
 (F('1.68'),F('.9755'),None)]
M=10**15
def logup(x,n=8):
    assert x>=1
    z=(x-1)/(x+1); w=z; y=F(0)
    for j in range(n): y+=2*w/(2*j+1); w*=z*z
    return y+2*w/((2*n+1)*(1-z*z))
def ceilq(v): return -((-v.numerator*M)//v.denominator)
def upper(l,h,ratio,increasing,panels=4000):
    step=(h-l)/panels; assert step>0
    total=0
    for j in range(panels):
        x=l+j*step; y=x+step
        total+=ceilq(step*logup(ratio(y if increasing else x))/x)
    return F(total,M)
for K,rho,old in rows:
    b=(K-delta)/2
    assert a<tau<b<c<1
    assert 2*tau<F(5,3)-delta
    assert min(rho-K+(F(13,15)-eps)*(tau-mesh),
               2*(u-mesh)-K+(tau-mesh),
               rho-F(5,8)-eps,1-rho)>0
    if old is not None:
        assert min(old-K+(F(5,6)-eps)*(tau-mesh),1-old)>0
    r1=lambda t:t/(s-t); r2=lambda t:(K-delta-t)/(s-t)
    r3=lambda t:(K-delta-t)/u
    low=upper(a,tau,r1,True)
    high=upper(tau,b,r1,True)+upper(b,c,r2,True)+upper(c,F(1),r3,False)
    val=cap*low+high
    assert val<F('.1485')<F('.149'),(K,val)
    print('K,rho,old',K,rho,old,'envelope',float(val),'strictly < .1485')

# For fixed grid cell j, exact y=U_i/d incidence in integer x-neighborhoods:
# |d*x-U_i| <= 4 eta Y. No prime/AP assumption is used in this check.
# Synthetic scales deliberately have R>H; they need not satisfy all asymptotic exponents.
rng=random.Random(19)
for P,R,D0,H,Y in [(2000000,1800000,400,100000,50000),
                  (5000000,1300000,300,70000,35000),
                  (12000000,10000000,700,180000,90000),
                  (1000000,930000,80,10000,5000)]:
    X=R*D0; eta=F(1,16); width=int(4*eta*Y)
    ds=range(ceil(D0*(1-2*eta)),int(D0*(1+2*eta))+1)
    I=range(P//H)
    for j in [0,1,3]:
        inc=Counter(); nei={}
        for d in ds:
            for i in I:
                U=X-i*H+j*Y
                lo=(U-width+d-1)//d; hi=(U+width)//d
                neigh=range(lo,hi+1)
                assert all(R//2<=x<=3*R for x in neigh)
                inc.update(neigh)
                nei[d,i]=neigh
        # For any fixed x, count of d with dx in an interval of length P+8etaY;
        # for each d, at most floor(8etaY/H)+1 label indices.
        bound=(1+2*ceil(F(P+2*width,R)))*(1+(2*width)//H)
        assert max(inc.values())<=bound,(max(inc.values()),bound)
        badset={x for x in inc if rng.randrange(3)==0}
        # Include some deliberately clustered neighborhoods.
        for k in list(nei)[:10]: badset.update(nei[k])
        badpairs=[z for z,ns in nei.items() if len(ns)>0 and all(x in badset for x in ns)]
        assert sum(len(nei[z]) for z in badpairs)<=bound*len(badset)
        print('sweep P,R,H,j, max multiplicity,bound',P,R,H,j,max(inc.values()),bound,
              'old R/Y',R/Y)
print('all exact arithmetic checks passed')

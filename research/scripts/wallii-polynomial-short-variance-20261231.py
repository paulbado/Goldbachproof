#!/usr/bin/env python3
"""Outward rational certificates and finite block-convolution identities.
No finite diagnostic is used to establish any analytic asymptotic."""
from fractions import Fraction as F
from random import Random
s=F(597,400); d=F(1,3000); u=F(9,16); a=s/2;c=s-u
cap=F(20000,1599)
eps=mesh=F(1,10**6); M=10**15
data=[
 (F(5,3)+F('.0001'),F('.993'),F('.80872'),F('.9929'),F('.1471')),
 (F(5,3)+F('.001'),F('.9935'),F('.8092'),F('.9934'),F('.1476')),
 (F('1.67'),F('.995'),F('.8102'),F('.9949'),F('.1477')),
 (F('1.675'),F('.9982'),F('.81236'),F('.9981'),F('.1478')),
 (F('1.6775'),F('.9997'),F('.81356'),F('.9996'),F('.1483'))]
def logup(x,n=8):
    assert x>=1
    z=(x-1)/(x+1); w=z;y=F(0)
    for j in range(n): y+=2*w/(2*j+1);w*=z*z
    return y+2*w/((2*n+1)*(1-z*z))
def ceilq(v): return -((-v.numerator*M)//v.denominator)
def upper(l,h,ratio,increasing,panels=3000):
    step=(h-l)/panels
    assert step>0
    total=0
    for j in range(panels):
        x=l+j*step; y=x+step
        total+=ceilq(step*logup(ratio(y if increasing else x))/x)
    return F(total,M)
for K,rho,tau,theta,target in data:
    b=(K-d)/2
    margins=[rho-K+(F(5,6)-eps)*(tau-mesh),
             2*(u-mesh)-K+(tau-mesh),rho-theta-mesh,
             rho-F(5,8)-eps,1-rho]
    assert min(margins)>0
    assert a<tau<b<c<theta<1 and 2*mesh<d/2
    assert 2*tau<F(5,3)-d
    r1=lambda t:t/(s-t)
    r2=lambda t:(K-d-t)/(s-t)
    r3=lambda t:(K-d-t)/u
    low=upper(a,tau,r1,True)
    middle=upper(tau,b,r1,True)+upper(b,c,r2,True)+upper(c,theta,r3,False)
    top=upper(theta,F(1),r3,False)
    val=cap*(low+top)+middle
    assert val<target<F('.149'),(K,val,target)
    print('K,rho,tau,theta',K,rho,tau,theta,'margins',[str(m) for m in margins],
          'low,middle,top',low,middle,top,'total',float(val),'cert',target)
# Exact truncation, local convolution & Jensen algebra on random arrays.
rng=Random(20261231); checks=0
for H in range(2,31):
    for _ in range(20):
        X=rng.randrange(-100,101); L=rng.randrange(1,10*H+1)
        I=range(X,X+H); B=range(1,L+1)
        f={n:rng.randrange(-8,9) for n in B}
        a={n:rng.randrange(-5,6) for n in range(X-L,X+H)}
        blocks=[range(j,min(j+H,L+1)) for j in range(1,L+1,H)]
        parts=[]
        for V in blocks:
            aa={n:a[n] for n in range(X-(V.stop-1),X+H-V.start)}
            part=[F(sum(f[v]*aa[N-v] for v in V),len(V)) for N in I]
            parts.append((F(len(V),L),part))
        for j,N in enumerate(I):
            direct=F(sum(f[v]*a[N-v] for v in B),L)
            assert direct==sum(w*z[j] for w,z in parts)
            assert direct**2<=sum(w*z[j]**2 for w,z in parts)
            checks+=2
print('exact convolution/Jensen checks',checks)

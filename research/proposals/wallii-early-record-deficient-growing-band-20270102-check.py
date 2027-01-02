"""Exact V-dependent primitive lattice diagnostic only.
The astronomical growing-band theorem threshold is NOT tested here.
"""
from math import gcd,isqrt
P,p,r,V=10007,9973,317,8
classesall=points=0
for d in [1,3,7,11,101,151]:
    U=(2*P*V+d-1)//d; D=isqrt(U); D+= D*D<U
    assert D<p
    bins={}
    for t in range(D+1):
        a=(-r*d*t)%p;k=(a*D)//p
        if k in bins:
            t0,a0=bins[k];u,v=t-t0,a-a0;break
        bins[k]=(t,a)
    assert 1<=u<=D and 0<abs(v)*D<=p
    assert (v+r*d*u)%p==0
    g=gcd(u,abs(v));u//=g;v//=g
    assert gcd(u,abs(v))==1 and (v+r*d*u)%p==0
    cls={}
    for q in range(1,2*P*V//d+1):
        i=(3-r*d*q)%p
        if i<=3: continue
        K=u*i-v*q
        assert K!=0 and K%p==3*u%p and abs(u*v*K)<=P**5
        if K in cls:
            q0,i0,n=cls[K]; assert (q-q0,i-i0)==(u,v); cls[K]=(q,i,n+1)
        else: cls[K]=(q,i,1)
    assert (len(cls)-1-D)*D<=U
    points+=sum(c[-1] for c in cls.values());classesall+=len(cls)
print('V-dependent lattice points',points,'chains',classesall)

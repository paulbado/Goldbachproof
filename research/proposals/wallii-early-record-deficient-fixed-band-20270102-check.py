"""Exact diagnostics of new lattice basis, coset boundary and CRT-root counts.
Moderate values only, not the eventual exclusion or analytic bound (5).
"""
from math import gcd,isqrt
from fractions import Fraction as F
from random import Random
from collections import Counter
rng=Random(7219)
tests=Counter()

def egcd(a,b):
    if b==0:return abs(a),1 if a>0 else -1,0
    g,x,y=egcd(b,a%b)
    return g,y,x-(a//b)*y
def nearest(n,d): # nearest integer to n/d, ties arbitrary
    if d<0:n,d=-n,-d
    return (2*n+d)//(2*d)
def basis(p,s,U):
    D=isqrt(U);D+=D*D<U
    assert D<p
    bins={}
    for t in range(D+1):
        a=(-s*t)%p;k=(a*D)//p
        if k in bins:
            t0,a0=bins[k];u,v=t-t0,a-a0;break
        bins[k]=(t,a)
    assert 1<=u<=D and 0<abs(v)*D<=p
    g=gcd(u,abs(v));u//=g;v//=g
    assert (v+s*u)%p==0 and gcd(u,abs(v))==1
    g,x,y=egcd(u,v); assert g==1 and u*x+v*y==1
    uu,vv=-p*y,p*x
    lam=max(F(u,U),F(abs(v),p))
    if F(u,U)>=F(abs(v),p): k=-nearest(uu,u)
    else:k=-nearest(vv,v)
    uu+=k*u;vv+=k*v
    assert u*vv-v*uu==p and (vv+s*uu)%p==0
    bnorm=max(F(abs(uu),U),F(abs(vv),p))
    assert bnorm <= 1/(U*lam)+lam/2
    return lam,bnorm

for p in [101,503,9973,49999]:
    for U in [p//3,p,3*p+9]:
        for _ in range(12):
            s=rng.randrange(1,p)
            a,b=basis(p,s,U)
            Lam=a+b
            tests['bases']+=1
            for m in [1,3,5,7,15,21,35]:
                if gcd(p,m)!=1 or m*Lam>F(1,4):continue
                C=Counter()
                for q in range(1,U+1):
                    i=(3-s*q)%p or p
                    C[q%m,i%m]+=1
                expected=F(U,m*m);bound=5*U*Lam/m
                for r1 in range(m):
                    for r2 in range(m):
                        assert abs(C[r1,r2]-expected)<=bound
                tests['cosets']+=m*m
                sm=m
                nroot=0
                for r1 in range(m):
                    for r2 in range(m):
                        if r1*r2%m==0:nroot+=1
                prod=1
                for t in [3,5,7]:
                    if m%t==0:prod*=2*t-1
                assert nroot==prod
                actual=sum(c for (r1,r2),c in C.items() if r1*r2%m==0)
                assert abs(actual-F(U*nroot,m*m))<=bound*nroot
                tests['root_counts']+=1
                tests['points']+=U
print(dict(tests))

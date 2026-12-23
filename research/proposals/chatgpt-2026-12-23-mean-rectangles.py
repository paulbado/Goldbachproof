"""Rational endpoint checks and finite two-dimensional pair counts."""
from fractions import Fraction as F
from collections import Counter
from random import Random
from math import ceil
assert __debug__
def log_bound(t):
    w=(t-1)/(t+1)
    assert 0<=w<1
    return 2*sum(w**j/j for j in range(1,14,2))+2*w**15/(15*(1-w*w))
for s in [F(0),F('.1')]:
    m=F('.509')+s/2
    a=(1+m)/2-F('.0001')
    b=2-2*m-s
    e=F('.0002')
    assert a<b<1
    C=a+6*log_bound((2+m-s-a-3*e)/(3*m-3*e))+4*log_bound((2*m-2*e)/(1-s-2*e))
    assert C<(F('1.65666') if s else F('1.65972'))
    print('span increment, upper log cost',s,float(C))
    for t in [a,b,1]:
        z=min((2+m-s-t)/3,(2-s-t)/2)-e
        assert s+t+z<F(5,3) and t>=F('.7544') and t+z<1+m
        assert t+3*z+s<2+m and t+2*z+s<2 and 0<z<t
assert F('1.0002')**10*F('.99')**3<1
assert F('.599')*F('.6')==F('.3594')
rng=Random(9723)
cases=total=0
for Q in [29,51,73,123,299]:
    for _ in range(40):
        U=rng.randint(1,Q//3)
        f=rng.randint(1,Q//U)
        P=rng.randint(max(Q,U*f),Q*Q)
        X=rng.randint(U*Q*f,P*Q)
        J=ceil(F(U*Q,P))*rng.randint(1,4)
        for b in range(U,2*U):
            def key(q):
                return q%b,(J*X//(b*q))%J,min(f-1,f*(2*Q-q)//q)
            cells=Counter(key(q) for q in range(Q+1,2*Q+1))
            count=Q
            for d in range(1,min((Q-1)//b,2*Q//(b*f))+1):
                near=0
                for q in range(Q+1,2*Q+1-b*d):
                    if key(q)==key(q+b*d):
                        den=q*(q+b*d)
                        x=X*d%den
                        assert J*min(x,den-x)<=den
                        near+=1
                A=F(X*d,Q*Q)
                assert near<=(3+A)*(1+8*Q/(J*A))
                count+=2*near
            assert count==sum(v*v for v in cells.values())
            cases+=1
            total+=count
print('rectangle cases and ordered hits',cases,total)
# Verify the top Selberg slice, and the exact unit sum by two routes.
from math import isqrt,gcd
from cmath import exp,pi
def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))
assert F(3,4)+F(12,13)>F(5,3)
checks=0
for D in (50,80,120,170,240,310):
    ps=[p for p in range(3,D+1) if prime(p) and 8*D<=10*p<=9*D]
    for p in ps:
        for q in ps:
            if p>=q: continue
            b=p*q
            assert 2*b>D**2
            ds=[d for d in range(1,D+1,2) if b%d==0]
            assert [(d,e) for d in ds for e in ds if d*e//gcd(d,e)==b]==[(p,q),(q,p)]
            offsets=[0,2,p,q,p+q,2*p]
            shift=F(1,7*b)
            lhs=sum(abs(sum(exp(2j*pi*n*(float(shift)-j/b)) for n in offsets))**2
                    for j in range(b) if gcd(j,b)==1)
            rhs=sum(exp(2j*pi*float(shift)*(n-r))*
                    (p-1 if (n-r)%p==0 else -1)*(q-1 if (n-r)%q==0 else -1)
                    for n in offsets for r in offsets)
            assert abs(lhs-rhs)<1e-7*lhs
            checks+=1
print('top Selberg and unit-sum tests',checks)

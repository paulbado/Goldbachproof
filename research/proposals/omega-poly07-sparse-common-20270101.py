from fractions import Fraction as F
from math import isqrt, gcd
import random
from functools import lru_cache

@lru_cache(None)
def cap(P):
    target=P**4537
    lo,hi=0,P+1
    while hi-lo>1:
        m=(lo+hi)//2
        if m**5000<=target:lo=m
        else:hi=m
    return lo

def primes(n):
    a=[True]*(n+1); a[:2]=[False,False]
    for p in range(2,isqrt(n)+1):
        if a[p]: a[p*p::p]=[False]*(((n-p*p)//p)+1)
    return [p for p in range(2,n+1) if a[p]]

th, gamma, r = F(9074,10000),F(1,10000),F(100001,100000)
a=2*th-1
assert F(3,5)*a==F(48888,100000)
assert (th-F(1,2)+gamma)/r-(th-F(1,2))>F(95,1000000)
assert F(17,10**9)<F(5,1000000)
assert F(9,100000)/2>F(4,100000)
assert F(2304)/(F(9,100)**4*10**27)<F(4,100000)**2
assert F(96)/F(4,100000)**2==6*10**10
assert a*(r-1)/r**2>F(7,10**6)
assert r*r<2
assert F(6*10**10*2)/F(7,10**6)<2*10**16
ends=[]
for k in (F(5,3),F(2)):
    x=3*(1-th)/(3-k); assert 0<x<1
    log_up=sum((-1)**(j+1)*x**j/j for j in range(1,8))
    low=k-th-4*log_up
    assert low>F(224,100000)
    ends.append(float(low))
print('rational threshold, fixed/moving constants, F endpoint lower bounds:',ends)

rng=random.Random(70101)
collisions=ident=grid=0
for Y in (101,257,1009,2003,4001):
    ls=[p for p in primes(Y) if p>2]
    qs=[q for q in ls if q*q*2>Y and q<=cap(Y)]
    for test in range(12):
        ns=sorted(rng.sample(range(1,Y*Y+1),30))
        signs=[rng.choice([-1,1]) for _ in ns]
        counts=[{a:sum(s for n,s in zip(ns,signs) if n%q==a) for a in {n%q for n in ns}} for q in qs]
        for q,c in zip(qs,counts):
            assert sum(v*v for v in c.values())==sum(s*t for n,s in zip(ns,signs) for m,t in zip(ns,signs) if (n-m)%q==0)
            # Primitive Fourier expansion uses c_q(x)=q*1_{q|x}-1.
            N=rng.choice(ns)
            assert sum((q*int((N-l)%q==0)-1) for l in ls)==q*sum((N-l)%q==0 for l in ls)-len(ls)
            ident+=1
        for i,n in enumerate(ns):
            for m in ns[:i]:
                prod=1
                for q in qs:
                    if (n-m)%q==0:prod*=q
                assert (n-m)%prod==0 and prod<=Y*Y
                collisions+=1
    # Grid extension [P_j,Y_j], check exact denominator/label inclusion at
    # several large jumps; this verifies inclusion, not actual asymptotic margin.
    for p0 in (Y//2,Y-5,Y-1):
        big={q for q in ls if q*q>p0 and q<=cap(Y)}
        for P in range(p0,Y+1,max(1,(Y-p0)//8)):
            small={q for q in ls if q*q>P and q<=cap(P)}
            assert small<=big
            for N in (1,Y,Y*Y):
                for q in small:
                    assert sum(l<=P and (N-l)%q==0 for l in ls)<=sum((N-l)%q==0 for l in ls)
            grid+=1
print(f'finite checks: {ident} primitive and signed-residue identities, {collisions} pair collisions, {grid} radius inclusions')

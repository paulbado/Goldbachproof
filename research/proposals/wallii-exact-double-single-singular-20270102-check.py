"""Exact finite checks of cycle18 algebra. No test asserts asymptotic distribution."""
from fractions import Fraction as F
from math import gcd, prod, isqrt
from itertools import combinations

def fac(n):
    r={}
    p=2
    while p*p<=n:
        while n%p==0:r[p]=r.get(p,0)+1;n//=p
        p+=1
    if n>1:r[n]=1
    return r

def phi(n):
    return prod((p-1)*p**(e-1) for p,e in fac(n).items())

def div(n):
    return [d for d in range(1,n+1) if n%d==0]

def a(n,Q):
    f=fac(n)
    return 0 if max(f.values(),default=0)>1 else prod(1 if Q%p==0 else 2 for p in f)

def b(n,Q):
    f=fac(n)
    return 0 if any(e%2 for e in f.values()) else prod(1 if Q%p==0 else e+1 for p,e in f.items())

def tauQ(n,Q):return prod(1 if Q%p==0 else e+1 for p,e in fac(n).items())

def h(n,Q):
    f=fac(n)
    if max(f.values(),default=0)>1:return F(0)
    return prod(F(1,p-1) if Q%p==0 else F(2,p-2) for p in f)

count=0
for Q in [2,6,22,42,60,210,2310]:
    G=T=H=HQ=F(0)
    for n in range(1,151):
        assert sum(a(d,Q)*b(n//d,Q) for d in div(n))>=tauQ(n,Q)
        assert h(n,Q)>=F(a(n,Q),n)
        G+=h(n,Q);T+=F(tauQ(n,Q),n);H+=F(1,n)
        if gcd(n,Q)==1:HQ+=F(1,n)
        assert T<=F(5,2)*G
        assert HQ>=F(phi(Q),Q)*H
        count+=1
print("convolution, h-majorant, finite harmonic comparisons:",count)

# Check precise local weight and multiplicative Euler factors.
mom=0
for k in range(1,7):
    for n in range(1,301):
        def ak(d):
            f=fac(d)
            return 0 if max(f.values(),default=0)>1 else prod(F(p,p-1)**k-1 for p in f)
        assert sum(ak(d) for d in div(n))==F(n,phi(n))**k
        mom+=1
print("totient moments:",mom)
loc=0
for p in [3,5,7,11,13,17,19]:
    for t in [F(1,2),F(2,3),F(1),F(4,3),F(3,2)]:
        for e in range(1,12):
            # finite geometric sums compared with exact infinite products
            assert 1+sum(t/F(phi(p**i)) for i in range(1,e+1)) < 1+t*p/(p-1)**2
            assert 1+sum(t**i/F(phi(p**i)) for i in range(1,e+1)) < 1+(t/(p-1))/(1-t/p)
            assert 1+sum(F(2)**(i-1)/phi(p**i) for i in range(1,e+1)) < 1+F(1,p-1)/(1-F(2,p))
            loc+=3
print("Euler factors:",loc)
# Constants from z=P^(sigma/2) and 2*pi^2<20; proof uses pi^2 rather than float.
assert F(22,7)**2 < 10   # classical pi<22/7; 8*(pi^2/4)<20
assert 4*20*4 == 320
assert 320*2*8 == 5120
print("PASS exact finite algebra (not Lean check, not proof of infinite estimates)")

"""Exact finite checks of switched sieve algebra; no asymptotic verification."""
from fractions import Fraction as F
from math import gcd, lcm, isqrt
from functools import reduce
from operator import mul
from itertools import product

def pf(n):
    r=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            r.append(p)
            while n%p==0:n//=p
    if n>1:r.append(n)
    return r
def sf(n):
    return all(n%(p*p) for p in pf(n))
def prod(vals):
    return reduce(mul, vals, 1)
def mu(n):
    return (-1)**len(pf(n)) if sf(n) else 0
def prime(n):
    return n>1 and all(n%p for p in range(2,isqrt(n)+1))

checks=0
for N,h,D in product(range(20,82,2),range(1,20,2), (3,5,10,17)):
    if gcd(N,h)!=1:continue
    ds=[d for d in range(1,D+1) if sf(d)]
    def rho(p):
        return 1 if N*h%p==0 else 2
    def delta(d):
        return prod(F(rho(p),p) for p in pf(d))
    def g(d):
        return prod(F(rho(p),p-rho(p)) for p in pf(d))
    G=sum(g(d) for d in ds)
    def y(j):
        return mu(j)*g(j)/G
    weights={d:sum(mu(j//d)*y(j) for j in ds if j%d==0)/delta(d) for d in ds}
    assert weights[1]==1
    assert all(abs(w)<=3**len(pf(d)) for d,w in weights.items())
    assert sum(weights[d]*weights[e]*delta(lcm(d,e)) for d in ds for e in ds)==1/G
    # root CRT: avoid counting residues outside the actual combined modulus
    for d in ds:
        assert F(sum(q*(N-h*q)%d==0 and all(q*(N-h*q)%p==0 for p in pf(d)) for q in range(d)),d)==delta(d)
    # Reference local factors and comparison; even N and odd h.
    def g0(d):
        return prod(F(1) if p==2 else F(2,p-2) for p in pf(d))
    G0=sum(g0(d) for d in ds)
    C=prod(F(p-2,p-1) for p in pf(N*h) if p!=2)
    assert G>=C*G0
    checks+=1

# Exact cancellation of every local factor in the h-mean.
for p in [p for p in range(3,250) if prime(p)]:
    c=1-F(1,(p-1)**2)
    a=F(1,p-2)
    assert c*(1+a/p)==1
    assert c*(1+a)*(1-F(1,p))==1
assert 8/(F(2)-F(12,7))**2==98
assert 8/(F(2)-F(5,3))**2==72
print("Exact CRT, quadratic optimization and local-factor comparisons:",checks)
print("Endpoint constants 72, 98; Euler-factor cancellation checked at odd primes <=247.")

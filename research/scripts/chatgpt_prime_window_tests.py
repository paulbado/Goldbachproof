"""Local and finite stress tests for the prime triple window note (PR 139)."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, log, prod
from collections import Counter

if not __debug__:
    raise RuntimeError("assertions required")


def conductor():
    # Source's fully resonant sign example. No actual zero is assumed.
    def chi(n):
        return prod(1 if pow(n,(p-1)//2,p)==1 else -1 for p in (7,11))
    rows = Counter((chi(a),chi(22-a),chi(22-13*a)) for a in range(77)
                   if gcd(a*(22-a)*(22-13*a),77)==1)
    assert sum(rows.values())==40 and rows[-1,-1,-1]==0
    # For equal damping the mean here is exactly 1-b^2.
    for b in (F(0),F(1,3),F(99,100),F(1)):
        g = sum(n*prod(1-b*x for x in t) for t,n in rows.items())/F(40)
        assert g==1-b*b and g>=(1-b)**3
    print("mod 77 damped mean 1-b^2 verified")


def orthogonal():
    # Exact complete CRT test with different shifts and directions.
    W=6
    primes=[5,7,11]
    R=35
    ds=[(prod(c),prod(p-1 for p in c),c) for bits in product((0,1),repeat=3)
        for c in [[p for p,z in zip(primes,bits) if z]] if prod(c)<=R]
    G=sum(F(1,phi) for _,phi,_ in ds)
    period=prod(primes)
    def kernel(n):
        return sum(F(prod(1-p*(n%p==0) for p in c),phi) for _,phi,c in ds)
    v=[kernel(n)**2/G for n in range(period)]
    assert sum(v)==period
    # Independently expand local CRT terms and compare with the full period.
    # Three pairwise nonparallel forms u,v,u+v with three independent constants.
    offsets=[1,7,13]
    from math import lcm
    den=lcm(*(a.denominator for a in v))
    values=[[int(den*v[(W*s+b)%period]) for s in range(period)] for b in offsets]
    assert all(sum(col)==period*den for col in values)
    a,b,c=values
    exact=F(sum(a[i]*b[j]*c[(i+j)%period] for i in range(period) for j in range(period)),
            period**2*den**3)
    total=F(1)
    for p in primes:
        # Here R omits some subsets, so use the local factor only as a bound.
        local=F(0)
        for powers in product(range(3),repeat=3):
            if sum(z>0 for z in powers)<2:
                continue
            num=sum(prod((1-p*((W*t+off)%p==0))**z
                         for t,off,z in zip((i,j,i+j),offsets,powers))
                    for i in range(p) for j in range(p))
            moment=F(num,p**2*(p-1)**sum(powers))
            assert abs(moment)<=F(4*2**3,p**2)
            local+=2**powers.count(1)*abs(moment)
        total*=1+local
    assert abs(exact-1)<=total-1+3*sum(F(1,(p-1)**2) for p in primes)
    print("mixed square complete mean",exact, float(exact))


def finite(X):
    H=int(X/log(X)**3)
    prime=bytearray([1])*(2*X+1)
    prime[:2]=bytes(2)
    for p in range(2,isqrt(2*X)+1):
        if prime[p]:
            prime[p*p::p]=bytes((2*X-p*p)//p+1)
    labels=[p for p in range(H//2+1,H+1) if prime[p]]
    for m in (3,5,7):
        hits=bytearray(X)
        for ell in labels:
            for q in range((X-ell+m-1)//m,(2*X-ell+m-1)//m):
                if not prime[q]:
                    continue
                N=m*q+ell
                r=N-q
                if prime[r]:
                    assert not N%2 and N%m and (m%3!=2 or not N%3)
                    assert ell<q<r and q**18>=2*X
                    hits[N-X]=1
        # Independent check at a subset of heights.
        for N in range(X,2*X,10006):
            assert hits[N-X]==any((N-ell)%m==0 and prime[(N-ell)//m]
                                   and prime[N-(N-ell)//m] for ell in labels)
        cut=X-1
        gap=0
        run=longest=0
        for i,hit in enumerate(hits):
            N=i+X
            if hit:
                gap=max(gap,N-cut-1)
                cut=N
                run=0
            elif not N%2 and N%m and (m%3!=2 or not N%3):
                run+=1
                longest=max(longest,run)
        gap=max(gap,2*X-1-cut)
        print("X,H,m,heights hit,longest empty integer interval,consecutive admissible misses",
              X,H,m,sum(hits),gap,longest)


if __name__=="__main__":
    conductor()
    orthogonal()
    finite(10**6)
    finite(3*10**6)

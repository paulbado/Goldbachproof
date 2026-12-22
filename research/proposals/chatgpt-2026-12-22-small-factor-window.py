"""Exact constants and finite segmented-sieve probes; no asymptotic proof."""
from fractions import Fraction as F
from math import isqrt, log
from random import Random
import numpy as np
from sympy import isprime, integer_nthroot

d = F(1,500)
area = (d*d-(d/4)**2)/4
cap = 576*area
assert cap == F(27,50000)
assert F(1,1000)-cap == F(23,50000) > F(1,2500)
assert F(47,162) < F(291,1000)
mean_lower = F(3,2000)*F(709,1002)
assert mean_lower > F(21,20000)
a0,b0 = F(1,3)-F(1,2000), F(1,3)-F(1,1000)
assert min(a0,b0)>F(1,4)
assert F(2,3)-d <= a0+b0 <= F(2,3)-d/4
assert F(15,100)==F(3,20)
assert F(1,5)-F(3,20)>F(1,25)
assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
assert F(3,4)*F(3,10)/(1+F(1,900))>F(11,50)
print("pair cap",float(cap),"slack",float(F(1,1000)-cap),
      "average lower certificate",float(mean_lower))

rng = Random(22122026)
def primes(P):
    s = np.ones(P+1,dtype=bool)
    s[:2] = False
    for p in range(2,isqrt(P)+1):
        if s[p]: s[p*p::p] = False
    return np.flatnonzero(s)

def exact_cutoffs(P,N):
    # smallest b with b^500 P^501 >= N^500;
    # largest b with b^2000 P^2001 <= N^2000.
    target_lo = N**500
    target_hi = N**2000
    p_lo,p_hi = P**501,P**2001
    def first_false(pred):
        lo,hi=0,N+1
        while hi-lo>1:
            mid=(lo+hi)//2
            if pred(mid): lo=mid
            else: hi=mid
        return hi
    low=first_false(lambda b:b**500*p_lo < target_lo)
    high=first_false(lambda b:b**2000*p_hi <= target_hi)-1
    return low,high

for P in (100003,300007,1000003):
    assert isprime(P)
    ps=primes(P)
    rows=ps[ps>=3]
    small=ps[ps<=isqrt(P)]
    X=int(integer_nthroot(P**5,3)[0])+1
    ntests=12
    counts=[]; witness=[]; composite=[]; squares=[]
    for i in range(ntests):
        N=2*rng.randrange((X+1)//2,X+1)
        n=N-np.arange(P+1,dtype=np.int64)
        R=n.copy()
        for q0 in small:
            q=int(q0); power=q
            while power<N:
                R[N%power::power]//=q
                power*=q
        b=n[rows]//R[rows]
        lo,hi=exact_cutoffs(P,N)
        mask=(b>=lo)&(b<=hi)
        residual=R[rows][mask]
        w=c=s=0
        for r0 in residual:
            r=int(r0)
            assert r>P
            if isprime(r):
                w+=1
                continue
            # R has no prime factors <=sqrt P, and R<P^(1+delta).
            assert r**500 <= P**501
            z=isqrt(r)
            if z*z==r:
                assert z*z>P and isprime(z)
                s+=1
            else:
                q=next((int(p) for p in ps if p>isqrt(P) and r%int(p)==0),0)
                assert q and isprime(r//q) and r//q<=P and q!=r//q
                assert q>isqrt(P) and r//q>isqrt(P)
                c+=1
        assert len(residual)==w+c+s
        counts.append(len(residual)); witness.append(w); composite.append(c); squares.append(s)
    k=log(P)/P
    print(f"P={P} rows={len(rows)} heights={ntests}: "
          f"window mean={np.mean(counts)*k:.8f} "
          f"min={min(counts)*k:.8f} max={max(counts)*k:.8f}; "
          f"witness mean={np.mean(witness)*k:.8f}; "
          f"distinct-pair mean={np.mean(composite)*k:.8f}; "
          f"square rows={sum(squares)}; "
          f"below target={sum(c*k<.001 for c in counts)}/{ntests}")

"""Exact checks of exponents, local factors, floors and incidence accounting."""
from fractions import Fraction as F
from math import gcd,isqrt
from random import Random
assert __debug__
a=F('.999992')
m=F('.999988')
D=F('.008')
eps=F('.00003')
assert 2*a<1+m
assert F('2.5')+F('.1')+2*D-3*a < F('-.38')
assert F('3.01')+F('.1')+4*D+F('.2')-4*a < F('-.65')
assert F('.95')+4*D<a
log2_lo=2*sum(F(1,3**j*j) for j in range(1,17,2))
assert 3*(1-a)/(D*D*log2_lo)<F('.542')
assert max(m/3,1/F('3.01'))<F('.333330')
assert max(m/(3-eps),F('.34')-F('.02')/(3-eps))<F(1,3)-F('.00000005')
def prime(n):
    return n>=2 and all(n%r for r in range(2,isqrt(n)+1))
primes=[s for s in range(2,302) if prime(s)]
tested=0
for d in range(1,110):
    if any(d%(s*s)==0 for s in primes):continue
    expected=1
    for s in primes:
        if d%s==0:expected*=2*s-1
    for N in (0,1,d,2*d+1,210,1056):
        for h in (0,1,11):
            assert sum(x*(N-x*(c-h))%d==0 for x in range(d) for c in range(d))==expected
            tested+=1
rng=Random(99001225)
checks=hits=0
for P in (17,59,107,211,293):
    labels=[l for l in primes if 3<=l<=P]
    for _ in range(120):
        N=2*rng.randint(P,P**3//2)
        for q in labels:
            real={l for l in labels if (N-l)%q==0}
            switched={v for h in range(P//q+1) if (v:=N-q*(N//q-h)) in labels}
            assert real==switched
            hits+=len(real)
            d=rng.randrange(1,100)
            assert (N//q)%d==(N%(q*d))//q
            checks+=1
print("local factors, quotient checks, hits",tested,checks,hits)

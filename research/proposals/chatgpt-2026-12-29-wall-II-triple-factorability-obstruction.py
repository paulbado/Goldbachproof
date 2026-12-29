"""Exact arithmetic checks for the dyadic raw-coefficient obstruction.
No external dependency. Does not test the truth of any AP estimate."""
from fractions import Fraction as F
from math import isqrt, gcd
from random import Random

def log_bounds(x, terms=24):
    assert x >= 1
    y = (x-1)/(x+1)
    s = 2*sum((y**(2*j+1)/F(2*j+1) for j in range(terms)), F(0))
    return s, s + 2*y**(2*terms+1)/((2*terms+1)*(1-y*y))

w = F(379,1500)
H = F(10**6,138159)
def mixed_bounds(t, base):
    bad_lo,bad_hi = log_bounds(3*w/t)
    f, g = 2/(base-w), 2/(t-w)
    return g + bad_lo*(f-g), g + bad_hi*(f-g)

for baseline, lo, hi in [(F(1,2), F(54578,100000), F(54579,100000)),
                          (F(501,1000), F(54518,100000), F(54519,100000))]:
    assert mixed_bounds(lo,baseline)[0] > H
    assert mixed_bounds(hi,baseline)[1] < H
    print("baseline",float(baseline),"root in",float(lo),float(hi))
for t in [F(529,1000),F(54,100),F(545,1000),F(55,100),F(58,100),F(66,107)]:
    b=log_bounds(3*w/t)
    m=mixed_bounds(t,F(1,2))
    print("theta",float(t),"bad mass density in",tuple(map(float,b)),
          "optimistic cap in",tuple(map(float,m)))

def factor(n):
    d=2; out={}
    while d*d<=n:
        while n%d==0:
            out[d]=out.get(d,0)+1; n//=d
        d+=1 if d==2 else 2
    if n>1: out[n]=out.get(n,0)+1
    return out
def divisors(fac):
    vals=[1]
    for p,e in fac.items():
        vals=[a*p**j for a in vals for j in range(e+1)]
    return vals
def isprime(n):
    return n>=2 and len(factor(n))==1 and factor(n).get(n)==1

P=1000000000039
N=2**67
V=1000
assert P**5<=N**3 and N<P**2 and N%2==0
# theta=11/20; integer comparisons avoid float rounding.
def cutoff(v):
    # z=floor(sqrt(P^(11/20)/v)), B=0 for these finite examples
    lo=0; hi=1
    while (hi*hi*v)**20<=P**11: hi*=2
    while hi-lo>1:
        z=(hi+lo)//2
        if (z*z*v)**20<=P**11: lo=z
        else: hi=z
    return lo
def g(p,v):
    return F(0) if N%p==0 else F(1,p-1 if v%p==0 else p-2)
def G(z,v,avoid=1):
    out=F(0)
    for d in range(1,z+1):
        fac=factor(d)
        if gcd(d,avoid)>1 or any(e>1 for e in fac.values()): continue
        prod=F(1)
        for p in fac: prod*=g(p,v)
        out+=prod
    return out

def check(v,p0,p,q):
    z=cutoff(v); k=v*p*q
    assert V<v<=2*V and gcd(v,N)==1 and v%p0==0
    assert p0**60>P**11  # p0>P^(theta/3)
    assert p!=q and z//2<p<=z and z//2<q<=z
    assert all(isprime(t) for t in (p0,p,q))
    assert gcd(p*q,N*v)==1 and p*q>z and k*k>P
    assert k**20<=P**11
    assert [x for x in divisors(factor(k)) if V<x<=2*V]==[v]
    # Enumerate the possible lcm contributors using just divisors of pq.
    lam={1:F(1),p:-(1+g(p,v))*G(z//p,v,p)/G(z,v),
                   q:-(1+g(q,v))*G(z//q,v,q)/G(z,v)}
    from math import lcm
    coeff=sum(a*b for d,a in lam.items() for e,b in lam.items() if lcm(d,e)==p*q)
    assert coeff==2*lam[p]*lam[q]>0
    return z,k,coeff

v,p0,p,q=1055,211,47,53
z,k,c=check(v,p0,p,q)
print("explicit witness: P,V,v,p0,p,q,z,k =",P,V,v,p0,p,q,z,k)
print("positive raw coefficient",c,"~",float(c))

# Search across integer multipliers and pairs for counterexamples to the
# claimed uniqueness under the explicit geometric hypotheses.
rng=Random(20261229)
tests=0
for _ in range(2500):
    p0=rng.choice([t for t in range(159,550) if isprime(t)])
    r=rng.randrange(1,13,2); v=p0*r
    if not V<v<=2*V: continue
    z=cutoff(v)
    ps=[t for t in range(z//2+1,z+1) if isprime(t) and gcd(t,N*v)==1]
    if len(ps)<2: continue
    p,q=rng.sample(ps,2)
    if not (p*q>2*V and p0*min(p,q)>2*V and r*max(p,q)<V and (v*p*q)**2>P): continue
    check(v,p0,p,q); tests+=1
print("exact geometric witnesses tested:",tests)
assert tests>100

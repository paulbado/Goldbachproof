"""Exact finite diagnostics; not a proof of asymptotic prime distribution or BadFamily."""
from fractions import Fraction
from itertools import combinations
from collections import defaultdict
from random import Random
from math import isqrt
from sympy import primerange, integer_nthroot

# Disjoint u-grid; rational lower bound.
grid=[]
for A in range(501,647,5):
    B=min(A+5,647); C=max(680,1295-A); D=min(913,1414-B)
    if C<D:
        grid.append((A,B,C,D))
R=sum((Fraction(B-A,B)*Fraction(D-C,D) for A,B,C,D in grid),Fraction())
assert len(grid)==30 and R>Fraction(337,10000)
assert R-Fraction(180,10**6)>Fraction(335,10000)
print("grid", len(grid), "R", float(R), "exact bound passed")

def floorpow(P,a,b=1000):
    return int(integer_nthroot(P**a,b)[0])
def sector(P):
    primes=list(map(int,primerange(3,P+1)))
    qs=[q for q in primes if floorpow(P,501)<q<=floorpow(P,647)]
    rs=[r for r in primes if floorpow(P,680)<r<=floorpow(P,913)]
    qrlo=floorpow(P,1295); qrhi=floorpow(P,1414)
    # Exact integer grid; a point lies in the unique strip defined by q.
    cut={a:floorpow(P,a) for A,B,C,D in grid for a in (A,B,C,D)}
    byq={}
    for q in qs:
        for A,B,C,D in grid:
            if cut[A]<q<=cut[B]:
                byq[q]=(cut[C],cut[D]); break
    Xlo=floorpow(P,5,3)+1
    Xhi=int(integer_nthroot(8*P**5,3)[0])
    return primes,qs,rs,qrlo,qrhi,byq,Xlo,Xhi

# At small P, the asymptotic positivity threshold is not enforced; verify exact identities.
P=1009
primes,qs,rs,qrlo,qrhi,byq,Xlo,Xhi=sector(P)
products={}
for q in qs:
    if q not in byq: continue
    c,d=byq[q]
    for r in rs:
        if not (c<r<=d and qrlo<q*r<=qrhi): continue
        lo=(Xlo+P+q*r-1)//(q*r)
        hi=(Xhi-P)//(q*r)
        for v in range(lo|1,hi+1,2):
            if not (v>1 and v*v<P): continue
            n=q*r*v
            assert n not in products
            products[n]=(q,r,v)
height=defaultdict(set)
for n in products:
    for i in primes:
        N=n+i
        assert N%2==0 and Xlo<=N<=Xhi
        assert i not in height[N]
        height[N].add(i)
assert sum(map(len,height.values()))==len(products)*len(primes)
print("exact height averaging, P",P,"products",len(products),"prime positions",len(primes),
      "height pairs",len(products)*len(primes),"max",max(map(len,height.values())))

# Test actual genuine prime rectangles on sample heights; no claim these small heights meet L>=10^6.
P=100003
primes,qs,rs,qrlo,qrhi,byq,Xlo,Xhi=sector(P)
prime_set=set(primes); amin=min(rs); vmax=isqrt(P-1)
lookup={}
for q in qs:
    if q not in byq: continue
    for v in range(3,vmax+1,2):
        a=q*v
        assert a not in lookup # exactly one prime factor >sqrt P, with v<sqrt P
        lookup[a]=(q,v)
rng=Random(2027010208)
witness=None; rc=0; nh=80; edge=0
for _ in range(nh):
    N=2*rng.randint((Xlo+1)//2,Xhi//2)
    rows=defaultdict(list); labels=set()
    for r in rs:
        alo=max(1,(N-P+r-1)//r); ahi=(N-3)//r
        for a in range(alo|1,ahi+1,2):
            if a not in lookup: continue
            q,v=lookup[a]; c,d=byq[q]
            if not(c<r<=d and qrlo<q*r<=qrhi): continue
            i=N-a*r
            if i not in prime_set: continue
            assert i not in labels
            labels.add(i); rows[a].append(r)
    edge+=len(labels)
    past=defaultdict(list)
    for a in sorted(rows):
        for r,s in combinations(sorted(rows[a]),2):
            for b in past[(r,s)]:
                xx=[N-i*j for i in (a,b) for j in (r,s)]
                assert len(set(xx))==4 and set(xx)<=prime_set
                md=abs((a-b)*(r-s)); assert md>=4
                assert md*(N-P)<=P*P
                rc+=1
                if witness is None or md>witness[-1]:
                    witness=(N,b,a,r,s,xx,md)
            past[(r,s)].append(a)
print("actual grid rectangles: P",P,"heights",nh,"edges",edge,"rectangles",rc,"max-D witness",witness)
# Finite rank-distance combinatorial test independent of primes.
for kk in range(8,129):
    vals=[2*i+1 for i in range(kk)]
    for a in vals:
        far=[b for b in vals if abs(a-b)>=2*(kk//4)]
        assert 2*len(far)>=kk and all(4*abs(a-b)>=kk for b in far)
print("rank-distance check k=8..128 passed")

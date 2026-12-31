"""Exact integer checks: genuine unbalanced C6 and incidence-space obstruction.
Finite tests, not an asymptotic Goldbach statement.
"""
from math import isqrt,prod,gcd
from fractions import Fraction as F
P=20_000_000; N=1_559_234_502_622
E=[
 (14029,1058507,105,6058807),
 (10301,1058507,143,8175821),
 (10301,1441579,105,15448327),
 (9923,1441579,109,12565169),
 (9923,1277501,123,7484593),
 (14029,1277501,87,15149599)]
def prime(p):
    return p>=2 and (p==2 or p%2 and all(p%d for d in range(3,isqrt(p)+1,2)))
def ge(x,y,z): # log_y(x) >= rational z, exact
    z=F(z); assert z>=0
    return x**z.denominator>=y**z.numerator
def le(x,y,z):
    z=F(z); assert z>=0
    return x**z.denominator<=y**z.numerator
assert N%2==0 and ge(N,P,F(5,3)) and le(N,P,F(42,25))
Q=sorted({a for a,b,v,l in E}); R=sorted({b for a,b,v,l in E})
assert len(Q)==len(R)==3 and len({l for a,b,v,l in E})==6
assert all(2**13<=q<2**14 for q in Q)
assert all(2**20<=r<2**21 for r in R)
for q,r,v,l in E:
    assert all(map(prime,(q,r,l))) and 3<=l<=P
    assert q*q>P and q<r and q*r>P and q*r*v==N-l
    # Dhi: 1.346<=s<=1.414; t>=2s-1.99 iff P^1.99>=q^2*r
    assert ge(q*r,P,F("1.346")) and le(q*r,P,F("1.414"))
    assert (q*q*r)**100 <= P**199
    assert q*r*isqrt(P) > N # unique high-pair for each listed position
    # t<s-.5 iff q>sqrt(P), tested above
M=min(q*r for q,r,v,l in E)
assert M==10_903_680_607 and 2*N*P < M*M
present={(q,r) for q,r,v,l in E}
for q in Q:
    for r in R:
        if (q,r) not in present:
            assert N%(q*r)>P
for k in range(6):
    a,b=E[k],E[(k+1)%6]
    assert (a[0]==b[0])^(a[1]==b[1])
A=prod(E[i][2] for i in (0,2,4)); B=prod(E[i][2] for i in (1,3,5))
assert (A,B,A-B,gcd(A,B))==(1_356_075,1_356_069,6,3)
D=prod(Q)*prod(R)
assert D*(A-B)==prod(N-E[i][3] for i in (0,2,4))-prod(N-E[i][3] for i in (1,3,5))
assert F(2*N*P,M*M)<F(525,1000)
# Radius-7 marked BFS theorem exponent margins for D.
Kmax=F(42,25);smin=F(79,50)
assert 1-Kmax+6*(Kmax-smin)==-F(2,25)
assert 1-Kmax+7*(Kmax-smin)==F(1,50)
assert F(3,100)-F(1,50)==F(1,100)
assert F(7,10)*F(1,250)==F(7,2500)
assert 1-F(1,75)+F(7,2500)+F(9,1000)<1
# Abstract blow-up: M^2 edge-disjoint C6s packed in six K_{M,M} blocks.
# For complete bipartite blocks with constant gain, all C4s balance because
# the projection to a base C6 is a closed walk of length 4 (backtracking).
# GF(2) rank of C4 incidence = cycle rank - 1, verify for M=1..5.
from itertools import combinations
for m in range(1,6):
    left=[(k,i) for k in (0,2,4) for i in range(m)]
    right=[(k,i) for k in (1,3,5) for i in range(m)]
    edges=[(l,r) for l in left for r in right if (l[0]-r[0])%6 in (1,5)]
    ix={e:i for i,e in enumerate(edges)}
    basis={}
    for ls in combinations(left,2):
        common=[r for r in right if all((l,r) in ix for l in ls)]
        for rs in combinations(common,2):
            v=sum(1<<ix[l,r] for l in ls for r in rs)
            while v:
                b=v.bit_length()-1
                if b in basis:v^=basis[b]
                else:basis[b]=v;break
    assert len(basis)==len(edges)-len(left)-len(right) # beta-1
    packed=set()
    for i in range(m):
        for j in range(m):
            cycle={((k,i),(r,j)) for k in (0,2,4) for r in (1,3,5) if (k-r)%6 in (1,5)}
            assert cycle.isdisjoint(packed)
            packed|=cycle
    assert len(packed)==len(edges)==6*m*m
print("Genuine induced C6: A-B=6, gcd=3, uniform C4 bound <.525; all integer primality, dyad, strip and missing-chord checks PASS")
print("Marked radius-7 exponent margins PASS; abstract blow-up GF2 rank and exact edge-disjoint packing m=1..5 PASS")

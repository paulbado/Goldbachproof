#!/usr/bin/env python3
"""Exact constant and finite graph checks for cofactor-cycle compression."""
from collections import deque
from fractions import Fraction as F
from itertools import product
from math import prod, isqrt
from random import Random

K0,K1=F(5,3),F(42,25)
s0,s1=F(79,50),F(41,25)
t0,t1=F(21,25),F(19,20)
u1=s1-t0
h=6
# All 4-, 6-, ..., 12-cycles: integer difference <= j P^saving.
for j,K in product(range(2,h+1),(K0,K1)):
    assert 1-K+j*(K-s0)<=-F(2,25)
assert 6**25 < (6**13)**2
assert F(1,2)<s0-t1 and u1<t0
assert s0+F(1,2)>K1 and K0-s1>F(1,50)
assert K1-s0==F(1,10)
# Bipartite Moore-type exponent; constants in the note.
expo=s1/2+u1/h
assert expo==F(143,150) and expo>t1 and expo<1
assert 2**7 < 3**6 # 2*2^(1/6)<3
# PD count-mass lower bound, given D. log2 between 2/3 and .7.
lower_D=(s1-s0)*(t1-t0)*3/u1
assert lower_D==F(99,4000)>F(1,50)
Llo,Lhi=F(2,3),F(7,10)
p0lo=1-Lhi
p1lo=Llo-Lhi**2/2
assert p0lo*p1lo>F(1,8)
assert 1-p1lo<Lhi
assert Lhi+Lhi**2==F(119,100)
print("cycle exponent <= -2/25; span exponent",expo,"PD D mass >=",lower_D,
      "variance >=",p0lo*p1lo,"forced |cov| >= 1/88")

def short_path(adj, a,b,limit=11):
    q=deque([(a,[a])]); seen={a}
    while q:
        v,path=q.popleft()
        if v==b:return path
        if len(path)-1==limit:continue
        for w in sorted(adj[v]):
            if w not in seen:
                seen.add(w);q.append((w,path+[w]))
    return None

def edge(a,b):
    return (a[1],b[1]) if a[0]=='L' else (b[1],a[1])

def spanner(es,l,r):
    adj={('L',i):set() for i in range(l)}
    adj.update({('R',i):set() for i in range(r)})
    kept=set();paths={}
    for e in sorted(es):
        a,b=('L',e[0]),('R',e[1])
        p=short_path(adj,a,b)
        if p is None:
            adj[a].add(b);adj[b].add(a);kept.add(e)
        else:
            pp=[edge(x,y) for x,y in zip(p,p[1:])]
            assert len(pp)%2 and len(pp)<=11
            assert set(pp)<=kept
            paths[e]=pp
    assert len(kept)+len(paths)==len(es)
    # Remove any edge and verify no other path of <= 11 edges.
    for i,j in kept:
        a,b=('L',i),('R',j)
        adj[a].remove(b);adj[b].remove(a)
        assert short_path(adj,a,b) is None
        adj[a].add(b);adj[b].add(a)
    return kept,paths

def reconstruct(labels,p):
    return F(prod(labels[e] for e in p[::2]),prod(labels[e] for e in p[1::2]))

rng=Random(12122026); count=0;removed=0
# Long single 12-cycle and random dense bipartite graphs.
cases=[(6,6,{(i,i) for i in range(6)}|{(i,(i+1)%6) for i in range(6)})]
for _ in range(200):
    l,r=rng.randrange(3,19),rng.randrange(3,23)
    es={(i,j) for i,j in product(range(l),range(r)) if rng.randrange(5)<3}
    cases.append((l,r,es))
for l,r,es in cases:
    k,paths=spanner(es,l,r)
    a=[rng.randrange(1,10) for _ in range(l)]
    b=[rng.randrange(1,10) for _ in range(r)]
    labels={(i,j):a[i]*b[j] for i,j in es}
    for e,p in paths.items():
        assert reconstruct(labels,p)==labels[e]
        # Change omitted label by factor 2 or a mark exponent +1: detection exact.
        assert reconstruct(labels,p)!=2*labels[e]
    count+=1;removed+=len(paths)
print("verified",count,"finite spanners and",removed,"exact multiplicative path reconstructions")

# Search a finite genuine prime-position 4-cycle in D. This is an identity
# diagnostic only; the uniform bound's explicit threshold is higher.
try:
    import sympy as sp
except ImportError:
    print("sympy unavailable; genuine cycle check skipped")
else:
    P=1000003
    found=None
    for q in sp.primerange(28000,30000):
        if not sp.isprime(q+2): continue
        for r in sp.primerange(120000,125000):
            if not sp.isprime(r+2):continue
            a=[q,q+2]; b=[r,r+2]; v=3
            n=[x*y*v for x,y in product(a,b)]
            Nlo=max(n)+3; Nhi=min(n)+P
            if Nlo%2:Nlo+=1
            if Nhi<Nlo:continue
            for N in range(Nlo,min(Nhi,Nlo+20000)+1,2):
                if N**3<P**5 or N**25>P**42:continue
                ell=[N-z for z in n]
                if not all(sp.isprime(e) and 3<=e<=P for e in ell):continue
                if not all(P**79 <= (x*y)**50 and (x*y)**25<=P**41 for x,y in product(a,b)):continue
                if not all(P**21<=y**25 and y**20<=P**19 for y in b):continue
                assert prod(n[::3])==n[1]*n[2]
                assert all((N-e)%(x*y)==0 for e,(x,y) in zip(ell,product(a,b)))
                found=(P,N,a,b,ell)
                break
            if found:break
        if found:break
    assert found is not None
    print("genuine 4-cycle in D:",found)

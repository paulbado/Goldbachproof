from fractions import Fraction as F
from itertools import combinations
from math import gcd
import random

u=F(3,50)
upper=sum(u**k/k for k in range(1,17))+u**17/(17*(1-u))
assert F(287,1000)-2*upper>F(162,1000)
assert 5*(1-F(33,40))>F(33,40)
assert F(3,2)*F(13,20)<1
assert F(42,25)-1-(1+2*F(3,100)) == -F(38,100)

rng=random.Random(17)
systems=0
packed=0
for n in range(4,26):
    for _ in range(8):
        # Proper edge coloring of complete graph: color u+v mod n; sample edges.
        edges={e:(sum(e)%n) for e in combinations(range(n),2) if rng.random()<.65}
        initial=len(edges)
        while True:
            paths={}
            found=None
            for a,b in combinations(range(n),2):
                for c in range(n):
                    if c in (a,b): continue
                    e,f=tuple(sorted((a,c))),tuple(sorted((b,c)))
                    if e not in edges or f not in edges: continue
                    colors={edges[e],edges[f]}
                    for g,h,prev in paths.get((a,b),[]):
                        if not colors&prev:
                            found=(e,f,g,h)
                            break
                    if found: break
                    paths.setdefault((a,b),[]).append((e,f,colors))
                if found: break
            if not found: break
            assert len(set(found))==len({edges[e] for e in found})==4
            for e in found: del edges[e]
            packed+=4
        assert all(len(v)<=3 for v in paths.values())
        E=len(edges)
        assert 4*E*E<=2*E*n+3*n*n*(n-1)
        assert E<=n or 2*E*E<=3*n**3
        assert (initial-E)%4==0
        systems+=1
print("exact rational and synthetic proper-color tests:",systems,"graphs;",packed,"packed edges")

# Genuine reflected labels: verify pair uniqueness and proper coloring.
def primes(n):
    a=bytearray(b'\1')*(n+1);a[0:2]=b'\0\0'
    for p in range(2,int(n**.5)+1):
        if a[p]:a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if a[i]]
count=0
for P in (10007,50021,100003,1000003):
    pp=primes(P)
    pset=set(pp)
    qq=[p for p in pp if p*p>P and p<=P**.65]
    for shift in range(0,20,2):
        N=2*(int(P**1.68)//2)-shift
        pairs=set()
        triples=set()
        for q,r in combinations(qq,2):
            i=N%(q*r)
            if i not in pset or i==2:continue
            n=N-i
            w=n//(q*r)
            h=[s for s in qq if w%s==0]
            if len(h)!=1:continue
            s=h[0]
            if s<=r:continue
            v=w//s
            if v<=P**.03:continue
            assert n==q*r*s*v
            assert max(q,r,s)<=P**.65
            assert all(v%p!=0 for p in qq)
            for ab in combinations((q,r,s),2):
                assert ab not in pairs
                pairs.add(ab)
            triples.add(i)
        count+=len(triples)
assert count>0
print("actual triple high rows checked:",count,"(finite diagnostic, not BF)")

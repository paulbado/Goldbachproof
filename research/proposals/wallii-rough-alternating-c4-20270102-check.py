from fractions import Fraction as F
from itertools import combinations
from random import Random
from collections import defaultdict

h=F(2,3);beta=F(41,20000);rho=F(1,50)
assert rho>2*beta
assert max(1-beta,rho+F(1,2),1+rho-beta-h/2)<1
assert F(12,10000)/4>F(29,100000)
def pack(edges):
    # edges dict (q,d) -> distinct label list; remove one label per edge
    allids=[i for L in edges.values() for i in L]
    assert len(allids)==len(set(allids))
    G={k:list(v) for k,v in edges.items() if v}
    cycles=[]
    while True:
        byq=defaultdict(list); pairs={}; found=None
        for q,d in sorted(G): byq[q].append(d)
        for q,ds in byq.items():
            for d,e in combinations(sorted(ds),2):
                if (d,e) in pairs:
                    found=pairs[d,e],q,d,e
                    break
                pairs[d,e]=q
            if found:break
        if not found:break
        q,r,d,e=found
        C=[]
        for k in [(q,d),(q,e),(r,e),(r,d)]:
            C.append(G[k].pop())
            if not G[k]:del G[k]
        assert len(set(C))==4
        cycles.append(tuple(C))
    remain=[i for L in G.values() for i in L]
    got=[i for C in cycles for i in C]+remain
    assert sorted(got)==sorted(allids)
    Q=len({q for q,d in G});D=len({d for q,d in G}); z=len(G)
    assert Q==0 or z*z-Q*z<=Q*D*(D-1)
    return len(cycles),len(remain)
rng=Random(1527)
ncycles=nrows=0
for _ in range(150):
    nq=rng.randrange(2,20);nd=rng.randrange(2,12)
    G={};idx=0
    for q in range(nq):
        for d in range(nd):
            k=rng.randrange(5)
            if k:G[q,d]=list(range(idx,idx+k));idx+=k
    cycles,left=pack(G)
    assert idx==4*cycles+left
    ncycles+=cycles;nrows+=idx
print('exponent max',float(max(1-beta,rho+F(1,2),1+rho-beta-h/2)))
print('150 exact finite weighted-support tests',nrows,'row incidences',ncycles,'cycles')
from math import isqrt
def primes(n):
    a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]
ps=primes(100000)
systems=actual_cycles=actual_rows=0
for P in (503,1009,2003):
    for off in range(0,90,2):
        N=2*(int(P**(5/3))//2)+off
        G=defaultdict(list)
        for i in ps[1:]:
            if i>P:break
            v=N-i; low=[];high=[]
            for p in ps:
                if p*p>v:break
                while v%p==0:
                    (high if p*p>P else low).append(p); v//=p
            if v>1:(high if v*v>P else low).append(v)
            # relaxed finite cutoffs only, not hypothetical BF
            q=max(high,default=0); d=1
            if q<=isqrt(P) or q>P:continue
            for p in sorted(low,reverse=True):
                d*=p
                if d>2:break
            if not 3<=d<=50:continue
            assert (N-i)%(q*d)==0
            G[q,d].append(i)
        for (q,d),L in G.items():
            assert all((j-i)%(2*q*d)==0 for i,j in zip(L,L[1:]))
            assert len(L)<=1+F(P,2*q*d)
        c,l=pack(G);total=sum(map(len,G.values()))
        assert 4*c+l==total
        actual_cycles+=c;actual_rows+=total;systems+=1
print('actual finite relaxed diagnostics',systems,'systems',actual_rows,'incidences',actual_cycles,'cycles')

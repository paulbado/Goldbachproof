#!/usr/bin/env python3
"""Exact finite checks of container counts and weighted overlap proof nuclei.
Finite diagnostics only: no asymptotic assertion inferred.
"""
from math import isqrt, gcd
from itertools import combinations
from collections import defaultdict, Counter
from functools import reduce
from random import Random

def primes(n):
    z=bytearray(b'\1')*(n+1); z[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if z[p]: z[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(3,n+1,2) if z[i]]

def ipow_floor(P,e,d):
    lo,hi=0,P*P+1
    b=P**e
    while lo+1<hi:
        m=(lo+hi)//2
        if m**d<=b: lo=m
        else: hi=m
    return lo

def ipow_ceil(P,e,d):
    x=ipow_floor(P,e,d)
    return x+(x**d<P**e)

R=Random(2027010207)
totalstars=0; edges=0; pairs=0; weighted=0; nonprop=0; prop=0
# Actual cap-26 graph, all comparisons exact; one pass per (q,r) for each N.
for P in (503,1009,2003,5003,10007,20011,50021,100003):
    I=primes(P); Is=set(I)
    ql,qh=ipow_ceil(P,501,1000),ipow_floor(P,647,1000); Q=[q for q in I if ql<=q<=qh]
    rl,rh=ipow_ceil(P,648,1000),ipow_floor(P,913,1000); Rr=[r for r in I if rl<=r<=rh]
    lo=ipow_ceil(P,1295,1000); hi=ipow_floor(P,1414,1000)
    qr=[(q,r,q*r) for q in Q for r in Rr if lo<=q*r<=hi]
    a=ipow_ceil(P,5,3); b=ipow_floor(P,168,100)
    for rep in range(12):
        N=2*R.randrange((a+1)//2,b//2+1)
        G=defaultdict(dict); owner={}; qdeg=Counter()
        for q,r,d in qr:
            ell=N%d
            if ell not in Is: continue
            v=(N-ell)//d
            assert ell not in owner
            owner[ell]=(q,r); G[r][q]=(ell,v); qdeg[q]+=1; edges+=1
        for q,c in qdeg.items():
            assert 2*q*(c-1)<=P-3
        for r,star in G.items():
            totalstars+=1
            vs=[v for ell,v in star.values()]
            assert len(vs)==len(set(vs))
            assert 2*r*(len(vs)-1)<=P-3
            # Check each genuine star lies in one height-specific common interval.
            As=[q*v for q,(ell,v) in star.items()]
            if As:
                assert r*(max(As)-min(As))<=P-3
                assert len(As)==len(set(As))
                g=reduce(gcd,vs)
                assert all(v%2==1 for v in vs)
                assert 2*r*g*(len(vs)-1)<=P-3
        # Index overlaps by q instead of testing every pair of r's.
        byq=defaultdict(list)
        for r,star in G.items():
            for q in star: byq[q].append(r)
        common=defaultdict(set)
        for q,rs in byq.items():
            for r,rp in combinations(sorted(rs),2): common[r,rp].add(q)
        for (r,rp),SS in common.items():
            pairs+=1
            q0=max(SS,key=lambda q:G[r][q][1]); v0=G[r][q0][1]; z0=G[rp][q0][1]
            d=max(abs(v0*G[rp][q][1]-z0*G[r][q][1]) for q in SS)
            if d:
                h=gcd(v0,z0)
                assert h<=d and len(SS)<=h+2*d
            else:
                g=reduce(gcd,(G[r][q][1] for q in SS))
                h=reduce(gcd,(G[rp][q][1] for q in SS))
                assert r*g!=rp*h and abs(r*g-rp*h)>=2
                assert 4*(N-P)*(len(SS)-1)<=(P-3)**2
            for t in combinations(SS,3):
                weighted+=6
                q0=max(t,key=lambda q:G[r][q][1]); v0=G[r][q0][1]; z0=G[rp][q0][1]
                D=max(abs(v0*G[rp][q][1]-z0*G[r][q][1]) for q in t)
                if D:
                    nonprop+=6
                    assert 3<=3*D
                else:
                    prop+=6
                    g=reduce(gcd,(G[r][q][1] for q in t))
                    assert r*P*g>=2*(N-P)
                    # In this fixed primitive direction, every alternative r'
                    # lies in a short interval in the odd multiplier.
                    aa=[q*G[r][q][1]//g for q in t]
                    assert max(aa)<= (P-3)//2
print('actual cap26 heights=96 stars=',totalstars,'edges=',edges,'overlapping-column pairs=',pairs,'ordered repeated triples=',weighted,'nonprop=',nonprop,'prop=',prop)

# Container injection for exact rho=t²/(t²-1), P=t³ and W=floor(P^.385).
# Start anchors only at products actually generated (equivalent to min qz).
containers=tests=0
for t in (10,20,30,50,80):
    P=t**3; W=ipow_floor(P,385,1000); X=ipow_ceil(P,641,1000)
    qs=[q for q in primes(2*X) if X<=q<=2*X]
    assert X>W
    vals=sorted((q*z,q) for q in qs for z in range(1,W+1))
    assert len(vals)==len({v for v,q in vals})
    start=end=0
    for start,(a,q) in enumerate(vals):
        end=max(start,end)
        while end<len(vals) and vals[end][0]*(t*t-1)<=a*t*t: end+=1
        S={q for v,q in vals[start:end]}
        assert len(S)<=1+a//(t*t-1)
        assert len(S)*(t*t-1)<=2*X*W+t*t-1
        containers+=1
        if len(S)>2 and R.randrange(5)==0:
            B=R.sample(sorted(S),min(len(S),5))
            assert set(B)<=S
            tests+=1
print('container anchors=',containers,'sample compatible subsets=',tests)

# Exact arithmetic for many-column proportional rectangle. Build common
# primitive inner odd integers and distinct outer odd integers, both >0.
# No primality needed for spacing/product identity. Check over random cases.
rectangle=0
for _ in range(1000):
    aa=sorted(R.sample(range(1,200,2),R.randint(2,8)))
    bb=sorted(R.sample(range(1,200,2),R.randint(2,8)))
    products=[a*b for a in aa for b in bb]; N=max(products)+3
    if N%2: N+=1
    # N even and all products odd, so N-product odd
    P=N-min(products)
    assert 4*(len(aa)-1)*(len(bb)-1)*(N-P)<=(P-3)**2
    rectangle+=1
print('synthetic odd rectangle checks=',rectangle)

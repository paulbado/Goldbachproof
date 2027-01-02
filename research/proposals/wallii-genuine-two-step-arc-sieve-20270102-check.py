from math import isqrt, gcd, log
from fractions import Fraction
from random import Random
from collections import Counter
rng=Random(2027010206)

def primes(n):
    a=bytearray(b'\x01')*(n+1)
    a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]: a[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]
ps=primes(20011)

def factors(n):
    D=[]
    for p in ps:
        if p*p>n: break
        if n%p==0:
            D.append(p)
            while n%p==0: n//=p
    if n>1: D.append(n)
    return D

def F(n):
    x=Fraction(1)
    for p in factors(n):
        if p>2: x*=Fraction(p-1,p-2)
    return x

# Exact local factor calculation and mean identity for cofactor averaging.
local=0
for p in primes(101)[1:]:
    for N0 in range(p):
        av=Fraction(0)
        for a in range(p):
            nu=sum(s*(N0-a*s)%p==0 for s in range(p))
            if N0==a==0:
                assert nu==p
                continue
            assert nu in (1,2)
            W=Fraction(p-nu,p-2)
            target=Fraction(p-1,p-2) if N0==0 or a==0 else Fraction(1)
            assert W==target
            av+=W
            local+=1
        assert av/p==1+Fraction(1,p*(p-2))

height_count=arcs=paths=rectangles=0
for P in (101,503,1009,2003,5003,10007,20011):
    I=[i for i in ps if 2<i<=P]
    for _ in range(12):
        lo=int(P**(5/3))+2
        hi=int(P**1.80)
        if lo>=hi: continue
        N=2*rng.randrange((lo+1)//2,hi//2+1)
        assert N>=4*P
        G={i:[q for q in factors(N-i) if q*q>P and q<=P] for i in I}
        C=Counter(q for i in I for q in G[i])
        height_count+=1
        B=Counter()
        for q in I:
            for s in G[q]:
                if q*q<=P: continue
                arcs+=1
                paths+=C[q]
                Q=2**(q.bit_length()-1)
                S=2**(s.bit_length()-1)
                a=(N-q)//s
                assert N-q==a*s
                assert N<=4*S*a and S*a<=N
                assert N-2*Q<a*s<=N-Q
                if q and N%q:
                    assert gcd(a,N)==1
                B[(Q,S)]+=C[q]
        for (Q,S),total in B.items():
            # integer spacing bound for every sink subset in dyadic rectangle
            vals=[s for s in I if S<=s<2*S]
            chosen=set(v for v in vals if rng.randrange(3)==0)
            for s in chosen:
                pre=[q for q in I if Q<=q<2*Q and q*q>P and s in G[q]]
                assert len(pre)<=1+(Q-1)//s
            total_selected=sum(C[q] for q in I if Q<=q<2*Q and q*q>P for s in G[q] if s in chosen)
            maxc=max((C[q] for q in I if Q<=q<2*Q and q*q>P),default=0)
            assert total_selected<=maxc*len(chosen)*(1+(Q-1)//S)
            rectangles+=1

print(f"local residue cases={local}; heights={height_count}; actual arcs={arcs}; paths={paths}; random sink-subset rectangles={rectangles}")

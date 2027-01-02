#!/usr/bin/env python3
"""Finite diagnostics only."""
from random import Random
from itertools import combinations
from math import isqrt
rng=Random(2027010211)

def peel(S,O,B,order=None):
    C=set(S); retired=set()
    for _ in range(len(O)+1):
        for t in list(O) if order is None else order:
            a=C & O[t]
            if 0<len(a)<=B[t]:
                assert t not in retired
                retired.add(t); C-=a
                break
        else:
            assert len(S)-len(C)<=sum(B.values())
            assert all(not(C&v) or len(C&v)>B[t] for t,v in O.items())
            return C
    raise AssertionError("too many iterations")

for _ in range(1000):
    S=set(range(rng.randrange(10)))
    O={t:{i for i in S if rng.randrange(3)==0} for t in range(rng.randrange(9))}
    B={t:rng.randrange(5) for t in O}
    C=peel(S,O,B)
    assert C==peel(S,O,B,list(reversed(O)))
    for h in range(len(S)+1):
        for s in combinations(S,h):
            D=set(s)
            if all(not(D&v) or len(D&v)>B[t] for t,v in O.items()):
                assert D<=C

def primes(n):
    p=bytearray(b"\x01")*(n+1); p[:2]=b"\x00\x00"
    for d in range(2,isqrt(n)+1):
        if p[d]:p[d*d:n+1:d]=b"\x00"*(((n-d*d)//d)+1)
    return [i for i in range(n+1) if p[i]]
real=inc=pair=0
for P in [101,211,503,1009,2003,4001,10007]:
    I=set(primes(P))-{2}
    lo=int(P**(5/3))+2; hi=int(P**1.68)-2
    if hi<=lo: continue
    powers=set()
    for q in primes(P):
        t=q
        while t<=P:
            powers.add(t); t*=q
    for _ in range(20):
        N=rng.randrange(lo//2,hi//2)*2
        O={t:{i for i in I if (N-i)%t==0} for t in powers}
        B={t:max(1,P//(t*50)) for t in powers}
        C=peel(I,O,B)
        byrow={i:[q for q in I if q*q*2>P and (N-i)%q==0] for i in C}
        for i in C:
            for t in powers:
                if i in O[t]:
                    inc+=1; assert len(O[t]&C)-1>=B[t]
            for q,r in combinations(byrow[i],2):
                Q=(O[q]&C)-{i}; Z=(O[r]&C)-{i}
                assert Q.isdisjoint(Z); pair+=len(Q)*len(Z)
        real+=1
print(f"random exact maximal cores: 1000; actual prime-label heights: {real}; internal incidences: {inc}; internal ordered pairs: {pair}")

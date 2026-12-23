"""Rational margins, exhaustive graph checks and an exact arithmetic search."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial, gcd, isqrt
from random import Random

def margins():
    a,b,K=F(6671,10000),F(99998,100000),F(1667,1000)
    x=F(1,2)/(1-a)
    z=(x-1)/(x+1)
    log_upper=sum(2*z**j/j for j in range(1,50,2))+2*z**51/(51*(1-z*z))
    low=F(1,2)+2*log_upper
    high=8*(1/(1+b-K)-1/(2-K))
    assert low<F(13136,10000) and high<F(145,100000)
    gap=F(5,3)-F(13136,10000)-F(145,100000)-K/1000-F(104,100)*(b-a)
    assert gap>F(37,10000)>2*F(18,10000)
    assert 1+a-K-F(1,100000)>F(8,100000)
    assert (2-K-F(1,100000))/2>F(166,1000)
    assert F(166,1000)-F(16,100)>F(5,1000)
    assert F(104,100)-F(1,1000)>F(1038,1000)>F(1035,1000)>F(103,100)
    print('exact log budget lower margin',gap,float(gap))

def graphs():
    # Count ordered distinct stars, verify convexity at the exact mean
    # after peeling. Threshold common degree 2, anchored support 1.
    for mask in range(1<<12):
        n,m=3,4
        adj=[set(i for i in range(n) if mask>>(j*n+i)&1) for j in range(m)]
        dead=[set() for _ in range(m)]
        while True:
            erase=None
            for j,S in enumerate(adj):
                for i in S:
                    if not any(sum(i in B and l in B for B in adj)>=2 for l in S-{i}):
                        erase=(j,i)
                        break
                if erase: break
            if not erase: break
            j,i=erase
            adj[j].remove(i)
            dead[j].add(i)
        assert not any(len(U&V)>=2 for U,V in combinations(dead,2))
        for G in (adj,dead):
            avg=F(sum(map(len,G)),m)
            for k in (2,3):
                stars=sum(factorial(len(S))//factorial(len(S)-k) for S in G if len(S)>=k)
                assert stars>=m*max(avg-k+1,0)**k
                assert stars==factorial(k)*sum(sum(set(C)<=S for S in G)
                            for C in combinations(range(n),k))
    print('4096 graphs checked')

def arithmetic():
    L=20000
    prime=bytearray([1])*(L+1)
    prime[0:2]=bytes(2)
    for p in range(2,isqrt(L)+1):
        if prime[p]:prime[p*p::p]=bytes((L-p*p)//p+1)
    rng=Random(676)
    count=0
    for _ in range(500):
        P=rng.randrange(5000,L)
        N=2*rng.randrange(2*P,20*P)
        Q=rng.randrange(20,100)
        qs=[p for p in range(Q,Q+25) if prime[p] and N%p]
        ms=[m for m in range((N-P)//(Q+25),N//Q+1)
            if gcd(m,N)==1 and not any(m%p==0 for p in qs)]
        adj={q:{m for m in ms if 3<=N-q*m<=P and prime[N-q*m]} for q in qs}
        assert len({N-q*m for q in qs for m in adj[q]})==sum(map(len,adj.values()))
        for q,r in combinations(qs,2):
            for m,n in combinations(sorted(adj[q]&adj[r])[:8],2):
                assert (N-q*m)*(N-r*n)-(N-q*n)*(N-r*m)==N*(q-r)*(n-m)
                count+=1
    assert count>100
    print('distinct-label and determinant tests',count)
if __name__=='__main__':
    assert __debug__
    margins()
    graphs()
    arithmetic()

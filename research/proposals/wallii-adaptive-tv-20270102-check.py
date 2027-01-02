from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod
from random import Random
from collections import Counter
def primes(n):
    a=bytearray(b'\x01')*(n+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]: a[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(3,n+1,2) if a[p]]
rng=Random(45671); cases=mods=collisions=0
for P in (101,257,503,1009,2003):
    I=primes(P);m=len(I); pp=[q for q in I if q**100>=P**23 and q**100<=P**77]
    tq={q:F(max(i for i in range(65) if P**i<=q**64),64) for q in pp}
    D={}
    for k in range(1,4):
        for qs in combinations(pp,k):
            d=prod(qs)
            if d**100<=P**77: D[d]=(qs,prod(tq[q] for q in qs))
    all_div={d:[(prod(z),(-1)**(len(qs)-len(z))) for j in range(len(qs)+1) for z in combinations(qs,j)] for d,(qs,w) in D.items()}
    def residue_energy(e, X):
        C=Counter()
        for n,w in X:C[n%e]+=w
        return e*sum(v*v for v in C.values())
    S2={d:sum(sign*residue_energy(e,[(p,F(1,m)) for p in I]) for e,sign in all_div[d]) for d in D}
    A=sum(w*S2[d]/d for d,(qs,w) in D.items());D0=sum(w for qs,w in D.values())
    assert sum(tq[q]/q for q in pp)<=2
    cnt={d:Counter(p%d for p in I) for d in set(D)|{1}}
    for _ in range(10):
        start=rng.randrange(P*P//3,P*P//2)
        E=sorted(set([start+j*rng.randrange(1,50) for j in range(10)]+[rng.randrange(1,P*P) for _ in range(8)]))
        h=len(E)
        Z={(N,d):sum(F(sign*e,d)*F(cnt[e][N%e],m) for e,sign in all_div[d]) for N in E for d in D}
        V={N:sum(w*abs(Z[N,d]) for d,(qs,w) in D.items()) for N in E}
        for N in E:
            tv=sum(w*abs(F(cnt[d][N%d],m)-F(1,d)) for d,(qs,w) in D.items())
            assert tv<=8*V[N]
            for d in D:
                assert F(cnt[d][N%d],m)-F(1,d)==sum(F(e,d)*Z[N,e] for e,sign in all_div[d] if e>1)
        for adaptive in (True,False):
            masks={(N,d):(1 if Z[N,d]>=0 else -1) if adaptive else F(rng.randrange(-8,9),8) for N in E for d in D}
            T=sum(w*sum(sign*residue_energy(e,[(N,masks[N,d]) for N in E]) for e,sign in all_div[d])/d for d,(qs,w) in D.items())
            C=sum(w*sum(masks[N,d]*masks[M,d] for N in E for M in E if (N-M)%d==0) for d,(qs,w) in D.items())
            score=sum(w*masks[N,d]*Z[N,d] for N in E for d,(qs,w) in D.items())
            assert score**2<=A*T and 0<=T<=C
            if adaptive: assert score==sum(V.values())
            assert C<=h*D0+7*h*(h-1)
            cases+=1
        for N,M in combinations(E,2):
            weight=sum(w for d,(qs,w) in D.items() if (N-M)%d==0)
            factors={q for q in pp if (N-M)%q==0}
            assert (N-M)%prod(factors)==0
            assert sum(tq[q] for q in factors)<=2
            assert weight<7
            collisions+=1
        mods+=len(D)*h
print("exact adaptive/signed cases",cases,"row/modulus CRT identities",mods,"off-diagonal checks",collisions)

"""Exact algebra diagnostics for multifactor primitive splitting. Not a test of BV."""
from itertools import combinations
from math import isqrt, prod
from fractions import Fraction as F
from collections import Counter,defaultdict
from random import Random
rng=Random(201702)
def primes(n):
    a=bytearray(b"\x01")*(n+1); a[:2]=b"\x00"*2
    for i in range(2,isqrt(n)+1):
        if a[i]: a[i*i:n+1:i]=b"\x00"*(((n-i*i)//i)+1)
    return [i for i in range(2,n+1) if a[i]]
def divisors(ps):
    return [(prod(q),q) for j in range(len(ps)+1) for q in combinations(ps,j)]
def cr(ps,x): return prod(p-1 if x%p==0 else -1 for p in ps)
counts=Counter()
for P in [101,257,1009,4001,10007]:
    ell=primes(P)[1:]; m=len(ell)
    low=[p for p in ell if p*p<=P]
    t={p:F(max(a for a in range(51) if P**a<=p**100),100) for p in low}
    qq=[(prod(ps),ps) for j in range(1,5) for ps in combinations(low,j)
        if prod(ps)**10<=P**9]
    allps=dict(qq); allps[1]=()
    qs={d:Counter(n%d for n in ell) for d,ps in qq}
    qs[1]=Counter({0:m})
    for style in [0,1]:
        w={d:prod(t[p] for p in ps)*(1 if style==0 else (-1)**(d%3)) for d,ps in qq}
        be=defaultdict(F)
        for d,ps in qq:
            for e,ep in divisors(ps): be[e]+=w[d]*F(e,d)
        C=sum(w[d]/d for d,ps in qq); assert be[1]==C
        heights=[2,6,-20,2*P*P]+[2*rng.randrange(1,P*P) for _ in range(20)]
        for N in heights:
            direct=sum(w[d]*F(qs[d][N%d],m) for d,ps in qq)
            zlow=F(0); zhigh=F(0)
            coef=defaultdict(F)
            for e,ps in qq:
                prim=sum((-1)**(len(ps)-len(qs0))*q*F(qs[q][N%q],m)
                         for q,qs0 in divisors(ps))
                if P<=257:
                    assert prim==sum(F(cr(ps,N-n),m) for n in ell)
                    counts["ramanujan"]+=1
                if e*e<=P:
                    zlow+=be[e]/e*prim
                    for q,qs0 in divisors(ps):
                        coef[q]+=abs(be[e])*F(q,e)
                else: zhigh+=be[e]/e*prim
            assert direct==C+zlow+zhigh
            assert abs(zlow)<=sum(v*abs(F(qs[q][N%q],m)-F(1,q)) for q,v in coef.items())
            counts["multifactor_decomposition"]+=1
        for N in heights:
            for M in heights:
                if N==M: continue
                dlt=abs(N-M)
                # exact kernel domination in terms of sum real rational weights
                # via each degree's elementary symmetric bound.
                s=sum(t[p] for p in low if dlt%p==0)
                for j in range(1,5):
                    from math import factorial
                    assert sum(prod(t[p] for p in ps) for d,ps in qq
                               if dlt%d==0 and len(ps)==j)<=s**j/factorial(j)
                    counts["degree_collision"]+=1
    print(P,"eligible moduli",len(qq),"max degree",max(len(ps) for d,ps in qq))
print("all exact checks passed",dict(counts))

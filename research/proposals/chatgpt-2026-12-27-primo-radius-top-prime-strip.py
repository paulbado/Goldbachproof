"""Exact finite diagnostics. Rational diagnostic weights, not asymptotic tests."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, log
M=40000
spf=list(range(M+1))
for p in range(2,isqrt(M)+1):
    if spf[p]==p:
        for n in range(p*p,M+1,p):
            if spf[n]==n: spf[n]=p
def prime(n): return n>=2 and spf[n]==n
@lru_cache(None)
def fac(n):
    z=[]
    while n>1:
        p=spf[n]; e=0
        while n%p==0:n//=p;e+=1
        z.append((p,e))
    return z
@lru_cache(None)
def ds(n):
    v=[(1,1)]
    for p,e in fac(n): v += [(d*p,-m) for d,m in v]
    return v
@lru_cache(None)
def mu(n):return (-1)**len(fac(n)) if all(e==1 for p,e in fac(n)) else 0
@lru_cache(None)
def phi(n):
    k=n
    for p,e in fac(n):k=k//p*(p-1)
    return k
rows=double=single=cases=linear=0
for P in (503,1009,1999,4001):
    assert prime(P)
    D=isqrt(P-1)
    Q=[q for q in range((4*D+4)//5,D+1) if prime(q)]
    @lru_cache(None)
    def hit(n):return any(n%q==0 for q in Q)
    @lru_cache(None)
    def K(a):
        terms=[(d,m) for d,m in ds(a) if d<=D]
        U=sum(m for d,m in terms)
        if not U:return F(0)
        W=sum(m*F(D-d,D-1) for d,m in terms)
        Ws=sum(m*F(D-d,D-1)**3 for d,m in terms)
        return U*W*Ws
    @lru_cache(None)
    def lam(m):
        return sum(mu(m//d)*K(d) for d,_ in ds(m)) if mu(m) else F(0)
    @lru_cache(None)
    def FF(t,q):return sum((F(mu(e),phi(e)) for e in range(1,t+1) if mu(e) and gcd(e,q)==1),F(0))
    for mult in (2,4,6):
        N=P*mult; X=N-3
        assert min(Q)**3>N and D**2<P and min(Q)**2>D and X//min(Q)**2<D
        assert D//min(Q)<min(Q)
        for i in range(3,P+1,2):
            if not prime(i) or gcd(i,N)!=1:continue
            a=N-i; c=a; r=0
            for q in Q:
                while c%q==0:c//=q;r+=1
            assert r<=2
            assert sum(lam(d) for d,_ in ds(a) if hit(d))==K(a)-K(c)
            if r==2:
                assert 1<c<D and K(c)==0
                double+=1
            if r==1:
                single+=1
                if len(fac(c))>=2:
                    J=sum(m*log(D/d) for d,m in ds(c) if d<=D)
                    assert abs(J)<=len(ds(c))*log(c/D)+1e-12;linear+=1
            rows+=1
        # Exact model, single/double e events. d not hit for these events.
        lhs=sum((lam(m)/phi(m) for m in range(1,X+1) if mu(m) and hit(m) and gcd(m,N)==1),F(0))
        term_d=sum((K(d)/phi(d)*FF(X//d,d*N) for d in range(1,X+1) if mu(d) and hit(d) and gcd(d,N)==1),F(0))
        qn=[q for q in Q if gcd(q,N)==1]
        term_one=F(0); term_two=F(0)
        for q in qn:
            term_one+=sum((K(d)/phi(d)*FF(X//(d*q),d*N*q)/ (q-1) for d in range(1,X//q+1) if mu(d) and not hit(d) and gcd(d,N*q)==1),F(0))
        for j,q in enumerate(qn):
            for r in qn[j+1:]:
                term_two+=FF(X//(q*r),N*q*r)/((q-1)*(r-1))
        assert lhs==term_d-term_one-term_two
        sm=sum((lam(m)/phi(m) for m in range(1,D+1) if mu(m) and hit(m) and gcd(m,N)==1),F(0))
        assert sm==-sum((FF(D//q,N)/(q-1) for q in qn),F(0))
        cases+=1
    FF.cache_clear()
print("reflected rows:",rows,"single strip-factor:",single,"double incl multiplicity:",double)
print("log-linear omitted-divisor bounds:",linear,"exact rational arithmetic model and small-band identities:",cases)

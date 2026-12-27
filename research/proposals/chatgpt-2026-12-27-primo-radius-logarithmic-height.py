"""Diagnostics for smallest-prime harmonic grouping and finite differences."""
from math import log, exp, sqrt, prod, isqrt, factorial, isclose
from fractions import Fraction as F
from itertools import combinations
from random import Random
M=200000
spf=list(range(M+1))
for p in range(2,isqrt(M)+1):
    if spf[p]==p:
        for n in range(p*p,M+1,p):
            if spf[n]==n: spf[n]=p
ps=[p for p in range(3,M+1,2) if spf[p]==p]
def distinct(n):
    a=[]
    while n>1:
        p=spf[n];a.append(p)
        while n%p==0:n//=p
    return a
def rho(p,s,X):return prod(log(q)/log(X) for q in sorted(set(p))[:s])
def direct(X,c,g,h,s):
    qs=[p for p in ps if p<=X]
    b={p:c*((p-1)/(p-2))**h/(p-1) for p in qs}
    return sum(prod(b[p] for p in A)*rho(A,s,X)**g for r in range(len(qs)+1) for A in combinations(qs,r))
def grouped(X,c,g,h,s):
    qs=[p for p in ps if p<=X]
    b=[c*((p-1)/(p-2))**h/(p-1) for p in qs]
    tail=[1.]*(len(qs)+1)
    for i in range(len(qs)-1,-1,-1):tail[i]=tail[i+1]*(1+b[i])
    pref=[1.]+[0.]*(s-1); term=0.
    for i,p in enumerate(qs):
        a=b[i]*(log(p)/log(X))**g
        term+=pref[s-1]*a*tail[i+1]
        for j in range(s-1,0,-1):pref[j]+=a*pref[j-1]
    return sum(pref)+term
count=0
for X in (13,23,31,43):
    for c,g,h,s in ((1,1,0,2),(2,.5,2,5),(3,1,1,4),(4,.5,2,10),(8,.5,2,18)):
        d=direct(X,c,g,h,s);q=grouped(X,c,g,h,s)
        assert isclose(d,q,rel_tol=2e-13,abs_tol=2e-13);count+=1
print("direct subset vs grouped Euler sums:",count)
for X in (100,1000,10000,100000,200000):
    print("diagnostic X",X,"c=2,gamma=1,s=4:",round(grouped(X,2,1,2,4),6),
          "c=8,gamma=.5,s=64:",round(grouped(X,8,.5,2,64),6))
rng=Random(20261227)
for j in range(10000):
    c=rng.randrange(1,M+1);f=rng.randrange(1,M+1)
    qs=distinct(c);rs=distinct(f);a=set(qs+rs)
    s=rng.choice([1,2,4,8,64]); x=rho(a,s,M)
    assert x<=min(rho(qs,s,M),rho(rs,s,M))+1e-14
    assert x<=sqrt(rho(qs,s,M)*rho(rs,s,M))+1e-14
print("smallest-prime monotonicity/overlap tests: 10000")
for j in range(3000):
    s=rng.randint(1,8);r=rng.randint(1,s)
    t=rng.randrange(-10,61);inc=[rng.randint(1,20) for _ in range(r)]
    # Positive-part polynomial finite differences, integer log proxies,
    # t <= log D proxy=60. Exact derivative bound on the whole range.
    v=sum((-1)**len(A)*max(0,t-sum(A))**s for k in range(r+1) for A in combinations(inc,k))
    bound=factorial(s)//factorial(s-r)*60**(s-r)*prod(inc)
    assert abs(v)<=bound
print("exact finite-difference inequalities: 3000")
# Required length inequality V <= L/(10w) at sufficiently large ell:
for ep in (.2,.5,1.):
    el=max(1000,exp(log(1000)/ep)); R=int(30*el)
    assert el**(1+ep)>=10*(2*R+2)
print("symbolic/log-scale threshold test: epsilon=.2,.5,1 all passed")

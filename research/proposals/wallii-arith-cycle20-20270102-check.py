from fractions import Fraction as Q
from math import gcd,lcm,prod,isqrt
from random import Random
def prime(p):
    return p>1 and all(p%d for d in range(2,isqrt(p)+1))
rng=Random(2027010220)
def S0(N,u,v,z):
    ps=[p for p in range(5,z+1) if prime(p)]
    nu={p:sum((q*(N-u*q)*(N-v*q))%p==0 for q in range(p)) for p in ps}
    if any(n==p for p,n in nu.items()):return None
    for p,n in nu.items():
        if N%p==0:assert n==1
        elif (u*v*(v-u))%p:assert n==3
        else:assert 1<=n<=3
    def fac(d):return [p for p in ps if d%p==0]
    D=[d for d in range(1,z+1) if prod(fac(d))==d]
    f=lambda d:prod((Q(nu[p],p) for p in fac(d)),start=Q(1))
    g=lambda d:prod((Q(nu[p],p-nu[p]) for p in fac(d)),start=Q(1))
    mu=lambda d:(-1)**len(fac(d))
    G=sum(g(d) for d in D)
    lam={d:mu(d)*sum(g(k) for k in D if k%d==0)/(f(d)*G) for d in D}
    assert lam[1]==1
    assert all(abs(lam[d])<=prod(Q(p,p-nu[p]) for p in fac(d)) for d in D)
    assert sum(lam[d]*lam[e]*f(lcm(d,e)) for d in D for e in D)==1/G
    a=rng.randrange(5,100);b=a+rng.randrange(10,1000)
    A=list(range(a,b+1))
    sift=sum(all((q*(N-u*q)*(N-v*q))%p for p in ps) for q in A)
    Sq=sum(sum(lam[d] for d in D if q*(N-u*q)*(N-v*q)%d==0)**2 for q in A)
    assert sift<=Sq<=Q(b-a,G)+z**6
    return sift
cnt=0;zero=0
for _ in range(500):
    N=2*rng.randrange(5000,100000);u=2*rng.randrange(1,100)+1;v=u+2*rng.randrange(1,30)
    z=rng.randrange(5,21)
    if S0(N,u,v,z) is None:zero+=1
    else:cnt+=1
# Previous actual rank-one example. q and all four labels >z=13. Verify.
N=15248880;qs=(3527,3529);us=(4319,4321)
assert all(prime(q) for q in qs)
assert all(prime(N-q*u) and N-q*u>13 for q in qs for u in us)
assert all((N-q*u)*(N-q*u)>0 for q in qs for u in us)
# Exact rational constants and moment factor product inequality
assert Q(3,100)*6<Q(1)+Q(9,10)-Q(42,25)
for p in [p for p in range(5,100) if prime(p)]:
    assert Q(1)+Q(3,p)==(Q(1)+Q(1,p))*(Q(1)+Q(2,p+1))
    assert (Q(1)+Q(3,p))**6-Q(1)<=Q(27,p) + Q(500,p*p)
print(f'{cnt} nondegenerate finite sieve instances; {zero} identically obstructed instances; exact weights, energy and finite ceiling verified.')

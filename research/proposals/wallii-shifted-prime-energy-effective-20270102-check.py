from fractions import Fraction as F
from itertools import combinations
from math import prod, gcd, lcm, isqrt
from random import Random

def primes(z):
    return [p for p in range(3,z+1,2) if all(p%q for q in range(2,isqrt(p)+1))]
def isprime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def test(N,r,s,z,start,L):
    ps=primes(z)
    nu={p:sum(((N-r*x)*(N-s*x))%p==0 for x in range(p)) for p in ps}
    pair=sum(isprime(N-r*x) and isprime(N-s*x) for x in range(start,start+L))
    if any(nu[p]==p for p in ps):
        assert pair<=2
        return 'inadmissible', pair, 0
    # enumerate squarefree d≤z supported on odd primes
    mu={1:1}; h={1:F(1)}; k={1:F(1)}; rho={1:1}
    for p in ps:
        assert nu[p] in (1,2)
        assert nu[p]==2 or N*r*s*(r-s)%p==0
        for d in list(mu):
            if d*p<=z:
                dp=d*p
                mu[dp]=-mu[d]; h[dp]=h[d]*F(nu[p],p)
                k[dp]=k[d]*F(p-nu[p],nu[p]); rho[dp]=rho[d]*nu[p]
    D=list(mu)
    G=sum(1/k[d] for d in D)
    t={d:F(mu[d])/(G*k[d]) for d in D}
    la={d:sum(mu[e//d]*t[e] for e in D if e%d==0)/h[d] for d in D}
    assert la[1]==1
    assert all(abs(la[d])<=1 and sum(h[e]*la[e] for e in D if e%d==0)==t[d] for d in D)
    q=sum(la[d]*la[e]*h[d]*h[e]/h[gcd(d,e)] for d in D for e in D)
    assert q==1/G
    weights=[sum(la[d] for d in D if ((N-r*x)*(N-s*x))%d==0)**2 for x in range(start,start+L)]
    sifted=sum(all(((N-r*x)*(N-s*x))%p!=0 for p in ps) for x in range(start,start+L))
    counts={lcm(d,e):0 for d in D for e in D}
    for de in counts:
        counts[de]=sum(((N-r*x)*(N-s*x))%de==0 for x in range(start,start+L))
    direct=sum(la[d]*la[e]*counts[lcm(d,e)] for d in D for e in D)
    assert sifted<=sum(weights)==direct
    assert abs(sum(weights)-L/G) <= sum(abs(la[d]*la[e])*F(rho[d]*rho[e],rho[gcd(d,e)]) for d in D for e in D)
    assert pair<=sifted+2*z
    return 'admissible', pair, len(D)

rng=Random(2027010205)
status={}; total_d=0; total_pairs=0
for i in range(100):
    N=rng.randrange(1000,9000)*2
    # often admissible, sometimes deliberate fixed divisor for nonadmissible
    r,s=rng.randrange(1,20),rng.randrange(1,20)
    while r==s or gcd(r,s)!=1:
        r,s=rng.randrange(1,20),rng.randrange(1,20)
    if i%2==0:
        while gcd(N,(r*s)//((r*s) & -(r*s)))>1: N+=2
    z=rng.choice((9,12,16,23,31,47,61))
    start=rng.randrange(1,100); L=rng.randrange(5,45)
    k,b,n=test(N,r,s,z,start,L)
    status[k]=status.get(k,0)+1; total_d+=n;total_pairs+=b
print('cases',status,'divisor-coefficients',total_d,'prime-pair outputs',total_pairs)
# Exact non-Sidon witness from previous note
N=5262242;a,b,c,d=4283,5003,41,9241
assert all(isprime(p) for p in [a,b,c,d]) and (N-a)*(N-b)==(N-c)*(N-d)
print('non-Sidon witness',N,a,b,c,d,(N-a)*(N-b))

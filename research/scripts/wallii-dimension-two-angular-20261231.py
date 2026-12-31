"""Exact local convolution, Euler cancellation, CRT and angular cap regression.
Finite experiments do not prove the asymptotic prime estimates.
"""
from fractions import Fraction as F
from math import gcd, isqrt, prod
from sympy import primerange, factorint, divisors, isprime
def log_upper(x,n=20):
    assert x>=1
    z=(x-1)/(x+1)
    return 2*sum(z**(2*j+1)/F(2*j+1) for j in range(n))+2*z**(2*n+1)/(F(2*n+1)*(1-z*z))
def local_h(p,M):
    nu=1 if M%p==0 else 2
    return F(nu,p-nu)
def a(n,M):
    out=F(1)
    for p,j in factorint(n).items():
        p=int(p);h=local_h(p,M)
        if j>3:return F(0)
        out*= [F(1),h-F(2,p),F(1,p*p)-2*h/p,h/(p*p)][j]
    return out
def g(n,M):
    f=factorint(n)
    return prod(local_h(int(p),M) if j==1 else F(0) for p,j in f.items())
def b(n):
    return F(prod(j+1 for j in factorint(n).values()),n)
checks=0
for M in [2,6,30,210,2310,30030,2*17*59,2*101*103]:
    av=[F(0)]+[a(n,M) for n in range(1,201)]
    bv=[F(0)]+[b(n) for n in range(1,201)]
    for n in range(1,201):
        assert sum(av[d]*bv[n//d] for d in divisors(n))==g(n,M)
        checks+=1
    for p in primerange(2,200):
        p=int(p);h=local_h(p,M)
        C=(1+h)*(1-F(1,p))**2
        expected=1-F(1,p) if M%p==0 else F((p-1)**2,p*(p-2))
        assert C==expected
        # A(v)=1_(v,N)=1 F(v); local harmonic mass times S_N
        harmonic=F(1) if M%p==0 else 1+F(1,p-2)
        assert harmonic*(1-F(1,p))/C==1
print('exact convolution checks:',checks)
# root congruences including non-coprime D under the actual admissibility
crt=0
for N in range(4,100,2):
    for D in range(1,40):
        if gcd(N,D)!=1:continue
        for p in [2,3,5,7,11,13]:
            count=sum((r*(N-D*r))%p==0 for r in range(p))
            assert count==(1 if (N*D)%p==0 else 2)
            crt+=1
print('CRT local root checks:',crt)
# Exact constants, with rational series bound on log for whole angular band;
# use coarse reciprocal denominator for tiny cofactor and monotonicity in K.
T=F('.99998');U=F('.5625');delta=F(1,3000)
for K,whole,weighted,tiny in [(F('1.667'),F('.000246'),F('.000397'),F('.000000722')),
                              (F('1.68'),F('.000297'),F('.000481'),F('.000000767'))]:
    B=8*(1-T)*log_upper((K-T)/U)/(1-K+T)**2
    C=8*(1-T)*delta/((1-K+T)**2*(K-1-delta))
    BW=8*(1-T)*((K-T-U)+log_upper((K-T)/U))/(1-K+T)**2
    assert B<whole and BW<weighted and C<tiny
    # derivative wrt K positive on K>=5/3
    assert 2*(F(5,3)-1-delta)>1-F(5,3)+T
    print('K',float(K),'whole upper',float(B),'weighted',float(BW),'tiny',float(C))
# finite geometric regression (not a finite asymptotic test)
rows=pairs=terminal=0
for P in [1009,3001,10007]:
    primes=list(map(int,primerange(3,P+1)))
    assert isprime(P)
    N0=2*round(P**(5/3)/2)
    for N in [N0,N0+2,N0+12,N0+50,N0+104]:
        for ell in primes:
            rows+=1
            pp=[int(q) for q in factorint(N-ell) if q<=P and q*q>P]
            for i,q in enumerate(pp):
                for r in pp[i+1:]:
                    q0,r0=sorted([q,r]);v=(N-ell)//(q0*r0)
                    assert (N-P)<=q0*r0*v<=N-3
                    assert gcd(q0*v,N)==1 or gcd(ell,N)==ell
                    # include wider band .9<=t<=1 for exact integer test
                    if r0**10>=P**9 and q0**16>=P**9:
                        assert (N-P)<=q0*v*P
                        assert (q0*v)**10*P**9<=N**10
                        terminal+=int(r0**50000>P**49999)
                    pairs+=1
print('finite rows',rows,'pairs',pairs,'thin band',terminal)

# Explicit endpoint atoms at finite P: asymptotic cannot be asserted without o(1).
for P,q in [(1009,101),(3001,211),(10007,467)]:
    N=q*P+3
    assert isprime(q) and isprime(P) and q**16>=P**9
    assert N%2==0 and P**5<=N**3 and N**25<=P**42
    m=len(list(primerange(3,P+1)))
    assert F(1,m)>F('.000297')
    print('finite endpoint atom:',P,q,N,'mass >=',float(F(1,m)))

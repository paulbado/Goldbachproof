"""Finite checks for the large-prime signed reciprocal strip.
Toy endpoints and finitely truncated products only. No asymptotic verification.
"""
from bisect import bisect_left, bisect_right
from math import log, isqrt, sqrt, prod, fsum
from fractions import Fraction as Q
from sympy import primerange, factorint, divisors, sieve, isprime
from scipy.integrate import quad

cases = list(map(int,primerange(5,5001)))+[11549,100003,1000003,2000003]
top=3*max(cases)+3
ps=list(map(int,primerange(2,24*top//100+1)))
p0_primes=list(map(int,primerange(2,100000)))
c=.03

def a(q): return 1-Q(1,q*(q-1))
for q in p0_primes[:1000][1:]:
    assert a(q)*(1-1/(q*a(q)))/(1-Q(1,q))==1-Q(1,(q-1)**2)
print("Euler factors checked",999)

def chk(p):
    N=3*p+3
    K=max(1,isqrt(N)//2)
    z=7 # deliberately small toy roughness cutoff, not the asymptotic choice
    raw=group=rough=0.
    total_sum=total_rough=0.
    tests=0
    for i in ps[bisect_right(ps,21*N//100):bisect_left(ps,(24*N+99)//100)]:
        n=N-i
        fac=factorint(n)
        if any(e>1 for e in fac.values()): continue
        ds=[(1,1)]
        for q in fac: ds += [(int(q)*d,-sign) for d,sign in ds]
        t=(100*i-21*N)/(3*N)
        weight=30*t*t*(1-t)**2*log(i)
        direct=fsum(sign*log(n/(K*d)) for d,sign in ds if K<d and K*d<n
                   and any(d%q==0 and q**5>N**2 for q in fac))
        grouped=0.
        for q in fac:
            if q**5<=N**2: continue
            grouped -= fsum(sign*log(n/(K*b*q)) for b,sign in ds if b%q
                            and K<b*q and K*b*q<n)
        assert abs(direct-grouped)<1.e-8
        raw+=weight*direct
        group+=weight*grouped
        if min(fac)>=z:
            rough+=weight*direct
            total_rough+=weight*fsum(log(n/(K*d)) for d,sign in ds if K<d and K*d<n)
        total_sum+=weight*fsum(log(n/(K*d)) for d,sign in ds if K<d and K*d<n)
        tests+=1
    assert abs(raw-group)<1.e-7
    assert abs(rough)<=total_rough+1.e-7<=total_sum+2.e-7
    return tests,raw,rough,total_rough

def model(N):
    K=max(1,isqrt(N)//2)
    R=int((79*N-1)//(100*K))
    p0=prod(float(a(q)) for q in p0_primes if N%q)
    def integral(m):
        stop=min(.24,1-K*m/N)
        if stop<=.21:return 0.
        def integrand(x):
            t=(100*x-21)/3
            return 30*t*t*(1-t)**2*log((1-x)*N/(K*m))
        return N*quad(integrand,.21,stop,epsabs=1.e-13)[0]
    direct=0.; group=0.; prime_only=0.; pairs=0
    for m in range(K+1,R+1):
        fac=factorint(m)
        if any(e>1 or N%q==0 for q,e in fac.items()):continue
        large=[int(q) for q in fac if q**5>N**2]
        if not large:continue
        assert len(large)==1
        term=(-1)**len(fac)*p0/m*prod(1/float(a(q)) for q in fac)*integral(m)
        direct+=term
    for q in primerange(2,R+1):
        q=int(q)
        if q**5<=N**2 or N%q==0:continue
        for b in range(K//q+1,R//q+1):
            fac=factorint(b)
            if q in fac or any(e>1 or N%l==0 for l,e in fac.items()):continue
            term=-(-1)**len(fac)*p0/(b*q*float(a(q)))*prod(1/float(a(l)) for l in fac)*integral(b*q)
            group+=term
            if b==1:prime_only+=term
            pairs+=1
    assert abs(direct-group)<1.e-7
    S=prod(q/(q-1) if N%q==0 else 1-1/(q-1)**2 for q in p0_primes)
    L=log(N); D=log(N/(K*K))
    # Leading estimate, using D with n replaced by N.
    scale=c*N*S*D*D/(2*log(K)**2)
    return pairs,direct,prime_only,scale

cnt=neg=pos=0
for p in cases:
    tests,raw,rough,total_rough=chk(p)
    cnt+=tests;neg+=raw<-1.e-8;pos+=raw>1.e-8
    if p in (233,1049,11549,100003,1000003,2000003):
        print("raw",p,3*p+3,tests,*(round(v,5) for v in (raw,rough,total_rough)))
print("labels, squarefree rows, raw negative, raw positive",len(cases),cnt,neg,pos)
for p in (233,1049,11549,100003,1000003,2000003):
    pairs,*vals=model(3*p+3)
    print("model",p,pairs,*(round(v,5) for v in vals))

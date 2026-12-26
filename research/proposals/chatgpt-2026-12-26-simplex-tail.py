#!/usr/bin/env python3
"""Rational certificates for the adaptive finite-composite reduction.
No external packages; floating point only for display of certified rationals.
"""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache

SCALE = 10**12

def ceilf(x, den=SCALE):
    return F(-((-x.numerator*den)//x.denominator), den)

def dickman_upper(n=1000):
    # rho(m/n) <= sum(rho(k/n), m-n <= k < m)/m.
    # Integer upward-rounded majorants on a monotone-function Riemann sum.
    r = [SCALE]*(n+1)
    window = n*SCALE
    for m in range(n+1, 8*n+1):
        val = (window+m-1)//m
        r.append(val)
        window += val-r[m-n]
    return {s:F(r[(s-1)*n],SCALE) for s in range(4,10)}

def log_series_upper(x, n=20):
    z=(x-1)/(x+1)
    assert 0 <= z <= F(1,3)
    return 2*sum((z**(2*k+1)/ (2*k+1) for k in range(n)), F(0)) + 2*z**(2*n+1)/((2*n+1)*(1-z*z))

LOG2=log_series_upper(F(2))
def log_upper(x):
    assert x>=1
    k=0
    while x>2:
        k+=1
        x/=2
    return ceilf(k*LOG2+log_series_upper(x))

@lru_cache(None)
def exp_upper(a):
    n=30
    return ceilf(sum((F(a**k,factorial(k)) for k in range(n+1)),F(0))+F(a**(n+1),factorial(n+1))/(1-F(a,n+2)))

@lru_cache(None)
def coeff(a):
    return tuple(F((-a)**k,k*factorial(k)) for k in range(1,21))

def integral_upper(u,a,logu):
    # Integrate the even Taylor upper polynomial for exp(-a*v)
    # against dv/v on [u,1]. Lagrange remainder has negative sign.
    co=coeff(a)
    p=F(0)
    for c in reversed(co):
        p=(p+c)*u
    return ceilf(logu+sum(co)-p)

def tail_upper(u,J,a,I):
    if (J+1)*u>=1: return F(0)
    if I>=J+1: return None
    assert I>=0
    # exp(a*(1-u)) <= exp(a); geometric factorial tail.
    return ceilf(exp_upper(a)*I**J/factorial(J)/(1-I/F(J+1)))

def case(tau,J,rho):
    end=F(499899,10**6)
    delta=F(1,10**6)
    start=tau-delta
    total=F(0); cells=0; regions=[]
    x=start
    while x<end:
        # finite, reproducible rational partition, fixed independently of P.
        y=min(end,F((x*SCALE*101//100),SCALE))
        assert y>x
        best=None
        for s in range(4,10):
            u=x/s
            if (J+1)*u>=1:
                cand=(ceilf(2*rho[s]/x),s,0)
                if best is None or cand<best: best=cand
                continue
            lu=log_upper(1/u)
            for a in range(2,6):
                I=integral_upper(u,a,lu)
                B=tail_upper(u,J,a,I)
                if B is None: continue
                cand=(ceilf(2*rho[s]/x+B),s,a)
                if best is None or cand<best: best=cand
        assert best is not None
        val,s,a=best
        total+=ceilf((y-x)*val)
        if not regions or regions[-1][1:]!=(s,a): regions.append((x,s,a))
        x=y; cells+=1
    bottom=2*log_upper(F(5000,4999))
    top=8*tau/(F(333,1000)*(F(333,1000)-tau))
    reference=F(1,2)-F(1,10000)-tau
    necessary=F(7,6)-reference-bottom-top-total
    print('J=',J,'tau=',float(tau),'cells=',cells,'cost upper=',float(total),
          'D/P lower=',float(necessary), 'regions=',[(float(x),s,a) for x,s,a in regions])
    return necessary

def compositions(n,k,m):
    if k==1:
        if n>=m: yield (n,)
        return
    for a in range(m,n-(k-1)*m+1):
        for rest in compositions(n-a,k-1,m): yield (a,)+rest

def finite_checks():
    from math import prod
    # Exact lattice version of the simplex symmetry (no floating point).
    c=0
    for M in range(5,25):
        for j in range(2,6):
            for m in range(1,4):
                A=list(compositions(M,j,m))
                lhs=sum((F(1,prod(v)) for v in A),F(0))
                rhs=F(j,M)*sum((F(1,prod(v[:-1])) for v in A),F(0))
                assert lhs==rhs
                c+=1
    print("Exact simplex-lattice identities checked:",c)

    def factors(n):
        ans=[]
        d=2
        while d*d<=n:
            while n%d==0: ans.append(d);n//=d
            d+=1
        if n>1: ans.append(n)
        return ans
    c=0; bad=0
    for P in (53,101,211):
        fac={n:factors(n) for n in range(3,P+1,2)}
        primes=[n for n,v in fac.items() if len(v)==1]
        qs=[q for q in primes if q*q>P]
        # Exact containment P^(5/3)<=N<=P^1.667 is very narrow at
        # small P; search up to P^1.75 instead for algebraic checks.
        nmin=next(n for n in range(P,2*P*P,2) if n**3>=P**5)
        nmax=next(n for n in range(nmin,P*P) if n**4>=P**7)
        for N in range(nmin+1,nmax+1,2):
            if all(all(p<=P for p in factors(N-ell)) for ell in primes): bad+=1
            for q in qs:
                for z in (2,3,5):
                    rough=[n for n,v in fac.items() if min(v)>z]
                    comp=[n for n in rough if len(fac[n])>=2]
                    small=[n for n in comp if len(fac[n])<=3]
                    tail=[n for n in comp if len(fac[n])>3]
                    def D(a): return F(len(a),q)-sum((N-n)%q==0 for n in a)
                    assert D(comp)==D(small)+D(tail)
                    assert D(comp)<=D(small)+F(len(tail),q)
                    assert D(rough)==D(comp)+D([n for n in primes if n>z])
                    c+=1
    print("Exact congruence partition/one-sided checks:",c,
          "; finite bad heights found:",bad)

if __name__=='__main__':
    rho=dickman_upper()
    print('rho upper:',{s:float(v) for s,v in rho.items()})
    # Strict rational checks, deliberately slack.
    for tau,J,target in [(F(4,1000),11,F(79,1000)),(F(3,1000),12,F(255,1000)),
                          (F(1,1000),15,F(523,1000)),(F(5,10000),16,F(555,1000)),
                          (F(2,10000),20,F(641,1000))]:
        assert case(tau,J,rho)>target
    finite_checks()

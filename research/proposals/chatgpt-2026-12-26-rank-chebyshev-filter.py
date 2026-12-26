#!/usr/bin/env python3
"""Exact integer/rational checks; no API calls. SymPy only for the independent SNF test."""
from math import isqrt, comb
from fractions import Fraction
from sympy import Matrix, primerange
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ

def vp(x,p):
    x=abs(int(x)); assert x
    v=0
    while x%p==0: x//=p; v+=1
    return v

def cheb_num(u,v,d):
    # v**d T_d(u/v), exact integer recurrence
    if d==0:return 1
    a,b=1,u
    for _ in range(2,d+1): a,b=b,2*u*b-v*v*a
    return b

snf_checks=0
for P in [5,7,11,17,23,31]:
    labels=list(primerange(3,P+1)); m=len(labels)
    lo=next(n for n in range(P+1,P**2+1) if n%2==0 and n**3>=P**5)
    for N in range(lo,min(P**2,lo+14),2):
        x=[N-l for l in labels]
        A=Matrix([[t**j for j in range(m)] for t in x]); B=Matrix([[t**(j+1) for j in range(m)] for t in x])
        d0=smith_normal_form(A,domain=ZZ).diagonal(); d1=smith_normal_form(B,domain=ZZ).diagonal()
        for q in primerange(isqrt(P)+1,N+1):
            if q*q<=P:continue
            old=sorted(vp(t,q) for t in d0); new=sorted(vp(t,q) for t in d1)
            u=sum(vp(t,q) for t in x)
            expected=old.copy()
            if u: expected.remove(0); expected.append(u); expected.sort()
            assert new==expected,(P,N,q,old,new,expected)
            snf_checks+=1
print('Independent local Smith profile comparisons:',snf_checks)

filter_checks=0
for M in range(3,71):
    v=M-2
    for d in [1,2,5,12,20]:
        a=cheb_num(M,v,d)
        vals=[Fraction(n*cheb_num(M+2-2*n,v,d)**2,a*a) for n in range(M+1)]
        assert vals[:2]==[0,1]
        lam=Fraction(v**(2*d),a*a)
        for n in range(2,M+1):
            assert 0<=vals[n]<=lam*n;filter_checks+=1
        D=min(M,2*d+1)
        if D==2*d+1:
            c=[sum((-1)**(j-i)*comb(j,i)*vals[i] for i in range(j+1)) for j in range(D+1)]
            for n in range(M+1):
                assert sum(c[j]*comb(n,j) for j in range(min(D,n)+1))==vals[n]
            for j in range(1,D+1):
                assert abs(c[j]-(-1)**(j-1)*j)<=lam*j*2**(j-1)
print('Exact Chebyshev pointwise filter checks:',filter_checks)

# Explicit degree certificates using conservative integer d>=sqrt(M-1) log(P).
for P,M in [(10**6+3,500),(10**8+7,5000),(10**10+19,50001)]:
    d=(isqrt(M-2)+1)*P.bit_length(); v=M-2; a=cheb_num(M,v,d)
    assert 4*a*a>=P**4*v**(2*d)
    print('Degree bound P, M, exact degree, certified Chebyshev degree:',P,M,M,2*d+1)

from math import gcd,isqrt,log,exp,ceil
from fractions import Fraction as F
from itertools import combinations
from random import Random
M=300000
spf=list(range(M+1))
for p in range(2,isqrt(M)+1):
    if spf[p]==p:
        for n in range(p*p,M+1,p):
            if spf[n]==n: spf[n]=p
def fac(n):
    f={}
    while n>1:
        p=spf[n]; f[p]=f.get(p,0)+1; n//=p
    return f
def rad(n):
    out=1
    for p in fac(n): out*=p
    return out
square_tests=0
for a in range(2,M+1):
    f=fac(a); b=1; h=1
    for p,e in f.items():
        b*=p;h*=p**(e//2)
    assert a%(h*h)==0 and h*h*b>=a
    square_tests+=1
def dv(n):
    ds=[(1,1)]
    for p in fac(n): ds += [(d*p,-mu) for d,mu in ds]
    return ds
def mu(n): return (-1)**len(fac(n)) if rad(n)==n else 0
def score(a,D,s):
    ds=[(d,m) for d,m in dv(a) if d<=D]
    u=sum(m for d,m in ds)
    w1=sum(m*log(D/d)/log(D) for d,m in ds)
    ws=sum(m*(log(D/d)/log(D))**s for d,m in ds)
    return u*w1*ws
rng=Random(20261227)
diff_tests=0
for s in range(1,9):
    for _ in range(100):
        inc=[rng.randint(1,10) for j in range(s)]
        t=rng.randint(-5,80)
        val=0
        for mask in range(1<<s):
            sub=[inc[j] for j in range(s) if mask>>j&1]
            val+=(-1)**len(sub)*max(0,t-sum(sub))**s
        from math import factorial,prod
        assert abs(val)<=factorial(s)*prod(inc)
        diff_tests+=1
# Lcm coefficient reconstruction using explicit divisor slots with modest D.
from math import lcm
row_tests=0; coefficient_tests=0; height_tests=0; maxerr=0
for P in (101,503,1009,1999):
    assert spf[P]==P
    D=isqrt(P)
    for s in (1,3,5):
        lam={}
        ds=[(d,mu(d)) for d in range(1,D+1) if mu(d)]
        for d,m in ds:
            for e,n in ds:
                for f,o in ds:
                    mm=lcm(d,e,f)
                    lam[mm]=lam.get(mm,0)+m*n*o*(log(D/e)/log(D))*(log(D/f)/log(D))**s
        for mm,v in lam.items():
            if mm<=D:
                assert abs(v-mu(mm))<1e-8
                coefficient_tests+=1
        for mult in (2,4,6,10,20,40):
            N=mult*P
            I=[i for i in range(3,P+1,2) if spf[i]==i and gcd(i,N)==1]
            residues={}
            tot=0
            for i in I:
                a=N-i; tot+=score(a,D,s)
                ds_a=dv(a)
                calc=sum(lam.get(d,0) for d,_ in ds_a)
                err=abs(calc-score(a,D,s))
                maxerr=max(maxerr,err)
                assert err<1e-8
                for d,m in ds_a: residues[d]=residues.get(d,0)+1
                row_tests+=1
            expanded=sum(lam.get(m,0)*count for m,count in residues.items())
            assert abs(tot-expanded)<1e-7
            height_tests+=1
# symbolic exponent inequalities using exact rationals.
for delta in [F(1,2),F(1,4),F(1,10),F(1,100),F(1,1000)]:
    sigma=delta/64; nu=delta/8; theta=1-delta
    assert -3+theta+8*sigma==-2-7*delta/8
    assert -2+theta+8*sigma+nu==-1-3*delta/4
    assert -2+3*nu<-1-delta/2
    assert ceil(F(12)/sigma)*sigma>=12
print(f"square-part inequalities: {square_tests}; finite differences: {diff_tests}")
print(f"lcm coefficient identities: {coefficient_tests}; rows: {row_tests}; height/score settings: {height_tests}; max row residual={maxerr:.3g}")
print("exact rational exponent checks: 5 delta values; all passed")
print("These are finite algebra checks, not tests of the asymptotic inequalities or proof of Goldbach. The sample uses small diagnostic D and s, unlike asymptotic parameters.")

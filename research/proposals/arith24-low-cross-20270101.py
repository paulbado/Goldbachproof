#!/usr/bin/env python3
"""Exact rational certificates; finite diagnostics are not proofs of analytic inputs."""
from fractions import Fraction as Q
from math import isqrt,gcd,log
from random import Random

def logb(x,n=50):
    assert x>0
    if x<1:
        a,b=logb(1/x,n)
        return -b,-a
    if x>2:
        a,b=logb(x/2,n)
        c,d=logb(Q(2),n)
        return a+c,b+d
    y=(x-1)/(x+1)
    s=2*sum(y**(2*j+1)/Q(2*j+1) for j in range(n))
    return s,s+2*y**(2*n+1)/(Q(2*n+1)*(1-y*y))

def sml(c,x):
    a,b=logb(x)
    return min(c*a,c*b),max(c*a,c*b)

def sumiv(*vals):
    return sum(x[0] for x in vals),sum(x[1] for x in vals)

K0,K1,b0,b1=Q(5,3),Q('1.6687'),Q('.308'),Q('.31')
K,b=K0,b1
u,z,h=Q('.072'),Q('.92'),Q('.5')
A=6-K
J=(z*z-2*K*z)/A
R=2*K-A/3+3*J
Im=sumiv((u*u+2*h*u,)*2,sml(2*(u*u-h*h),h/(h-u)))
Is=sumiv((4*(1-z),)*2,sml(12*J,1/z),sml(4*R,(A-3*z)/(A-3)))
M=sumiv((2*u,)*2,sml(-2*(h-u),h/(h-u)))
G=sumiv(sml(12*z/A,z),sml(12*(Q(1,3)-z/A),(A-3*z)/(A-3)))
base=(1-b)*(K-z)**2+b*u*u
B=(base-Im[1]-Is[1],base-Im[0]-Is[0])
d0=z*(1-b)+(K-u)*b-(K-h)
Delta=sumiv((d0,d0),M,G)
U=(B[0]+(2*K-z)*Delta[0],B[1]+(2*K-z)*Delta[1])
assert B[0]>Q('.3450026') and U[1]<Q('.348218')
assert Delta[0]>=0 and Delta[1]<Q('.001333')
assert (B[0]-Q(1,4))/2>Q('.04750')
assert (U[1]-Q(1,4))/2<Q('.04911')
assert 1-Q('.04911')/Q('0.0625')>Q('.214')
assert Q('.0625')-Q('.04911')>Q('.013')
Ghi=12/(3-K1)*(1-z)**2/2
dIs=(2+(2*K1-2*z)/(3-K1))*Ghi
assert dIs<Q('.091')
assert 2*(K0-z)*(1-b1)-dIs>0
assert u*u-(K0-z)**2<0
assert u*u-(K1-z)**2+(2*K0-z)*(K0-u-z)>0
assert 2*(K1-z)*(1-b0)+2*Q('.001333')-Q('.665')*(2*K0-z)<0
assert all(k<=2*K0-z for k in [2*u,K1-1+u,2*K1-2*z,2*K1-z-h])
print('Im, Is',tuple(map(float,Im)),tuple(map(float,Is)))
print('B, U, Delta',tuple(map(float,B)),tuple(map(float,U)),tuple(map(float,Delta)))
print('Cross lower/upper:',float((B[0]-Q(1,4))/2),float((U[1]-Q(1,4))/2))
print('derivative I_s upper',float(dIs))

rng=Random(12124)
rows=0
for _ in range(15000):
    j=rng.randrange(4)
    K=K0+(K1-K0)*Q(rng.randrange(101),100)
    ex=[Q(rng.randrange(5001,10001),10000) for k in range(j)]
    t=sum(ex,Q(0))
    if t>K:continue
    w=K-t
    if j>=2:
        if w<=u:
            assert w*w==u*u-(u+w)*(u-w)
            assert 0<=u+w<=2*u
        else:
            assert w*w==u*u+(u+w)*(w-u)
            assert 0<=u+w<=K-1+u
    elif j==1:
        if t>=z:
            assert w*w==(K-z)**2-(t-z)*(2*K-z-t)
            assert 0<=2*K-z-t<=2*K-2*z
        else:
            assert w*w==(K-z)**2+(z-t)*(2*K-z-t)
            assert 0<=2*K-z-t<=2*K-z-Q(1,2)
    else:
        assert w*w==(K-z)**2+z*(2*K-z)
    rows+=1
print('exact synthetic square checks:', rows)

def primes(P):
    a=bytearray(b'\x01')*(P+1)
    a[:2]=b'\x00\x00'
    for p in range(2,isqrt(P)+1):
        if a[p]:a[p*p::p]=b'\x00'*((P-p*p)//p+1)
    return [p for p in range(2,P+1) if a[p]]

def low(n,ps,R):
    return [p for p in ps if p<=R and n%p==0]

# Integer identity for arbitrary weights (use p itself for exact testing).
def f_int(n,ps,P):
    fs=low(n,ps,isqrt(P))
    return sum(p*r for i,p in enumerate(fs) for r in fs[i+1:] if (p*r)**2>P)

checks=crt_checks=rev_checks=0
for P in [101,503,1009,3001,10007]:
    ps=primes(P)[1:]
    N0=2*((int(P**(5/3))+1)//2)
    H=30
    for N in [N0+2*rng.randrange(500) for _ in range(13)]:
        for ell in ps:
            n=N-ell
            fs=low(n,ps,isqrt(P))
            al=sum(fs)
            diag=sum(p*p for p in fs)
            pairslo=sum(p*r for i,p in enumerate(fs) for r in fs[i+1:] if (p*r)**2<=P)
            assert al*al==diag+2*pairslo+2*f_int(n,ps,P)
            checks+=1
    # Actual exact reversal both directions on a fixed even-height block.
    Y=N0
    direct=sum(f_int(N-ell,ps,P) for N in range(Y+2,Y+H+1,2) for ell in ps)
    reverse=sum(f_int(n,ps,P)*sum(1 for ell in ps if Y<n+ell<=Y+H)
                for n in range((Y-P)|1,Y+H+1,2))
    assert direct==reverse
    rev_checks+=1
    R=isqrt(P)
    eligible=[(p,r) for p in ps if p<=R for r in ps if p<r<=R and (p*r)**2>P]
    # For a prime p, Ramanujan sum c_p(n)=p*1_{p|n}-1, and multiplicative c_pr.
    # Check primitive exact CRT decomposition and odd progression endpoint count.
    for p,r in eligible[:100]:
        d=p*r
        for _ in range(20):
            n=2*rng.randrange(200000)+1
            cp=p*int(n%p==0)-1
            cr=r*int(n%r==0)-1
            cpr=cp*cr
            rhs=Q(1,d)+Q(1,r)*(int(n%p==0)-Q(1,p))+Q(1,p)*(int(n%r==0)-Q(1,r))+Q(cpr,d)
            assert rhs==int(n%d==0)
            crt_checks+=1
        x=2*rng.randrange(100000)+1
        count=sum(1 for n in range(x,x+P,2) if n%d==0)
        assert abs(Q(count)-Q(P,2*d))<=1
print('actual finite rows:',checks,'reversals:',rev_checks,'CRT/Ramanujan identities:',crt_checks)

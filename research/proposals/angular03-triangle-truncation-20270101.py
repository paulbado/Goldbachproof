#!/usr/bin/env python3
"""Exact rational certificates for the angular truncation, and finite identity checks.
No distribution assumption checked by the finite tests."""
from fractions import Fraction as F
from math import isqrt
from random import Random
K0,K1=F(5,3),F('1.6687')
z,u,b=F('.92'),F('.072'),F('.31')
a=K0-z
B0=F('.3450026'); W=F('.012748')
step=F(1,100000); n=8000; prec=10**12
def down(x):return F(x.numerator*prec//x.denominator,prec)
def up(x):return -down(-x)
def sqrt_up(x):
    q=(x.numerator*prec**2+x.denominator-1)//x.denominator
    s=isqrt(q)
    return F(s+(s*s<q),prec)
def gamma(K,x):
    t=z+x
    return 12/(t*(6-K-3*t))
tail=[F(0)]*(n+1)
for j in range(n-1,-1,-1):
    tail[j]=tail[j+1]+step*up(gamma(K1,(j+1)*step))
def angular_bound(c,d):
    nd=int(d/step);assert nd*step==d and d<F('.08')
    integ=sum(step*(a*min(x,d)+x*max(F(0),d-x))*down(gamma(K0,x))
              for x in (j*step for j in range(n)))
    extra=F(0)
    for j in range(nd):
        R=tail[j];r=max(F(0),1-b-R)
        cov=max(F(0),r-sqrt_up(r*(1-r)/2)) if r>F(1,3) else F(0)
        extra+=step*max(F(0),c*cov,c-W-c*sqrt_up(F(3,2)*R))
    return B0-F(1,4)-(F(1,2)-c)*(a-F(1,2))+d*(F(1,2)-c-a*(1-b))+integ+extra
def theta_mv(x):return 2/(F(1,2)-x)
def theta_iw(x):return 8/(F(5,2)-7*x)
def tail_upper(c,h,C):
    # Increasing C; integrate linear width exactly and multiply by right endpoint.
    assert 0<h<c<F(1,6)
    ans=F(0);x=h
    while x<c:
        y=min(c,x+step)
        ans+=(y-x)*(c-(x+y)/2)*up(C(y))
        x=y
    return ans
def cert(name,c,d,h,C):
    L=angular_bound(c,d)
    T=tail_upper(c,h,C)
    mean=c*h-h*h/2
    out=L-T
    print(name, 'c,d,h', c,d,h, 'full_L',float(L),'tail_U',float(T),
          'trunc_L',float(out),'mu',float(mean),'margin',float(out-mean))
    return out-mean
assert cert('MV',F('.069'),F('.0782'),F('.0345'),theta_mv)>F('.00007')
assert cert('Iwaniec',F('.072'),F('.078'),F('.0295'),theta_iw)>F('.00006')
# Exact checks of finite partition and proxy weights, not the asymptotic theorem.
import sympy as s
r=Random(2027010103)
total=0
for P in [101,1009,10007,100003]:
    # use larger c,h for finite checks to avoid empty strips at toy P.
    primes=list(s.primerange(3,isqrt(P)+1));ells=list(s.primerange(3,P+1))
    c=F(1,4);h=F(1,8)
    pairs=[]
    for p in primes:
      for q in primes:
        if p>=q or p**4>P or (p*q)**2<=P:continue
        pairs.append((p*q,p*q if (p*q)**8<=P**5 else 0,p*q)) # integer proxy weights
    for _ in range(40):
      N=2*r.randrange(P, P*P)
      v=tr=ta=0
      for ell in ells[::max(1,len(ells)//100)]:
        for mod,inside,wt in pairs:
          if (N-ell)%mod==0:
            v+=wt
            if inside: tr+=wt
            else: ta+=wt
          total+=1
      assert v==tr+ta
print('Finite partition identity checks:', total)
# Arithmetic-only forecast for a stronger, NOT certified, preprint tail cap.
# Reuse independent conservative full angular lower bound after higher moment audit.
c,h=F('.068'),F('.021')
L=F('.00464946')
T=tail_upper(c,h,lambda x:2/(F(3,4)-F(5,2)*x))
mean=c*h-h*h/2
print('Conditional preprint forecast only:',float(T),float(L-T),float(mean),float(L-T-mean))
assert L-T-mean>F('.00007')
for h,expected in [(F('.026'), F('.001589772028')),(F('.031'),F('.00181456033175'))]:
    c=F('.068')
    I=h*(6*c*c+6*c*c*h-8*c**3-2*h*h-h**3)/24
    tilted=c*h-h*h/2+6*I
    assert tilted==expected
    assert 1-6*c*F('1.6687')>F('.31')
    print('Reduced weighted model:',h,'CRT gain',float(6*I),'tilted mean',float(tilted))

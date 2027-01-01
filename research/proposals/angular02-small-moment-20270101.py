#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
from random import Random
K0,K1=F(5,3),F('1.6687')
z,u,h,b=F('.92'),F('.072'),F('.5'),F('.31')
a=K0-z
B0=F('.3450026')
W=F('.012748')
D=F('.00133214')
step=F(1,100000)
n=8000
precision=10**12
def gamma(K,x):
    t=z+x
    return 12/(t*(6-K-3*t))
def down(x):
    return F((x.numerator*precision)//x.denominator,precision)
def up(x):
    return -down(-x)
def sqrt_up(x):
    assert x>=0
    scaled=(x.numerator*precision**2+x.denominator-1)//x.denominator
    s=isqrt(scaled)
    if s*s<scaled:s+=1
    return F(s,precision)
def log_upper(x,n=35):
    y=(x-1)/(x+1)
    return 2*sum(y**(2*j+1)/F(2*j+1) for j in range(n))+2*y**(2*n+1)/(F(2*n+1)*(1-y*y))
Mlow=2*u-2*(h-u)*log_upper(h/(h-u))
assert b*u-Mlow+D < W
tail=[F(0)]*(n+1)
for j in range(n-1,-1,-1):
    tail[j]=tail[j+1]+step*up(gamma(K1,(j+1)*step))
def cert(c,d):
    nd=int(d/step);assert nd*step==d and d<F('.08')
    inte=F(0)
    for j in range(n):
        x=j*step
        kernel=a*min(x,d)+x*max(F(0),d-x)
        inte+=step*kernel*down(gamma(K0,x))
    extra=F(0)
    for j in range(nd):
        U=tail[j]
        r=max(F(0),1-b-U)
        cov=max(F(0),r-sqrt_up(r*(1-r)/2)) if r>F(1,3) else F(0)
        multi=c-W-c*sqrt_up(F(3,2)*U)
        extra+=step*max(F(0),c*cov,multi)
    base=B0-F(1,4)-(F(1,2)-c)*(a-F(1,2))+d*((F(1,2)-c)-a*(1-b))+inte
    return base,extra,base+extra,base+extra-c*c/2
for c in map(F,['.053','.0535','.054','.055','.06']):
    vals=cert(c,F('.079'))
    print(c,tuple(map(float,vals)))
    if c==F('.053'):
        assert vals[2]>F('.00145')
        assert vals[3]>F('.000045')
assert 2*a*(1-b)-F('.091')-F('.5')-F('.08')*(1-F('.308'))>0
assert u*u-a*a+F('.08')*(K1-z)<0
assert a>F('.16')
rng=Random(2027010102)
for _ in range(10000):
    aa=K0+(K1-K0)*F(rng.randrange(1001),1000)-z
    x=F(rng.randrange(801),10000)
    d=F(rng.randrange(801),10000)
    kernel=aa*min(x,d)+x*max(F(0),d-x)
    assert kernel<=(aa+d)*x<=(2*aa-F('.08'))*x
print('Exact kernel compensation checks: 10000')

#!/usr/bin/env python3
"""Exact rational certificate of angular excess; finite tests only diagnose algebra."""
from fractions import Fraction as Q
from random import Random
from math import isqrt

def logb(x,n=40):
    assert x>0
    if x<1:
        a,b=logb(1/x,n);return -b,-a
    if x>2:
        a,b=logb(x/2,n);c,d=logb(Q(2),n);return a+c,b+d
    y=(x-1)/(x+1)
    s=2*sum(y**(2*j+1)/Q(2*j+1) for j in range(n))
    return s,s+2*y**(2*n+1)/(Q(2*n+1)*(1-y*y))
def sml(c,x):
    a,b=logb(x);return min(c*a,c*b),max(c*a,c*b)
def sumiv(*vals):
    return sum(x[0] for x in vals),sum(x[1] for x in vals)
K0,K1,b0,b1=Q(5,3),Q('1.6687'),Q('.308'),Q('.31')
K,b=K0,b1
u,z,h=Q('.072'),Q('.92'),Q('.5')
a=K-z; A=6-K; J=(z*z-2*K*z)/A; R=2*K-A/3+3*J
Im=sumiv((u*u+2*h*u,)*2,sml(2*(u*u-h*h),h/(h-u)))
Is=sumiv((4*(1-z),)*2,sml(12*J,1/z),sml(4*R,(A-3*z)/(A-3)))
M=sumiv((2*u,)*2,sml(-2*(h-u),h/(h-u)))
G=sumiv(sml(12*z/A,z),sml(12*(Q(1,3)-z/A),(A-3*z)/(A-3)))
base=(1-b)*a*a+b*u*u
B=(base-Im[1]-Is[1],base-Im[0]-Is[0])
Delta=sumiv(((z*(1-b)+(K-u)*b-(K-h)),)*2,M,G)
assert B[0]>Q('.3450026') and Delta[1]<Q('.00133214')
Xup=(B[1]+(2*K-z)*Delta[1]-h*h)/2
assert Xup<Q('.04911')
Ghi=12/(3-K1)*(1-z)**2/2
dIs=(2+(2*K1-2*z)/(3-K1))*Ghi
# Uniform K,b rectangle; all derivative bounds strict for c>=0, d<=1-z.
assert 2*a*(1-b1)-dIs-h-(1-z)>0
assert u*u-(K0-z)**2+(K1-z)*(1-z)<0
assert a+(1-z)<2*a-(1-z) # absorb D_cap + D_H
assert 1-z<a
assert 6-K0-6*z<0 # increasing Gamma uniformly for t>=z and K>=K0
print('B, Delta, X upper',float(B[0]),float(Delta[1]),float(Xup))

def gamma(v):
    t=z+v;return Q(12)/(t*(6-K-3*t))
def floor(x): return x.numerator//x.denominator

def gain_lower(c,d,n=2000):
    # nonnegative weight f(v)=v(a+d-v) on [0,d], ad on [d,.08]
    # integrate f exactly per cell, multiply by left Gamma (increasing), round DOWN.
    T=10**15
    s=0
    for lo,hi,fun in [(Q(0),d,lambda x:(a+d)*x*x/2-x**3/3),(d,1-z,lambda x:a*d*x)]:
        for i in range(n):
            l=lo+(hi-lo)*Q(i,n);r=lo+(hi-lo)*Q(i+1,n)
            s+=floor(T*gamma(l)*(fun(r)-fun(l)))
    return d*(h-c-a*(1-b))+Q(s,T)

# choose rational d independently of formal optimality; table certified below.
rows=[('.057','.0726','.0017180'),('.060','.0721','.0022408'),('.065','.0713','.0031155'),
      ('.080','.0688','.0057647'),('.100','.0655','.0093550'),('.150','.0572','.0186215'),
      ('.200','.0489','.0283017'),('.250','.0407','.0383947')]
for cs,ds,vs in rows:
    c,d,claim=map(Q,(cs,ds,vs));assert Q(0)<c<=h/2 and Q(0)<=d<=1-z
    v=B[0]-h*h-(h-c)*(a-h)+gain_lower(c,d)
    assert v>claim>c*c/2,(cs,float(v),vs)
    print('c,d',cs,ds,'V lower',float(v),'ordinary',float(c*c/2),'excess fraction',float(v/(c*c/2)-1))
    if c==h/2: assert Xup-v<Q('.01072')

# Pointwise algebra on rational exponent configurations.
rng=Random(26101)
checks=0
for _ in range(16000):
    xs=[Q(rng.randrange(1,51),100) for _ in range(rng.randrange(9))]
    if sum(xs)>K1: continue
    c=Q(rng.randrange(1,26),100)
    X=C=V=Q(0)
    for i,x in enumerate(xs):
        for y in xs[i+1:]:
            if x+y>h:
                X+=x*y;C+=x*y*((x>c)+(y>c));V+=x*y*(min(x,y)<=c)
    assert 2*X-C==V
    checks+=1
print('angular synthetic row checks',checks)

# Finite rational measures: arbitrary row mark loads M<=w, actual singleton submeasure of reference.
# The core layer-cake/square compensation uses only these hypotheses and nonnegative multi correction.
mc=0
for _ in range(1800):
    K=K0+(K1-K0)*Q(rng.randrange(101),100);a=K-z;d=Q(rng.randrange(81),1000)
    wv=[];allmarks=[];kinds=[];ts=[];gamma_ref=[]
    for i in range(12):
        j=rng.randrange(3);kinds.append(j)
        if j==0:t=Q(0);w=K
        elif j==1:t=Q(rng.randrange(501,1001),1000);w=K-t
        else:t=1+(K-1)*Q(rng.randrange(1001),1000);w=K-t
        wv.append(w);ts.append(t);allmarks.append(w*Q(rng.randrange(101),100))
        if j==1 and t>=z:gamma_ref.append((t,Q(1,12)))
    for i in range(5):gamma_ref.append((z+(1-z)*Q(rng.randrange(1,1001),1000),Q(rng.randrange(20),100)))
    b=Q(kinds.count(2),12);mbar=sum(allmarks)/12
    Btest=(1-b)*a*a+sum(w*w for j,w in zip(kinds,wv) if j==2)/12-sum(m*(t-z)*(2*a-(t-z)) for t,m in gamma_ref)
    # V expression up to h² and deterministic identity (BV is not tested here).
    lhs=sum(w*w-(w-h)*m for w,m in zip(wv,allmarks))/12
    gain=d*(mbar-a*(1-b))+sum(m*(a*min(d,t-z)+(t-z)*max(Q(0),d-(t-z))) for t,m in gamma_ref)
    rhs=Btest-(a-h)*mbar+gain
    assert lhs>=rhs
    mc+=1
print('synthetic rational measures, integrated compensation checks',mc)

# Genuine finite prime divisor rows, exact cutoff tests (p^den<=P^num).
def primes(P):
    A=bytearray(b'\x01')*(P+1);A[:2]=b'\x00\x00'
    for p in range(2,isqrt(P)+1):
        if A[p]: A[p*p::p]=b'\x00'*((P-p*p)//p+1)
    return [p for p in range(2,P+1) if A[p]]
real=0
for P in [101,503,1009,3001,10007]:
    ps=primes(P)[1:];low=primes(isqrt(P))[1:];N0=2*int(P**(5/3)/2)
    for N in [N0+2*rng.randrange(500) for _ in range(9)]:
        for ell in ps:
            fs=[p for p in low if (N-ell)%p==0]
            for c in [Q('.057'),Q('.1'),Q('.25')]:
                ismarked={p:p**c.denominator>P**c.numerator for p in fs}
                X=C=V=0
                for i,p in enumerate(fs):
                    for r in fs[i+1:]:
                        if (p*r)**2>P:
                            X+=p*r;C+=p*r*(ismarked[p]+ismarked[r]);V+=p*r*(not(ismarked[p] and ismarked[r]))
                assert 2*X-C==V
                real+=1
print('genuine finite prime rows / cutoff tests',real)

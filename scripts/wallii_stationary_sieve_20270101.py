"""Exact rational band/dickman and finite integer-occupancy/arc diagnostics.
The Fourier tests are numerical smoke tests only. No asymptotic inference."""
from fractions import Fraction as F
from math import gcd, isqrt, ceil, log, pi
from cmath import exp
from random import Random

RMS = [('5/3','1.6679','.01601','.43859'),('1.6679','1.684','.01565','.43325'),('1.684','1.75','.011','.36')]
WEIL = [('5/3','1.66727','.01642','.44416'),('1.66727','1.6748','.01625','.44165'),('1.6748','1.75','.01406','.40847')]
for weil, bands in [(False,RMS),(True,WEIL)]:
    for row in bands:
        a,b,e,s=map(F,row)
        assert 0<e<1 and 0<s and a<=b
        assert s+b/3<1 and 2*s<1 and s+2-a<1 and s<a/3
        if weil: assert s/2<2*(1-e)-b
        else: assert 3*s/2+(b-1+e)/2<1 and b<2*(1-e)
        margin=a-1-2*e**2/(1-e)-8*e/s**2
        exponent=(1-2*e)/a
        assert margin>(F(1,5000) if weil else F(3,10000))
        assert exponent<=(F('.5803') if weil else F('.5808'))
        print('Weil' if weil else 'RMS',row,'margin',float(margin),'exponent',float(exponent))
R=[10**9]*31
for j in range(31,101):
    R.append(sum(R[j-29:j])//(j-1))
assert R[-1]==21640712
assert (F(R[-1],10**9)-F(1,100))/F(99,100)>F(117,10000)
print('Dickman grid:', R[-1])

rng=Random(1406)
for _ in range(1000):
    q=rng.randint(2,250)
    c=[rng.randint(0,50) for _ in range(q)]
    m=sum(c)
    b=m%q
    assert q*sum(x*x for x in c)-m*m>=b*(q-b)
print('integer occupancy: 1000 exact tests')
# Rational projected arc: W0>=1, distance from t mod d to projection of [W0/4,W0].
for _ in range(3000):
    d=rng.randint(1,150)
    w=F(rng.randint(4,10000),rng.randint(1,4))
    lo,hi=w/4,w
    def dist(t):
        if hi-lo>=d: return F(0)
        h=(lo-t)//d
        return min(max(lo-(t+k*d),F(0),(t+k*d)-hi) for k in range(h-1,h+4))
    dd=[dist(t) for t in range(d)]
    active=sum(x<=1 for x in dd)
    assert active<=min(d,ceil(hi-lo)+4)
    for l in range(1,d+1):
        if d%l==0:
            assert sum(x<=1 for t,x in enumerate(dd) if t%l==0)<=ceil((hi-lo)/l)+4 or hi-lo>=d
    for h in range(1,d+1):
        assert sum(F(h)<x<=h+1 for x in dd)<=4
print('stationary circle arc: 3000 exact tests')
# Prime-local coefficient dictionary, RMS and pointwise bound;
# use floats only for trigonometric values.
for p in [2,3,5,7,11,13,17,19,23,29,31]:
    z=[exp(2j*pi*x/p) for x in range(p)]
    for _ in range(10):
        N,k=rng.randrange(p),rng.randrange(p)
        W=[sum(z[(-k*q)%p] for q in range(p) if q*(N-j*q)%p==0) for j in range(p)]
        U=[sum(W[j]*z[(-t*j)%p] for j in range(p))/p for t in range(p)]
        for t,u in enumerate(U):
            v=(1 if t==0 else 0)+sum(z[(-k*q-t*N*pow(q,-1,p))%p] for q in range(1,p))/p
            assert abs(u-v)<1e-9
            assert abs(u)**2<=9*gcd(gcd(p,k),N)*gcd(p,t)/p+1e-8
        assert sum(abs(u)**2 for u in U)<=4*gcd(gcd(p,k),N)+1e-8
print('prime-local Fourier: 110 configurations')

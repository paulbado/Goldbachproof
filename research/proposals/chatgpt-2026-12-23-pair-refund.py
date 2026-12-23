"""Finite tests for the marked cofactor subtraction. No analytic inference."""
from fractions import Fraction as F
from math import log, prod
from functools import lru_cache
from collections import Counter
from random import Random
assert __debug__
@lru_cache(None)
def bases(n):
    a=[]
    k=2
    while k*k<=n:
        if n%k==0:
            a.append(k)
            while n%k==0:n//=k
        k+=1
    if n>1:a.append(n)
    return a

def weight(n,m,low,high):
    # Original n, remaining m. Use actual logarithmic denominators.
    if n//m>=low:return 1.
    return sum(log(p)/log(m)*weight(n,m//p,low,high)
               for p in bases(m) if p<=high)
cnt=Counter()
for n in range(128,30128):
    low=int(n**.18)+1
    high=n//low
    assert low*low<=high
    s=weight(n,n,low,high)
    assert 0<=s<=1+1e-12
    if max(bases(n))>high:
        assert s==0
        cnt['excluded']+=1
    elif prod(bases(n))==n:
        assert abs(s-1)<1e-12
        cnt['full']+=1
    else:cnt['partial allowed']+=1
print('pointwise tests',cnt)
A=F(2,7)
h=F(1,7)
assert h**2/(4*A)==F(1,56)
assert 14*F(21,25)*h**4/(432*A*A)==F(1,7200)
rng=Random(90123)
# Exponents scaled by 21 million
D=21000000
peak=0
for _ in range(50000):
    v=rng.randrange(14000001,15000001)
    b=rng.randrange((3*v-2*D+2)//3)
    a=rng.randint(b,(3*v-2*D-b-1)//2)
    t,u=v-a,v-b
    B=D+v-t-u
    l,H=v-u,D-t
    assert H==B-l and 2*l<H and 3*t+3*u>4*D
    assert 2*t+u>2*D and t<=u
    # Both anchor intervals cover the full mark interval
    x=rng.randint(l,H)
    assert v<=t+x<=D or v<=u+x<=D
    assert 56*b*(3*v-2*D-2*a-b)<=(D-v+a)**2
    peak=max(peak,4*D/(D-v)*(1+log((t+u-D)/H)*log(B/H)))
print('50000 cells, largest sampled density coefficient',peak)
# Check truncated analytic overshoot at several ratios by ordinary quadrature.
for r in [.0001,.01,.04,.07,1/9]:
    n=20000
    lost=r
    for j in range(n):
        s=(j+.5)*r/n
        lost+=(r-s)/(1-s)**2*r/n
    assert abs(lost+log(1-r))<1e-10
print('five overshoot tests')
def upper(x):
    return sum((-1)**(i-1)*x**i/i for i in range(1,10))
assert 14*(1+(upper(F(1,4))+3*upper(F(1,14)))**2/12)<F(14216,1000)

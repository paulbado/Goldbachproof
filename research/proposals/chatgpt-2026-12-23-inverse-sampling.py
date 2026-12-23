"""Exact checks for the inverse-sampling and occupancy proof. Python stdlib."""
from fractions import Fraction as F
from math import log, gcd, isqrt
from random import Random
from collections import Counter
assert __debug__

def log_upper(x):
    assert x>=1
    y=(x-1)/(x+1)
    return 2*sum(y**k/k for k in range(1,20,2))+2*y**21/(21*(1-y*y))

K=F(5,3)
m=F(661,1000)
eps=F(1,10000)
a=(1+m)/2-eps
assert 2*a<1+m
# Keep the two feasibility constraints even for the band below K/2.
s=F(32,100)
l=m/2-eps
b=1+s-m/2
def lam(t):return min(l+1-t,s-eps+2-2*t)
for t in [K/2,b,F(1)]:
    assert 0<lam(t)<F(1,2) and 2*t+2*lam(t)-m<2 and 2*t+lam(t)-s<2
light=a+2*(K/2-a)/lam(K/2)+2*log_upper(lam(K/2)/lam(b))+log_upper(lam(b)/lam(F(1)))
print('light upper',float(light))
# Dyadic occupancies give a continuous c. Use the worse endpoint separately
# in each bound. The switch points move with c, so bound the level pointwise.
costs=[]
for j in range(3200):
    lo,hi=F(j,10000),F(j+1,10000)
    d=8 if hi<=F(8,100) else 5 if hi<=F(13,100) else 3 if hi<=F(21,100) else 2
    z=min(F(425,1000),F(1,3)+lo*(1-F(1,2*d))-3*eps)
    r=m-hi
    for c in [lo,hi]:
        f=m-c/(2*d)
        assert d*c<K-1 and c+z+1-K<c/(2*d)
        assert z<f and m-c<=f and 2*z<2-K+f and z+m-c<2-K+f
        assert z+a>1 and z+1<K
    def Z(t):return F(4,3)+3*r-3*t-3*eps
    v=max(a,F(5,18)+r-eps)
    w=max(a,F(4,9)+r-z/3-eps)
    assert a<=v<=w<1
    if w>a:
        assert r>=F(51,100) and Z(w)==z and z<=Z(v)<=F(1,2)
        delta=F(2,3)-r+eps/2
        for t,z0 in [(v,Z(v)),(w,z)]:
            assert 0<3*delta<2*(K-z0-t)-(t-z0) and 2*delta<t-z0
            assert 1+K-delta-r<2
        if v>a: assert Z(v)==F(1,2)
    cost=a+4*(v-a)+(F(2,3)*log_upper(Z(v)/z) if w>a else 0)+2*(1-w)/z
    costs.append(cost)
print('dense upper',float(max(costs)), 'cell',costs.index(max(costs)))
assert max([light]+costs)<K*(1-F(35,10000))

# Finite checks of the inverse change of variable and the moving
# coefficient energy. These are not tests of asymptotic big-O constants.
from cmath import exp, pi
rng=Random(123661)
inverse=energy=0
for _ in range(160):
    P=rng.choice([101,251,503,997,2027,5003])
    Q=int(P**rng.uniform(.83,.99))
    n=int(P**(5/3)*rng.uniform(.5,.98))
    U=rng.randint(3,int(P**.49))
    b0=rng.randrange(U,2*U)
    c0=rng.randrange(b0)
    h=max(1,round(U*Q/P))
    alpha=F(rng.randrange(100),100)
    for q in range(Q+(c0-Q)%b0,2*Q+1,b0):
        x=F(n,b0*q)
        j=round(x-alpha)
        if abs(x-alpha-j)>F(1,4*h) or x<1:
            continue
        g=F(n,b0*b0)/(alpha+j)-F(c0,b0)
        assert abs(g-(q-c0)//b0)<=F(Q*Q,n*h)*2
        inverse+=1
    offsets=rng.sample(range(P),rng.randint(4,40))
    shift=rng.random()/P
    lhs=rhs=0.
    for b1 in range(U,2*U):
        # k=1, inversion permutes units.
        weights=[exp(2j*pi*x*shift*U/b1) for x in offsets]
        lhs+=sum(abs(sum(w*exp(-2j*pi*((j*x)%b1)/b1) for x,w in zip(offsets,weights)))**2
                 for j in range(b1) if gcd(j,b1)==1)
        rhs+=b1*sum(v*v for v in Counter(x%b1 for x in offsets).values())
        energy+=1
    assert lhs<=rhs*(1+1e-10)
assert inverse>0
print("inverse hits",inverse,"moving moduli",energy)

# Select the worst ceil(P^.661) heights after computing all V.
def sieve(N):
    ok=bytearray([1])*(N+1)
    ok[:2]=bytes(2)
    for p in range(2,isqrt(N)+1):
        if ok[p]: ok[p*p::p]=bytes((N-p*p)//p+1)
    return [i for i in range(2,N+1) if ok[i]]
tested=0
results=[]
for P in [29,47,79,101,149,223,293,397,503,673,809,997]:
    x=round(P**(5/3))
    while x**3<P**5:x+=1
    y=round(2*P**(5/3))
    while y**3>8*P**5:y-=1
    M=round(P**.661)
    while M**1000<P**661:M+=1
    assert (x-1)**3<P**5<=x**3 and y**3<=8*P**5<(y+1)**3 and (M-1)**1000<P**661
    primes=sieve(y)
    labels=[p for p in primes if 2<p<=P]
    good=bytearray(y+1)
    for p in primes:
        if p>P:good[p::p]=bytes([1])*(y//p)
    V=sorted(sum(good[n-l] for l in labels) for n in range(x+x%2,y+1,2))
    tested+=len(V)
    results.append((sum(V[:M])*log(P)/(P*M),P))
print("heights",tested,"worst normalized mean and P",min(results))

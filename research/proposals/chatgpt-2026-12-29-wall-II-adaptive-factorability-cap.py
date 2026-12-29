"""Exact rational enclosure of the optimistic adaptive factorability cap.
No analytic prime-distribution estimate is numerically certified here."""
from fractions import Fraction as F
from math import gcd

K=F(42,25)
Theta=F(5,8)
beta=F(1,2)
alpha,S=F('1.295'),F('1.414')
lo,hi=K-S,K-alpha
step=F(1,10000)
SCALE=10**12

def logs(r,n=18):
    assert r>=1
    z=(r-1)/(r+1)
    l=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    h=l+2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return l,h

def c(w):
    return max(Theta/3,Theta-w,(3*w-beta)/2)

def cell(a,b):
    assert a<b
    Bmin,Bmax=2/(Theta-a),2/(Theta-b)
    if b<=Theta/2:
        amin,amax=2/b,2/a
        rmin,rmax=3*a/Theta,3*b/Theta
    else:
        assert a>=Theta/2
        # convex piecewise-linear c(w), extrema exact on cells
        cmax=max(c(a),c(b))
        cmin=min([c(a),c(b)]+[c(F(7,20))] if a<=F(7,20)<=b else [c(a),c(b)])
        amin,amax=2/(beta-a),2/(beta-b)
        rmin,rmax=max(F(1),a/cmax),b/cmin
    pmin,pmax=logs(rmin)[0],logs(rmax)[1]
    # The actual multiplier p is nonnegative, regardless of sign of
    # the independent lower bound for the positive fallback increment.
    Umin=Bmin+pmin*max(F(0),amin-Bmax)
    Umax=Bmax+pmax*max(F(0),amax-Bmin)
    return Umin,Umax

def floor(f):return f.numerator//f.denominator
def ceil(f):return -floor(-f)
mlo=mhi=tlo=thi=0
a=lo
n=0
while a<hi:
    b=min(a+step,hi)
    if a<Theta/2<b:b=Theta/2
    L,U=cell(a,b)
    assert 0<L<=U
    mlo+=floor(SCALE*(b-a)*L)
    mhi+=ceil(SCALE*(b-a)*U)
    tlo+=floor(SCALE*(b-a)*(K-b)*L)
    thi+=ceil(SCALE*(b-a)*(K-a)*U)
    n+=1
    a=b
mlo,mhi,tlo,thi=(F(x,SCALE) for x in (mlo,mhi,tlo,thi))
print("cells",n)
print("mass exact interval", mlo,mhi, tuple(map(float,(mlo,mhi))))
print("weighted exact interval",tlo,thi,tuple(map(float,(tlo,thi))))
assert mhi<1
assert tlo>F(7,6)
assert tlo-F(7,6)>F('0.038')
assert mlo>F('.89')
# Explicit exact high-w dyadic witness at theta=5/8, no primality
# needed for scale parameter in the elementary coefficient argument;
# P chosen prime and trial-division-tested here.
def prime(n):
    return n>=2 and all(n%d for d in range(2, __import__('math').isqrt(n)+1))
P=1000000000039
assert prime(P)
# w≈.36, t≈.31; tau=.625. v=prime p0 times a small R.
p0=5303
R=5
v=p0*R
V=20000
# Actually v≈P^.369, p0≈P^.310; z≈P^.128.
assert prime(p0)
def zcut(v):
    low,high=0,1
    while (v*high*high)**8<=P**5: high*=2
    while high-low>1:
        z=(high+low)//2
        if (v*z*z)**8<=P**5:low=z
        else:high=z
    return low
z=zcut(v)
p,q=23,29
assert prime(p) and prime(q) and z<2*p and p<q<=z
assert V<v<=2*V and p0**24>P**5
assert (v*p*q)**2>P and (v*p*q)**8<=P**5
assert p0>2*z and 2*R<z and R*p*q<V and p*q<2*V
k=v*p*q
def divisors_from_factors(ds):
    out=[1]
    for p in ds:out += [x*p for x in out]
    return out
assert [x for x in divisors_from_factors([p0,R,p,q]) if V<x<=2*V]==[v]
N=7*2**64
assert P**5<=N**3 and N**25<=P**42
assert gcd(v*p*q,N)==1
# Exact Selberg prime weights for the example, d squarefree and coprime to N.
def fact(n):
    out=[]
    for p in range(2,n+1):
        while n%p==0:out.append(p); n//=p
        if n==1:break
    return out
def g(p):return F(0) if N%p==0 else F(1,p-1 if v%p==0 else p-2)
def G(lim,avoid=1):
    out=F(0)
    for d in range(1,lim+1):
        fac=fact(d)
        if len(fac)!=len(set(fac)) or gcd(avoid,d)>1:continue
        a=F(1)
        for r in fac:a*=g(r)
        out+=a
    return out
lp=-(1+g(p))*G(z//p,p)/G(z)
lq=-(1+g(q))*G(z//q,q)/G(z)
assert p*q>z and 2*lp*lq>0
print("explicit high-w example",P,V,v,p0,R,p,q,z,k)
print("positive coefficient",2*lp*lq,float(2*lp*lq))
# Search for violations of the complementary divisor argument on a range
# of concrete reduced moduli, using exact integer geometric hypotheses.
from random import Random
rng=Random(20261229)
primes=[a for a in range(211,10000) if prime(a)]
tests=0
for j in range(1200):
    p0=rng.choice(primes)
    R=rng.choice([3,5,9,11,13,15])
    v=p0*R; V=4*v//5
    if not (v**16>=P**5 and v**200<=P**77 and gcd(v,N)==1):continue
    z=zcut(v)
    ps=[a for a in range(z//2+1,z+1) if prime(a) and gcd(a,N*v)==1]
    if len(ps)<2:continue
    p,q=rng.sample(ps,2)
    if not (p0**24>P**5 and p0>2*z and 2*R<z and R*p*q<V and p0*min(p,q)>2*V):continue
    k=v*p*q
    assert V<v<=2*V and p*q>z
    if not (k*k>P and k**8<=P**5):continue
    assert {x for x in divisors_from_factors([p0]+fact(R)+[p,q]) if V<x<=2*V}=={v}
    lp=-(1+g(p))*G(z//p,p)/G(z)
    lq=-(1+g(q))*G(z//q,q)/G(z)
    assert 2*lp*lq>0
    tests+=1
print("additional exact geometric tests (not necessarily distinct)",tests)
assert tests>100

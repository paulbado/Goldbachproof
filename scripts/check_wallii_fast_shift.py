from random import Random
from fractions import Fraction as F
from math import gcd
rng=Random(1506)
for _ in range(6000):
    u=rng.randrange(1,10**9); S=rng.randrange(1,10**5); n=rng.randrange(10**30)
    k,b=divmod(n//u,S); c=n%u
    assert n==u*S*k+u*b+c and 0<=u*b+c<u*S
    nu=rng.randrange(-10**16,10**16); r=F(c,u); k=nu*r//1
    theta=nu*r-k; rs=nu*r/S%1
    assert k%S==int(S*rs) and theta==S*rs%1
    z=(rng.randrange(-10**16,10**16),rng.randrange(-10**8,10**8))
    w=(rng.randrange(-10**16,10**16),rng.randrange(-10**8,10**8))
    sh=lambda z:(z[0]-k*z[1],z[1])
    det=lambda z,w:z[0]*w[1]-z[1]*w[0]
    assert det(sh(z),sh(w))==det(z,w)
    assert sh(z)[0]-theta*z[1]==z[0]-nu*r*z[1]
    x=rng.randrange(-10000,10000)
    assert (x-int(x>=1))**2<=x*(x-1)
print('6000 exact tests: shear, fast coordinate, clipping')
tests=0
for S in (1,2,3,5,6,10,15,30):
    for u in range(2,31):
        for v0x in range(1,9):
            if gcd(u,v0x)!=1:continue
            c0x=(-pow(v0x,-1,u))%u
            d0x=(1+c0x*v0x)//u
            c0,v0,d0=c0x%S,v0x%S,d0x%S
            count=sum((c*v-(u*d0-1))%(u*S)==0 for c in range(c0,u*S,S) for v in range(v0,u*S,S))
            predicted=sum(gcd(c,u)==1 for c in range(c0,u*S,S))
            assert count==predicted
            tests+=1
print(tests,'exact CRT counts')
for x in (F(1,4),F(9,31)):
    cap=2*(x+x**3/(3*(1-x*x)))
    print('log cap',cap,'tail density',1-cap,'height fraction',(1-cap-F(1,3))/F(2,3))
# Sieve candidate: exact rational sufficient log majorant and derivative bound.
c=F(807243,5000000); kap=delta=F(1,10**10); lo=F(19,300); hi=F(1,6)
def ratio(w): return 5*c*w/(6*(w-kap))
def cap(w):
    r=ratio(w)
    return (1+2*delta)*F(24,5)*(sum(r**j/j for j in range(1,12))+r**12/(1-r))
assert cap(hi)<F(693574557030,10**12)
assert F(2,3)+c/6-cap(hi)>F(20963,10**11)
deriv=(1+2*delta)*F(24,5)*5*c*kap/(6*(lo-kap)**2*(1-ratio(lo)))
assert deriv<F(186030,10**13)
assert F(2,3)+c/6-cap(hi)-F(1,10**7)>F(10963,10**11)
print('exact short-AP log/derivative candidate certificate passed')

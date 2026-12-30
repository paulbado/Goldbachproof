"""Exact checks for double-mark factorable correction and general moment audit.
The analytic bounds are NOT formally verified by this script."""
from fractions import Fraction as F
from math import gcd, lcm, prod
from itertools import product, combinations
from functools import lru_cache
from random import Random

def log_unit(x):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    s=F(0); p=t
    for k in range(12):
        s+=2*p/(2*k+1); p*=t*t
    return s,s+2*p/(25*(1-t*t))
LOG2=log_unit(F(2))
@lru_cache(maxsize=100000)
def log_bounds(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2;k+=1
    a,b=log_unit(x)
    return a+k*LOG2[0],b+k*LOG2[1]

scale=10**12
def down(x): return F(x.numerator*scale//x.denominator,scale)
def cutoff(t):
    return F(2,7)*(max((14-F('1.667')-10*t)/14,1-F('1.667')/6-t/2)-F('.0005'))
a0=F('.5001');dt=F('.0005')
v0=F('.1501');dv=F('.00125')
W=list(map(F,['.29','.31','.33','.35','.37','.39','.41','.43','.45']))
assert cutoff(a0)<v0
lower=F(0);cells=0
# For every retained cell all level/height bounds are simultaneous at its corners.
for i in range(110):
    a=a0+i*dt;b=a+dt
    mu=2-3*b-F('.001');nu=a/2-F('.001')
    assert mu>0 and nu>0
    for j in range(79):
        v=v0+j*dv;V=v+dv;z=V+F('.0001')
        D=mu+nu-V
        if not (V<nu and 2*z<D<4*z): continue
        assert v>cutoff(a) and z>V and D-z<3*z
        assert V<=F('.24885') and b<=F('.5551')
        # Actual remainder exponents fit k=2, sigma=.0005, throughout the t-cell.
        assert mu<=2-3*b-F('.0005') and nu<a/2
        h=1-v
        main=2/D*log_bounds(D/z-1)[0]
        best=F(0)
        for w in W:
            eta=3-h/w
            if not (z<w<min(mu,D) and eta>0): continue
            # coefficient of second log in I is negative
            I=2/D*log_bounds(w/z)[1]+2*(1/D-1/w)*log_bounds((D-z)/(D-w))[0]
            best=max(best,down(main-I/eta))
        if best>0:
            lower+=down(dt*best*log_bounds(V/v)[0])
            cells+=1
assert lower>F('.007')
print("Certified C_low^least/P >",float(lower),"positive cells:",cells)

def mobius(d):
    p=2;s=1
    while p*p<=d:
        if d%p==0:
            d//=p;s=-s
            if d%p==0:return 0
            while d%p==0:d//=p
        p+=1
    return -s if d>1 else s

def divisors(n): return [d for d in range(1,n+1) if n%d==0]
# True edge Möbius indicator (all denominator choices incl partial gcd).
count=0
for ns in product(range(2,10),repeat=4):
    G=[gcd(ns[i],ns[j]) for i,j in combinations(range(4),2)]
    expanded=prod(sum(mobius(d) for d in divisors(g)) for g in G)
    assert expanded==int(all(g==1 for g in G))
    count+=1
print("General collision Möbius indicators:",count)

# Reduced-fraction contraction exact identity, including nontrivial common factors
# and nonunit x (gcd(x,q) may be >1).
count=0
for q in [8,9,10,11,13,15,16,17,21,25]:
    for n in range(2,100):
        if gcd(n,q)>1: continue
        for r in divisors(n):
            m=n//r
            if m<1:continue
            for h in range(1,18):
                lhs=int(gcd(h,n)==1)
                rhs=sum(mobius(f) for f in divisors(r) if h%f==0 and gcd(m,f)==1 and gcd(h//f,m)==1)
                assert lhs==rhs
                for f in divisors(r):
                    if h%f:continue
                    l=h//f;x=q//2
                    assert (x*h*pow(n,-1,q)-x*f*pow(r,-1,q)*l*pow(m,-1,q))%q==0
                count+=1
print("Contraction / inverse phase identities:",count)

# Scale inequality B'_j <= r^(-j) B_j; exact randomized rational tests.
rng=Random(7216)
def B(j,R,H,Z,Q,T):
    return (Z*R)**j*(Q+R**j+H*R**(2*j)/(Z*Q*T))
count=0
for _ in range(30000):
    R=F(rng.randrange(1,1000),rng.randrange(1,10))
    H=F(rng.randrange(1,1000),rng.randrange(1,10))
    if min(R,H)<1:continue
    Z=F(rng.randrange(1,int(min(R,H))+1))
    r=rng.randrange(1,int(R/Z)+1)
    f=rng.choice(divisors(r))
    if f>H:continue
    R1=R/r;H1=H/f;Z1=max(F(1),Z/f)
    assert 1<=Z1<=min(R1,H1) and H1/Z1<=H/Z and Z1<=Z
    Q=F(rng.randrange(1,100),2);T=F(rng.randrange(1,100))
    for j in [1,2,3,4]:
        assert B(j,R1,H1,Z1,Q,T)*r**j<=B(j,R,H,Z,Q,T)
        count+=1
print("Exact bootstrap scale comparisons:",count)

# Finite double grouping identity with non-squarefree products, common coefficients,
# and actual odd remainder (q coprime or not to a divisor).
def remainder(q,a,X,d):
    if gcd(q,d)>1:return F(0)
    c=sum(1 for l in range(d,X+1,d) if l%q==a)
    return F(c)-F(X,q*d)
def odd_rem(q,a,X,d):
    # main term counts odd multiples using real cutoff X/2
    if gcd(q,d)>1 or d%2==0:return F(0)
    c=sum(1 for l in range(d,X+1,2*d) if l%q==a)
    return F(c)-F(X,2*q*d)
N=127
count=0
for q in [11,13,17,19]:
    for a in range(1,q):
        alpha={1:F(1),3:F(-1),5:F(1,2),9:F(1,3)}
        beta={1:F(1),3:F(2,3),5:F(-1),7:F(1,3)}
        marks=[3,5,7];rweights={5:F(2,3),7:F(1,2),11:F(1,3)}
        outer={};inner={}
        for r,w in rweights.items():
            for d,c in alpha.items():outer[r*d]=outer.get(r*d,0)+w*c
        for p in marks:
            for e,c in beta.items():inner[p*e]=inner.get(p*e,0)+c
        lhs=sum(w*c*dcoef*odd_rem(q,a,N,r*p*d*e)
                for r,w in rweights.items() for d,c in alpha.items()
                for p in marks for e,dcoef in beta.items())
        rhs=sum(c*dcoef*odd_rem(q,a,N,m*n)
                for m,c in outer.items() for n,dcoef in inner.items())
        assert lhs==rhs
        count+=1
print("Signed double-mark grouping identities:",count)

# Explicit small-prime threshold algebra: no uncontrolled Y^epsilon at the same order.
# exp(1/8) - 1 < 1/4 by geometric domination of the exponential series.
assert F(1,1)/(1-F(1,8))-1<F(1,4)
print("Small-prime contraction constant certified")

# Same C(N), improved conditional upper budget from all admissible moment orders.
# Integrand log(1+x)/(2+x) is increasing for x in [0,2].
# Certified cumulative rectangular integrals using fixed-point lower/upper sums.
def up(x):return -down(-x)
dx=F(1,1000)
left=[F(0)];right=[F(0)]
for i in range(2000):
    x=i*dx;y=x+dx
    left.append(left[-1]+down(dx*log_bounds(1+x)[0]/(2+x)))
    right.append(right[-1]+up(dx*log_bounds(1+y)[1]/(2+y)))
def linF(s,upper):
    assert 3<=s<=5 and ((s-3)/dx).denominator==1
    j=int((s-3)/dx)
    return 2*(1+(right[j] if upper else left[j]))/s
f35=linF(F('3.5'),False)
gain=F(0);used=set()
for i in range(300):
    a=a0+i*dt;b=a+dt
    u=cutoff(a)
    # Fixed splits at adverse endpoints; sigma=.0005.
    candidates=[((k-(k+1)*b)/(k-1)-F('.0005')+a/k-F('.0005'),k)
                for k in range(2,10) if (k-(k+1)*b)/(k-1)>F('.0005')]
    D,k=max(candidates)
    s=min(F(5),F((D/u*100).numerator//(D/u*100).denominator,100))
    if s<=F('3.5'):continue
    assert D>=s*u and u>=cutoff(b)
    diff=f35-linF(s,True)
    if diff>0:
        gain+=down(dt*diff/u)
        used.add(k)
assert gain>F('.026')
assert F('3.098226')-gain<F('3.073')
assert F('3.073')-F('1.907')<F(7,6)
print("Same-cutoff conditional upper budget gain >",float(gain),"orders:", sorted(used))

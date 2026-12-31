from fractions import Fraction as Q
from math import factorial,log,ceil,prod
import random

# Rational certificates for all integral bounds.
def log_bounds(x,n=20):
    if x<1:
        lo,hi=log_bounds(1/x,n);return -hi,-lo
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    hi=lo+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
    return lo,hi
def exp_neg_lower(x,n=13):
    assert n%2==1 and 0<=x<=1
    return sum(((-x)**j/factorial(j) for j in range(n+1)),Q(0))

K0=Q(5,3); K1=Q('1.68'); h=Q(1,2); u=Q('.072'); z=Q('.9241'); B=Q('.31')
# Riemann bound on C_H(t)/t (positive increasing here), exact integration of (t-z).
def G_upper(K,n=600):
    out=Q(0)
    for j in range(1,n+1):
        l=z+(1-z)*(j-1)/n
        r=z+(1-z)*j/n
        out+=12/(r*(5-K-2*r))*((r-z)**2-(l-z)**2)/2
    return out
G=G_upper(K0)
M=2*u-2*(h-u)*log_bounds(h/(h-u))[0]
Delta=z*(1-B)+(K0-u)*B+M+G-(K0-h)
assert Delta<Q('.001853')
Gder=12*(1-z)**2/(2*z*(5-K1-2)**2)
assert Gder<Q('.022')
assert Delta+(B-1+Gder)*(Q('1.67')-K0)<0
nu=2*log_bounds(Q('.499')/Q('.46'))[0]*log_bounds(Q(2))[0]
assert nu-Delta/(u-Q('.04'))>Q('.054')
A=Q('.59'); c=Q('.251')
U=2*(A*log_bounds(2*A)[1]+(1-A)*log_bounds(2*(1-A))[1])
assert (3*A-Q('1.67'))*c+c/2-1+exp_neg_lower(c/2)>U
Csmall=2*log_bounds(h/(h-Q('.0004')))[1]
assert Q('.306')-c-Delta/min(Q('.125')-u,Q('.975')-z)-Csmall>Q('.0169')
print('rational bounds:', float(G), float(M), float(Delta), float(nu-Delta/(u-Q('.04'))),
      float(Q('.306')-c-Delta/min(Q('.125')-u,Q('.975')-z)-Csmall))

# Actual finite rows: only pointwise identities/geometry, not asymptotic estimates.
def primes(n):
    s=bytearray(b'\x01')*(n+1);s[:2]=b'\x00\x00'
    for p in range(2,int(n**.5)+1):
        if s[p]: s[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]
rng=random.Random(121)
total=0
for P in (101,503,1009,2003):
    ps=primes(P); highs=[p for p in ps if p*p>P]
    low=ceil(P**(5/3)/2); high=int(P**1.68/2)
    for _ in range(30):
        N=2*rng.randint(low,high);K=log(N,P)
        for ell in ps[1:]:
            qs=[p for p in highs if (N-ell)%p==0]
            if not qs:continue
            ts=[log(p,P) for p in qs];S=sum(ts);v=(N-ell)//prod(qs);w=log(v,P)
            a=len(ts)==1;b=len(ts)>=2
            if a: assert abs(S-(float(z)+max(0,S-float(z))-max(0,float(z)-S)))<1e-12
            if b:
                assert abs(S-(K-float(u)+max(0,float(u)-w)-max(0,w-float(u))+log(1-ell/N,P)))<1e-12
                if len(ts)==2 and .0004<=w<=.125 and max(ts)<=.975:
                    # For finite P the lower s relation includes log_P(1-ell/N).
                    assert min(ts)>=K-.125-.975+log(1-ell/N,P)-1e-12
                if .001<=w<=.04:
                    dominant=[p for p in ps if v%p==0 and p*p>v]
                    assert len(dominant)<=1
                    if dominant: assert dominant[0]*dominant[0]<=P
            if len(ts)==3: assert sum(max(0,.59-t) for t in ts)+1e-12>=3*.59-K+w
            total+=1
print('verified finite occupied rows',total)

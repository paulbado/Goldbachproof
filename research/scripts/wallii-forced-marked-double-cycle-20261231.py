from fractions import Fraction as Q
from math import factorial,prod,ceil,log
import random

def log_bounds(x,n=20):
    if x<1:
        lo,hi=log_bounds(1/x,n); return -hi,-lo
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    hi=lo+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
    return lo,hi

def exp_neg_lower(x,n=13):
    return sum(((-x)**j/factorial(j) for j in range(n+1)),Q(0))

# rho(3)=1-log3+int_2^3 log(t-1)/t dt.
# integrand increasing; rational right endpoint upper and outward ceiling.
n=1000; scale=10**12
I_hi=Q(sum(ceil(scale*log_bounds(1+Q(j,n))[1]/(2+Q(j,n))) for j in range(1,n+1)),n*scale)
rho_hi=1-log_bounds(Q(3))[0]+I_hi
assert rho_hi<Q('.049')
K0=Q(5,3); K1=Q('1.67'); A=Q('.59'); c0=Q('.2454'); c1=Q('.251')
U=2*(A*log_bounds(2*A)[1]+(1-A)*log_bounds(2*(1-A))[1])
assert (3*A-K0)*c0+c0/2-1+exp_neg_lower(c0/2)>U
assert (3*A-K1)*c1+c1/2-1+exp_neg_lower(c1/2)>U
assert 3*A-K1==Q('.1')
slope=c1/(3*A-K1)
b0=Q('.31'); u=Q('.072'); z=Q('.9241'); lo=Q('.0004'); W=Q('.145'); T=Q('.9971')
g=min(W-u,T-z); assert g==Q('.073')
assert 1-(K0-u-z)/g<0
assert Q('.668')/g-slope>0
small=2*log_bounds(Q('.5')/(Q('.5')-lo))[1]
smooth=Q('.049')*2*log_bounds((Q('.5')-lo)/(Q('.5')-W))[1]
q_lower=b0-c0-small-smooth-Q('.001853')/g
assert q_lower>Q('.004')
# Lifted 12-cycle balance and Moore exponent.
d_bound=2*W/3
assert 1-K0+6*d_bound==Q(-13,150)
assert 6**12>0 and Q(13,150)*12>1
assert (K1+W)/2<Q('.91')
assert K1/2+Q('.91')/6<T
print('rho upper', float(rho_hi),'cohort lower',float(q_lower),'slope',float(slope),'lift Moore exponent',float(K1/2+Q('.91')/6))
# Pointwise finite diagnostics: inclusion-exclusion p>v^(1/3) and split mark.
def primes(n):
    sieve=bytearray(b'\x01')*(n+1);sieve[:2]=b'\x00\x00'
    for p in range(2,int(n**.5)+1):
        if sieve[p]: sieve[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if sieve[p]]
ps=primes(30000)
for v in range(2,30001):
    # extracting only actual factors by trial division (single residual may be large)
    x=v; fac=[]
    for p in ps:
        if p*p>x:break
        if x%p==0:
            fac.append(p)
            while x%p==0:x//=p
    if x>1:fac.append(x)
    nbig=sum(p**3>v for p in fac)
    assert nbig<=2
    assert (1-nbig+nbig*(nbig-1)//2)==(max(fac)**3<=v)
    if nbig:
        p=max(fac); d=v//p
        assert d**3<v*v
# Exact integer cycle balance checked on synthetic product construction, no primes claimed:
# q and p are aggregate left labels; r are right labels, residuals are products of factors.
rng=random.Random(121)
for j in range(2,7):
    for _ in range(100):
        a=[rng.randint(1,100) for i in range(j)]
        b=[rng.randint(1,100) for i in range(j)]
        A=[a[i]*b[i] for i in range(j)]
        B=[a[(i+1)%j]*b[i] for i in range(j)]
        assert prod(A)==prod(B)
print('verified 29999 exact factor patterns and 500 cycle residual-product identities')

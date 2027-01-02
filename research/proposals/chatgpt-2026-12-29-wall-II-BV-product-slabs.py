"""Exact constants and finite tests for the BV cofactor/product-slab estimate."""
from fractions import Fraction as F
from math import gcd, log, isqrt
from random import Random

def log_bounds(x,n=24):
    assert x>=1
    z=(x-1)/(x+1)
    s=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return s,s+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def certificate():
    for K in (F(5,3), F(42,25)):
        for b,threshold in ((F(1405,1000),F(683,1000)),(F(1414,1000),F(761,1000))):
            a=F(134,100);c=K-F(1,2)
            lo,hi=log_bounds((b-c)/(a-c))
            assert 2*hi<threshold
            if K==F(5,3):
                assert 2*hi<F(712 if b>F(141,100) else 637,1000)
                assert 2*(b-a)+2*c*hi < F(1)
            print("K,a,b, count upper, log mass upper:",K,a,b,float(2*hi),float(2*(b-a)+2*c*hi))
    # Exponent cells and precise margins for actual proof at K<=1.68.
    for j in range(74):
        a=F(1340+j,1000);b=a+F(1,1000)
        upper=F(42,25)-a;lam=F(1,2)-upper-F(1,1000)
        assert upper>0 and 0<lam<F(1,2)
        assert upper+lam==F(499,1000)
        assert F(5,3)-b>F(1,4)
    print("74 exponent slabs, each with .001 level slack")

def phi(n):
    m=n;p=2
    while p*p<=n:
        if n%p==0:
            m=m//p*(p-1)
            while n%p==0:n//=p
        p+=1
    if n>1:m=m//n*(n-1)
    return m

def local():
    rng=Random(2912);count=0
    for _ in range(3000):
        N=2*rng.randrange(2,500);v=rng.randrange(1,180)
        if gcd(N,v)>1:continue
        for p in (3,5,7,11,13,17,19):
            if N%p==0:continue
            # Fraction of reduced classes mod vp mapping to N mod v
            # that also satisfy ell=N mod vp.
            den=sum(gcd(N+v*k,v*p)==1 for k in range(p))
            expected=F(1,p if v%p==0 else p-1)
            assert F(1,den)==expected==F(phi(v),phi(v*p))
            count+=1
        # Multiplicativity of f even if d shares factors with v.
        ds=[p for p in (3,5,7,11,13) if N%p]
        d=1;f=F(1)
        for p in ds:
            d*=p;f*=F(1,p if v%p==0 else p-1)
        assert f==F(phi(v),phi(v*d))
    print("local conditional density identities:",count)

def harmonic():
    # Exact local cancellation; approximate harmonic means at finite scales only.
    import sympy as sp
    primes=list(sp.primerange(3,200000))
    C2=1.
    for p in primes:C2*=1-1/(p-1)**2
    for N in (2,30,210,2310,30030,510510,223092870):
        v0=20000
        S=2*C2
        for p in sp.factorint(N):
            if p>2:S*=(p-1)/(p-2)
        acc=0.
        for v in range(v0+1,2*v0+1):
            if gcd(N,v)>1:continue
            fv=1.
            for p in sp.factorint(v):
                if p>2:fv*=(p-1)/(p-2)
            acc+=S*fv/v
        ratio=acc/log(2)
        assert abs(ratio-1)<.025
        print("harmonic local normalisation",N,ratio)
    for p in primes[:200]:
        cp=F((p-1)**2,p*(p-2))
        assert cp*F(p,p-1)==F(p-1,p-2)
        assert cp*F(p-2,p-1)==F(p-1,p)
        assert 1+F(1,p*(p-2))==cp
    print("600 exact local factor identities")
def actual():
    import sympy as sp
    rng=Random(791)
    for P in (1009,10007,50021):
        labels=list(sp.primerange(3,P+1));m=len(labels);maximum=0.
        for _ in range(10):
            N=2*int(P**(5/3)/2)+2*rng.randrange(P)
            count=0
            for ell in labels:
                qs=[q for q in sp.factorint(N-ell) if q*q>P and q<=P]
                for i,q in enumerate(qs):
                    for r in qs[i+1:]:
                        # Exact exponent tests with rational endpoints.
                        qr=q*r
                        if qr**50>=P**67 and qr**500<=P**707:count+=1
            maximum=max(maximum,count/m)
        print("finite true pair count diagnostic P, max fraction:",P,maximum)
if __name__=="__main__":
    certificate();local();harmonic();actual()

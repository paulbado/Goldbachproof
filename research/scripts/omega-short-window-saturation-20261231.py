from fractions import Fraction as F
from math import log, isqrt
import random
K=F(5,3); eta=F(1,500)
for rho in (F(67,500),F(1,5),F(1,2),F(4,5)):
    theta=(1+rho)/2
    fail=(1-theta)/(K-theta-eta)
    assert 0<fail<F(1,2)
    print('rho',rho,'fail upper',fail,float(fail),'success lower',float(1-fail))
# Exact (integer) reversal, including parity, and single-modulus discrepancy.
rng=random.Random(20261231)
for P in (101,503,1009):
    prime=[True]*(P+1)
    prime[:2]=[False,False]
    for p in range(2,isqrt(P)+1):
        if prime[p]:
            prime[p*p::p]=[False]*((P-p*p)//p+1)
    labels=[p for p in range(3,P+1,2) if prime[p]]
    for _ in range(50):
        X=rng.randrange(round(P**(5/3))+P, P*P-2*P)
        Y=rng.randrange(2, P//2)
        E=[n for n in range(X,X+Y) if n%2==0]
        a={n:rng.randrange(-10,11) for n in range(X-P,X+Y) if n%2}
        assert sum(a[N-p] for N in E for p in labels)==sum(
            val*sum(X<=n+p<X+Y for p in labels) for n,val in a.items())
        for q in labels:
            count=sum(n%q==0 for n in range(X-P,X) if n%2)
            assert abs(F(count)-F(P,2*q))<=1
print('150 exact parity/reversal and harmonic interval checks passed')

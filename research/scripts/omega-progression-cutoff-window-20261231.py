from fractions import Fraction as F
from math import gcd,isqrt
from random import Random
for rho,c,A,target in [(F(67,500),F(6,5),1,F(5207,10000)),(F(17,100),F(6,5),1,F(5313,10000)),(F(3,4),F(11,10),F(8,3),F(5125,10000)),(F(4,5),F(6,5),F(5,2),F(5618,10000))]:
    D=(F(5,3)-F(1,2)-F(1,500))/c-rho/2
    lower=1-A*(1-rho)/(2*D)
    assert D>0 and lower>target
    print(rho,c,lower,float(lower))
rng=Random(20261231)
def primes(n):
    return [i for i in range(2,n+1) if all(i%d for d in range(2,isqrt(i)+1))]
for Q in (101,307,1009):
    pl=primes(Q)
    for _ in range(50):
        d=2*rng.choice([1,2,3,4,5,7,9,11,13,17,29])
        M=rng.randrange(1,25)
        X=2*rng.randrange(Q*Q//8,Q*Q//4)
        Y=d*M
        a={n:rng.randrange(-5,6) for n in range(X-Q,X+Y)}
        labels=[p for p in pl if gcd(p,d)==1]
        lhs=sum(a[X+d*j-p] for j in range(M) for p in labels)
        rhs=sum(w*sum(X<=n+p<X+Y and (n+p-X)%d==0 for p in labels) for n,w in a.items())
        assert lhs==rhs
        phi=sum(gcd(j,d)==1 for j in range(d))
        radtau=2**sum(d%p==0 for p in primes(d))
        for q in pl:
            if gcd(q,d)!=1:continue
            ncount=sum(n%q==0 and gcd(X-n,d)==1 for n in range(X-Q,X+Y))
            assert abs(F(ncount)-F((Q+Y)*phi,q*d))<=radtau
print('150 exact progression reversals and coprime-multiple counts passed')

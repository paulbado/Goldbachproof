from fractions import Fraction as F
from math import isqrt
import random
rng=random.Random(19)
def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
for _ in range(1000):
    P=rng.randrange(5,250)
    N=2*rng.randrange(P*2,P*30)
    x=rng.randrange(3,20)
    U=rng.randrange(x,40)
    qs=[q for q in range(x,U+1) if q%2 and prime(q)]
    count=0
    for q in qs:
        us=[u for u in range(max(1,(N-P+q-1)//q),(N-3)//q+1) if u%2]
        W=[N-3-q*u for u in us]
        assert sum(w*w for w in W)<=P*P+F(P**3,6*q)
        for u,w in zip(us,W):
            n=sum(1 for Q in qs if Q>q for v in range(u+2,(N-3)//Q+1,2))
            assert n<=F(w*w,8*q*u)
            count+=n
    assert count<=F(P**3,48*(N-P))*sum((F(1,q) for q in qs),F(0))+F(P*P,8*(N-P))*len(qs)
for x,d,tau,theta in [(F('.90'),F('.181'),F('.082'),F('.222')),(F('.99'),F('.270'),F('.262'),F('.311'))]:
    assert theta-d>2*F('.02')
    assert tau+max(0,F('1.68')+theta-2*x-F('.0041'),1-x-F('.0041'))<d
print("1000 finite rectangle ceilings, all per-corner inequalities, exact two exponent margins: PASS")

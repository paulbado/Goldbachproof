"""Run with Python 3 without -O. No test certifies an asymptotic error."""
from fractions import Fraction as F
from math import ceil,log,isqrt
from collections import Counter
from random import Random
assert __debug__
def log_hi(x):
    assert x>=1
    y=(x-1)/(x+1)
    return 2*sum(y**i/i for i in range(1,20,2))+2*y**21/(21*(1-y*y))
for K in (F(7,4),F(2)):
    m=F('.35')*K
    a=(1+m)/2-F('.0001')
    z=F('.999')-F('.325')*K
    r=F('1.21')-K/2
    for c in (m-r,m):
        loss=max(c/4,(3*c-K+1)/4,c+z+1-K)
        assert z<m and 2*z<2-K+m and loss<c and z+K-c+loss<2
    assert (1-a)/2>F('.175')*(r-F('.001'))
    v=max(a,r+F('.499'))
    dense=a+4*(v-a)+2*log_hi((F('.999')+r-v)/(r-F('.001')))
    sparse=a+2*(1-a)/z
    assert max(dense,sparse)<F('.99')*K
    print(K,float(dense),float(sparse))
for s in (F(0),F(1,3)):
    K=3-3*s
    a=1-F('.511')*s
    dense=a+2*log_hi(F(1176,665))
    sparse=a+F(1022,900)
    assert max(dense,sparse)<F('.99')*K
    assert (F('1.3')-F('1.197')*s)/2<1-F('1.31')*s
    print('limit',K,float(dense),float(sparse))
for j in range(1,10001):
    s=F(j,30000)
    K=3-3*s
    m=1-F('1.02')*s
    c0=m-F('.67')*s
    d=ceil(F('1.30')*c0/s)
    z=F('.90')*s
    for c in (c0,m):
        loss=max(c/(2*d),z+(c+1-K)/d)
        assert loss<c and z+K-c+loss<=2-F('.01')*s and 2*z<2-K+m
    assert m==F('.34')*K-F('.02')
# Compare exact integer collisions with the necessary circular condition,
# including parameters for which the previous monotonicity budget fails.
rng=Random(251297)
cases=hard=hits=0
for Q in (19,41,97,197,401):
    for _ in range(100):
        U=rng.randint(1,isqrt(Q))
        P=rng.randint(Q,2*Q)
        J=ceil(F(U*Q,P))
        b=rng.randrange(U,2*U)
        X=rng.randint(P*Q,P**3//(U*U))
        bins=Counter((q%b,(J*X//(b*q))%J) for q in range(Q+1,2*Q+1))
        square=sum(v*v for v in bins.values())
        total=Q
        for j in range(1,(Q-1)//b+1):
            close=same=0
            for q in range(Q+1,2*Q+1-b*j):
                p=q+b*j
                den=q*p
                rem=X*j%den
                close+=min(rem,den-rem)*J<=den
                same+=(J*X//(b*q))%J==(J*X//(b*p))%J
            assert same<=close
            total+=2*same
        assert square==total
        cases+=1
        hard+=X>P*Q
        hits+=square
print('spacing cases, X>PQ, squared counts',cases,hard,hits)
# Exact finite witness counts in selected dyadic blocks above P squared.
total=0
for P in (19,31,43,59,79,101):
    limit=2*P**3
    prime=bytearray([1])*(limit+1)
    prime[:2]=bytes(2)
    for q in range(2,isqrt(limit)+1):
        if prime[q]:prime[q*q::q]=bytes((limit-q*q)//q+1)
    large=bytearray(limit+1)
    for q in range(P+1,limit+1):
        if prime[q]:large[q::q]=bytes([1])*(limit//q)
    labels=[q for q in range(3,P+1) if prime[q]]
    for X in (P**2,P**2*isqrt(P),P**3//2):
        V=[sum(large[n-q] for q in labels) for n in range(X+X%2,2*X+1,2)]
        # m=.34K-.02. Compute ceil(P^m) by integer comparison.
        M=1
        while M**50*P<X**17:M+=1
        avg=sum(sorted(V)[:M])/M*log(P)/P
        assert avg>.01
        total+=len(V)
        print(P,X,M,round(avg,5))
print('height-block incidences',total)

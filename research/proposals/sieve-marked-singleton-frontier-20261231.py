"""Exact six-deficit certificate and finite checks for the selected-prime sector."""
from fractions import Fraction as Q
from math import isqrt
from random import Random
def logbd(x,n=12):
    assert x>0
    if x<1:
        lo,hi=logbd(1/x,n);return -hi,-lo
    r=(x-1)/(x+1)
    lo=2*sum((r**(2*j+1)/(2*j+1) for j in range(n)),Q(0))
    return lo,lo+2*r**(2*n+1)/((2*n+1)*(1-r*r))
K0,K1=Q(5,3),Q('1.6687')
u,z,b1,delta=map(Q,('.072','.92','.31','.001333'))
T,a,g=map(Q,('.932','.38035','.012'))
assert T-z==z-K1+2*a==g
assert a-u>g and z*a/K1>g
assert K0-z-a>0 and T+2*a>K1
assert K1-T-a==Q('.35635')<a
assert K0-u-z>g
A=6-K0
F=12/A*(logbd(1/T)[0]+logbd((A-3*T)/(A-3))[0])
rlo,rhi=logbd(Q('.5')/a)
L=rlo-1+b1+F-delta/g
Ilo=logbd(1/T)[0]*rlo
Ihi=logbd(1/T)[1]*rhi
assert L>Q('.0616') and Q('.01926')<Ilo<=Ihi<Q('.01927')
assert Ihi/Q('.0616')<Q('.313')
print('selected lower',float(L),'mean interval',[float(Ilo),float(Ihi)])
# deterministic rows with arbitrary repeated factors: low marked exponents
# can never exceed residual w. Synthetic test includes j=0,1,2,3.
rng=Random(318)
for _ in range(100000):
    K=K0+(K1-K0)*Q(rng.randrange(1001),1000)
    ts=[Q(rng.randrange(5001,10001),10000) for i in range(rng.randrange(4))]
    j=len(ts);w=K-sum(ts)
    if w<0:continue
    n=rng.randrange(int(w/a)+1)
    if j>=2:assert g*n<=max(0,w-u)
    elif j==0:assert g*n<=z
    elif ts[0]>=T:assert n<=1
    else:assert g*max(n-1,0)<=max(0,z-ts[0])
print('100000 proposed synthetic row tests passed')
def primes(P):
    a=bytearray(b'\1')*(P+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(P)+1):
        if a[p]:a[p*p:P+1:p]=b'\0'*((P-p*p)//p+1)
    return [p for p in range(2,P+1) if a[p]]
def floorpow(P,k):
    lo,hi=0,P**2
    B=P**k.numerator
    while lo+1<hi:
        m=(lo+hi)//2
        if m**k.denominator<=B:lo=m
        else:hi=m
    return lo
for P in (503,1009,2003):
    ps=primes(P); qs=[q for q in ps if q**T.denominator>P**T.numerator]
    rs=[p for p in ps if p<=isqrt(P) and p**a.denominator>P**a.numerator]
    lo=floorpow(P,K0)+1;lo+=lo%2;hi=min(floorpow(P,K1),lo+500)
    M=0;S=0
    for N in range(lo,hi+1,2):
        M+=1
        for ell in ps[1:]:
            n=N-ell
            found=[(q,r,n//(q*r)) for q in qs for r in rs if n%(q*r)==0]
            assert len(found)<=1
            for q,r,d in found:
                assert d<r and n==q*r*d
                S+=1
    direct=0
    for ell in ps[1:]:
        for q in qs:
            for r in rs:
                z0=(ell+q*r)%(2*q*r)
                direct+=(hi-z0)//(2*q*r)-(lo-1-z0)//(2*q*r)
    assert S==direct
    print('P',P,'height count',M,'selected tuples',S,'exact mean',S/(M*(len(ps)-1)))

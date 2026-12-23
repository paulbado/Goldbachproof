"""Exact budget, finite Fourier counts, and witness windows."""
from math import ceil, isqrt, log
from fractions import Fraction as F
from random import Random
assert __debug__
def log_bounds(x):
    t=(x-1)/(x+1)
    assert 0<t<1
    s=2*sum(t**j/j for j in range(1,42,2))
    return s,s+2*t**43/(43*(1-t*t))
for h0,c0 in [(454,0),(455,3),(456,18),(492,529)]:
    h=F(h0,1000)
    a=(1+h)/2
    lo,hi=log_bounds(a/h)
    lower=1-F(3,5)*(a+2*hi)
    upper=1-F(3,5)*(a+2*lo)
    print(h0,float(lower),float(upper))
    if c0:assert lower>F(c0,10000)
    else:assert upper<0
def primes(P):
    return [q for q in range(2,P+1) if all(q%j for j in range(2,isqrt(q)+1))]
rng=Random(1223)
ps=primes(131)
for test in range(5000):
    q=rng.choice(ps)
    H=rng.randrange(1,800)
    D=2*rng.randrange(1,10**10)
    if D%q==0:D+=1
    counts=[0]*q
    for i in range(H):
        counts[(D*i)%q]+=1
    b=H%q
    assert q*sum(v*v for v in counts)-H*H==b*(q-b)<=q*H
# For q | D the contribution is q-1 even when b=0.
print('5000 exact nonzero-frequency energy checks')
n=0
worst=(10,)
for P in (29,47,71,101,151,211,307):
    X=round(P**(5/3))
    while X**3<P**5:X+=1
    ps=primes(P)
    sm=bytearray(2*X+1)
    sm[1]=1
    for p in ps:
        for i in range(p,2*X+1,p):sm[i]|=sm[i//p]
    base=X+X%2
    V=[sum(1-sm[N-l] for l in ps[1:]) for N in range(base,2*X,2)]
    H=ceil(P**.456)
    assert (H-1)**125<P**57<=H**125
    for d in range(1,(len(V)-1)//(H-1)+1):
        for j in range(d):
            A=V[j::d]
            if len(A)<H:continue
            z=sum(A[:H])
            for i in range(len(A)-H+1):
                if i:z+=A[i+H-1]-A[i-1]
                worst=min(worst,(z*log(P)/(P*H),P,base+2*(j+i*d),2*d,H))
                n+=1
print('windows and minimum',n,worst)

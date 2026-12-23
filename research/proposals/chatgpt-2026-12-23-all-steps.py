"""Tests for the all-step rational split, including exact zero determinants."""
from fractions import Fraction as F
from math import ceil, isqrt,log,gcd
from random import Random
from collections import Counter
rng=Random(91112)
assert __debug__
def primes(P):
    return [q for q in range(2,P+1) if all(q%j for j in range(2,isqrt(q)+1))]
counts=Counter()
for P in [101,401,2003,9001]:
    H=ceil(P**.492)
    T=ceil(P**.6)
    ps=[q for q in primes(int(P**.692)) if q>=H and q>2*P**.4]
    for _ in range(8000):
        q=rng.choice(ps)
        D=2*rng.randint(1,P**2)
        if D%q==0:continue
        y=rng.randint(1,q//H)*rng.choice([-1,1])
        r=(pow(D,-1,q)*y)%q
        x=F(r,q)
        w=x.limit_denominator(T)
        # A best approximation of the first kind need not satisfy
        # the Dirichlet bound. Choose by the second-kind criterion.
        if abs(w-x)*w.denominator*T>1:
            j=min(range(1,T+1),key=lambda i:min(i*r%q,(-i*r)%q))
            w=F(round(j*x),j)
        j=w.denominator
        k=j*r-q*w.numerator
        assert abs(k)*T<=q
        if j**5>=P**2:counts['middle']+=1;continue
        assert k and (D*k-j*y)%q==0
        if D*k!=j*y:counts['nonzero']+=1;continue
        counts['zero']+=1
def check_second(r,q,j,k):
    x=F(r,q)
    R=ceil(F(3*q,abs(k)))
    d=min(range(1,min(R,q)+1),key=lambda i:min(i*r%q,(-i*r)%q))
    w=F(round(d*x),d)
    assert abs(w-x)*w.denominator*R<=1
    assert 2*w.denominator*abs(k)>=q and w.denominator<=R
for P in [101,401,2003,9001]:
    H=ceil(P**.492)
    T=ceil(P**.6)
    for q in primes(int(P**.692)):
        if q<T:continue
        for j in range(1,int(P**.4)+1):
            D=2*j
            if D>=q:continue
            for k in range(1,q//T+1):
                if gcd(k,j)>1 or 2*k*H>q:continue
                r=(pow(j,-1,q)*k)%q
                assert D*r%q==2*k
                check_second(r,q,j,k)
                counts['designed zero']+=1
print(counts)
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
    H=ceil(P**.492)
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

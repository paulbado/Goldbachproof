"""Finite attempts to falsify identities and stronger variants, not asymptotic bounds."""
from math import pi, sqrt, log, gcd
from cmath import exp
from fractions import Fraction as F
from itertools import product
from random import Random

assert __debug__
rng=Random(2305)
primes=[p for p in range(2,5000) if all(p%d for d in range(2,1+int(sqrt(p))))]
def e(t):
    return exp(2j*pi*(t%1))

def check_arcs(P):
    Q=[q for q in primes if 2*P<q<=4*P]
    for _ in range(150):
        M=rng.randint(1,int(P**(5/3)))
        alpha=F(rng.randrange(10001),10000)
        # Select by the bound on r*alpha-h, not smallest approximation error.
        h,r=min(((round(alpha*i),i) for i in range(1,int(sqrt(M))+1)),
                key=lambda p:(abs(p[1]*alpha-p[0]),p[1]))
        assert gcd(h,r)==1 and (r*alpha-h)**2*M<=4
        b=max(r,M*abs(r*alpha-h))
        groups={}
        for q in Q:
            lo,hi=q*(alpha-F(1,M)),q*(alpha+F(1,M))
            for a in range(-(-lo//1),hi//1+1):
                if a%q==0:continue
                j=r*a-h*q
                assert 0<abs(j)<=8*P*b/M
                groups.setdefault(j,[]).append(q)
        for qs in groups.values():
            assert (max(qs)-min(qs))*b<=8*P*r
            assert len({q%r for q in qs})==1

def check_packing():
    tests=0
    for H in range(1,6):
        for w in product(range(3),repeat=2*H):
            if sum(w)*2>H:continue
            tests+=1
            assert all(2*sum(w[i:i+H])<=H for i in range(H))
            assert 4*sum((sum(w[i:i+H])-H)**2 for i in range(H))>=H**3
    return tests

def test(P):
    I=[l for l in primes if 2<l<=P]
    Q=[q for q in primes if 2*P<q<=4*P]
    mu=len(I)*sum(F(1,q) for q in Q)
    X=int(P**(5/3))
    p=I[-2]
    D=2*p
    vals=[sum(any((n-l)%q==0 for q in Q) for l in I) for n in range(2*P,X+1)]
    def w(n):return vals[n-2*P]
    for n in range(2*P,X+1):
        assert w(n)==sum((n-l)%q==0 for l in I for q in Q)
    if P<=47:
        modes=[(a,q,sum(e(-a*l/q) for l in I)/q) for q in Q for a in range(1,q)]
        for H in [1,2,3]:
            for d in [D,D+2,2*Q[0]]:
                if 2*P+(H-1)*d>X:continue
                n=rng.randint(2*P,X-(H-1)*d)
                direct=sum(w(n+i*d) for i in range(H))/H-float(mu)
                fourier=sum(c*e(n*a/q)*sum(e(i*d*a/q) for i in range(H))/H for a,q,c in modes)
                assert abs(direct-fourier)<1e-8
    gap=0
    for start in range(2*P,min(X+1,2*P+D),2):
        length=0
        for n in range(start,X+1,D):
            length=0 if w(n) else length+1
            if length>gap:gap=length; end=n
    if gap>=2:
        print('zero run P,p,first,last,length',P,p,end-(gap-1)*D,end,gap)
    for H in [1,2,3,5]:
        samples=[n for n in range(2*P,X-(H-1)*D+1,2)]
        energy=sum((sum(w(n+i*D) for i in range(H))/H-float(mu))**2 for n in samples)
        poor=0
        for start in range(2*P,min(X+1,2*P+D),2):
            for n in range(start,X-(2*H-1)*D+1,2*H*D):
                poor+=int(2*sum(w(n+i*D) for i in range(2*H))<=H*mu)
        assert poor*H*float(mu)**2/4<=energy+1e-9
    return len(vals)

print('abstract poor windows',check_packing())
for P in [11,17,31,47,97,211,401]:check_arcs(P)
print('arc tests',7*150)
print('heights',sum(test(P) for P in [11,17,31,47,59,83,101,127,157,197,241,281]))

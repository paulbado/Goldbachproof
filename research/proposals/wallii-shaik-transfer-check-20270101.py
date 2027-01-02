"""Exact rational certificates and finite reflected-row smoke tests.
These do not verify an asymptotic estimate or Goldbach."""
from fractions import Fraction as F
from math import log
import random

margin = F(2,3) - F(648,973) - F(162,991000)
assert margin == F(754561,1446364500) > F(1,2500)
assert F(2)*20*F(101624,100000)*2500**2 == 254060000
for j in range(1001):
    k = F(5,3) + F(j,3000)
    assert 2500*(F(1473,2500)*k-1+F(81,500)*(2-k)**2) == (3*k-5)*(135*k+176)
    assert (1-F(81,500)*(2-k)**2)/k <= F(1473,2500)
    eps = 2-k
    if eps:
        eta = F(81,1000)*eps**2
        assert 8*eta/(eps*(eps-eta)) <= F(648,973)
        assert 2*eta**2/(1-eta) <= F(162,991000)
x=F(5799,10000); t=F(119,400)
c=x+(t-F(1,100000))*(1-x)-F(60003,100000)
gap=c*c-(t*t/2+F(1,100000))*x*(1-x)
assert c==F(104845549,1000000000) and gap>0
xlo=F(5699,10000)
assert F(1088,10000)**2>F(4501,100000)*xlo*(1-xlo)
assert xlo+F(3,10)*(1-xlo)-F(59,100)>F(1088,10000)+F(5,100000)
a=F(93,100); C=F(2,9); t=F(1,3); alpha=F(3,5)
loglow=F(604,1029)
num=2*a*(1-alpha)-((1-t)**2+t*t-alpha*alpha/2)+C*(loglow-1)
den=a*a-C
assert num==F(640541,2315250) and den==F(57841,90000)
assert num-F(43,100)*den==F(2873273,9261000000)
assert (num-F(1,10000))/den>F(4303,10000)
assert F(4301,10000)/F(10001,10000)>F(43,100)
print('terminal margin',margin,'exponent',F(1473,2500),'BV square gap',gap,'43% numerator margin',num-F(43,100)*den)
# Exact finite rational row algebra, including k=0/1/2/3.
rng=random.Random(2027010112)
for _ in range(10000):
    v=[F(rng.randrange(0,25),100) for _ in range(rng.randrange(0,4))]
    e=F(rng.randrange(0,10),100); S=1-sum(v)-e
    q=(S-(1-a))**2+sum(2*a*u-u*u for u in v)
    assert q>=a*a-2*a*e
for j in range(100):
    for k in range(4):
        v=[F(1,3)+F(j,1000)]*k
        assert 2*sum(v[i]*v[l] for i in range(k) for l in range(i+1,k))-k*C>=-C
# Test the actual prime divisors at modest sizes; no assertion of a density threshold.
def primes(n):
    q=[True]*(n+1); q[:2]=[False,False]
    for p in range(2,int(n**.5)+1):
        if q[p]:
            q[p*p:n+1:p]=[False]*((n-p*p)//p+1)
    return [i for i in range(2,n+1) if q[i]]
def fac(n,ps):
    out=[]
    for p in ps:
        if p*p>n: break
        if n%p==0:
            k=0
            while n%p==0: n//=p; k+=1
            out.append((p,k))
    if n>1:out.append((n,1))
    return out
ps=primes(4000); rows=0; good=0
for X in [10000,40000,250000,1000000]:
    L=log(X); h=int(X**.55); Z=h*L; y=X**(1/3)
    labels=[p for p in ps if 2<p<=h]
    for N in range(X+(X%2),X+100,2):
        seen=set()
        for p in labels:
            n=N-p; fs=fac(n,ps); rows+=1
            w=[log(r)/L for r,k in fs if y<r<=Z]
            S=sum(log(r)/L for r,k in fs if r<=y)
            Q=(S-(1-float(a)))**2+sum(2*float(a)*v-v*v-float(C) for v in w)
            # Finite X may have v>.6, so check only actual positivity condition.
            if all(2*float(a)*v-v*v>=float(C) for v in w): assert Q>=-1e-12
            if all(r<=Z for r,k in fs):
                e=1-S-sum(w)
                assert Q+1e-10>=float(a*a-C)-2*float(a)*max(e,0)-2*sum(w)*max(-e,0)
            else:
                q=max(r for r,k in fs)
                assert q not in seen
                seen.add(q); good+=1
print('finite rows',rows,'factor-bearing',good,'rational algebra cases',10400)

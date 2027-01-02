from fractions import Fraction as F
from random import Random
from math import isqrt
r=Random(20270102)
for z in range(10000):
    u=F(r.randrange(1,200),r.randrange(1,30))
    c=1+F(r.randrange(1,20),r.randrange(1,40))
    n=F(r.randrange(200),r.randrange(1,20))
    k=n*F(r.randrange(101),100)
    assert 4*(c-1)*u*max(k-c*u,0)<=(n-u)**2
    ne=(2*c-1)*u
    assert 4*(c-1)*u*(ne-c*u)==(ne-u)**2
    if n: assert n*max(1-c*u/n,0)==max(n-c*u,0)
    x,y,d,e=[F(r.randrange(100),r.randrange(1,20)) for _ in range(4)]
    assert x*y-(x-d)*(y-e)<=x*e+y*d
def primes(N):
    return [p for p in range(2,N+1) if all(p%d for d in range(2,isqrt(p)+1))]
I=primes(1000)[1:]
m=len(I)
c=F(103,100)
for q in primes(300):
    if q<=23: continue
    ns=[0]*q
    for i in I: ns[i%q]+=1
    u=F(m,q)
    E=sum((n-u)**2 for n in ns)
    assert 4*(c-1)*u*sum(max(n-c*u,0) for n in ns)<=E
print("PASS: 10000 exact scalar cases and equality examples; all prime classes 23<q<=300")

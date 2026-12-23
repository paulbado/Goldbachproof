from fractions import Fraction as F
from itertools import product
from math import gcd,pi,isqrt
from cmath import exp
from collections import Counter
from random import Random
assert __debug__
theta=F(9045,10000)
def level(K,t):return 1-K/6-t/2+F(34,10000)+(t-F(91,100))/20
margins=[]
for K,t,eta in product([F(5,3),F(168,100)],[theta,F(1)],[F(0),F(1,100000)]):
    xi=eta/10
    lam=level(K,t)
    D=lam-1+K/6+t/2
    sig=1-t-eta
    rho=lam-sig
    u=lam+rho+t-1+xi
    j=K+u-2*t
    E=6*D+F(30,10**6)
    assert K-2*rho-sig-t>F(20,100)
    margins.extend([u-lam-2*E,u-rho-4*E,3*u-K+t-14*E,K-t-u-2*E,j-E,K-t-2*rho-sig])
    for a,b in product([F(0),E/2,E],[F(0),F(1,10)]):
        e=E-a
        assert u-a>lam+2*e and u-a>rho+4*e
        assert j-a>e and 3*(u-a)>K-t+14*e and K-t-u+a>2*e
        assert lam-b+xi+3*t/4+(j-a-e+eta+b)/4<=1-F(5,4*10**6)
assert min(margins)>F(13,1000)
print('Minimum affine shift margin',float(min(margins)))
def log_series(x,n):
    assert 0<x<1
    return sum((-1)**(r+1)*x**r/r for r in range(1,n+1))
for K in (F(5,3),F(168,100)):
    tail=F(40,9)*log_series(level(K,theta)/level(K,F(1))-1,21)
    old=4*log_series(3*(1-theta)/(3-K),22)
    assert K-theta-tail>F(12,10000)
    assert old-tail>F(17,1000)
    print('new upper cost, net, improvement:',float(tail),float(K-theta-tail),float(old-tail))
assert 2*theta-1==F(809,1000)
RNG=Random(2026122304)
count=0
for _ in range(2000):
    R=RNG.randint(2,150)
    a=RNG.randrange(R,2*R)
    b=RNG.randrange(R,2*R)
    g=gcd(a,b)
    H=RNG.randint(1,24)
    hs=[i for i in range(-H,H+1) if i]
    c=Counter((b*x-a*y)//g for x,y in product(hs,repeat=2))
    assert max(c.values())<=1+2*H*g/R
    assert sum(v*v for v in c.values())<=(1+F(2*H*g,R))*4*H*H
    count+=sum(c.values())
print('ordered determinant representations checked',count)
def e(n,m):return exp(2j*pi*(n%m)/m)
def kl(A,B,M):return sum(e(A*pow(x,-1,M)+B*x,M) for x in range(M) if gcd(x,M)==1)
# Direct k-dependence factorization includes nonunit n and y, repeated y
# and period 1. The phase itself is not made periodic.
cases=nonunit=0
for d1,d2 in [(15,7),(21,5),(35,3),(11,1),(33,5)]:
    M=d1*d2
    for _ in range(200):
        n,k,y,z=[RNG.randrange(1,2*M) for _ in range(4)]
        def factor(k,y,d,b):
            a=pow(b,-1,d)
            return kl(-a*n*k,-a*y,d)
        def cross(k,d,b):
            return factor(k,y,d,b)*factor(k,z,d,b).conjugate()
        direct=kl(-n*k,-y,M)*kl(-n*k,-z,M).conjugate()
        assert abs(direct-cross(k,d1,d2)*cross(k,d2,d1))<1e-8
        for d,b in [(d1,d2),(d2,d1)]:
            assert abs(cross(k,d,b)-cross(k+d,d,b))<1e-8
        cases+=1
        nonunit+=gcd(y*z*n,M)>1
print('CRT cross-products and nonunits',cases,nonunit)

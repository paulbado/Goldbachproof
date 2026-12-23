"""Rational budget checks and finite mixed-modulus window checks."""
from fractions import Fraction as F
from math import pi, log
from cmath import exp
from random import Random
assert __debug__
K=F(5,3)
def upper(x):
    assert 1<=x<2
    return sum((-1)**(j-1)*(x-1)**j/j for j in range(1,42))
for hh,aa,tt in [(150,500,911),(160,501,912),(200,516,918),(250,533,926),(300,550,934),(333,561,940)]:
    h,a,t=(F(i,1000) for i in (hh,aa,tt))
    if hh==333:h=F(1,3)
    gap=K-F(1,2)-2*upper(1/(2*(1-a)))-t+a-6*upper(1+F(3,2)*(1-t))
    A=2*t-1-2*h
    B=K-2*a-h
    C=K-1-2*h
    D=-h
    assert gap>F(35,10000)
    assert max(A,B)>max(C,D)
    print(h,float(gap),'packing exponent',max(A,B),'poor-run exponent',max(A,B)+h)
h,a,t=F(32,100),F(501,1000),F(992,1000)
gap=K-F(1,2)-2*upper(1/(2*(1-a)))-t+a-8*(1/(1+t-K)-1/(2-K))
assert gap>F(81,1000) and gap-F(168,100)*F(4,100)>F(13,1000)
assert K-2*a-h==F(517,1500)>max(-h, K-1-2*h,2*t-1-2*h)
print('separate switched budget',float(gap))
rng=Random(230523)
def e(x):return exp(2j*pi*(x%1))
primes=[i for i in range(2,200) if all(i%d for d in range(2,i))]
tests=hits=0
for P in [17,29,47,67,97]:
    I=[p for p in primes if 2<p<=P]
    Q=[q for q in primes if P**.55<q<=P**.934]
    for _ in range(32):
        D=2*rng.randint(P//3,P)
        H=rng.randint(1,7)
        n=2*rng.randint(P,3*P)
        for q in Q:
            mu=log(q)*len(I)/q
            actual=sum(log(q) for i in range(H) for l in I if (n+i*D-l)%q==0)/H-mu
            approx=sum(log(q)/q*sum(e(-a*l/q) for l in I)*e(a*n/q)*
                       sum(e(a*i*D/q) for i in range(H))/H for a in range(1,q))
            assert abs(actual-approx)<1e-8
            tests+=1; hits+=int(D%q==0)
print('centered block identities and q dividing D',tests,hits)

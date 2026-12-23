"""Rational budget bounds, grouped multiplicities and prime-label sign check."""
from fractions import Fraction as R
from math import gcd, pi, isqrt
from cmath import exp
from random import Random
from collections import Counter
assert __debug__
def log_up(x):
    z=(x-1)/(x+1)
    assert 0<=z<1
    n=20
    return 2*(sum(z**(2*i+1)/(2*i+1) for i in range(n))+z**(2*n+1)/((2*n+1)*(1-z*z)))
h=R(329,1000)
b=R(2,3)
a=h+R(1,2)
for K in (R(5,3),R(21,10)):
    f=1+h-K/2
    if K<2:
        v=(1+h+b)/2
        assert a<K/2<v<1
        C=a+2*(K/2-a)/f+2*log_up(f/(1+h-v))+b*log_up((1+h-v)/(2*h+b-1))
    else:
        v=f+b
        assert a<v<1<K/2
        C=a+2*(v-a)/f+2*log_up(f/(2*f+b-1))
    print('K, switch, cost upper, gap lower, net lower',K,v,float(C),float(K-C),float(K-C-K/5000))
    assert K-C-K/5000>R(69,10**6)
def prime(q):
    return q>=2 and all(q%i for i in range(2,isqrt(q)+1))
def e(r,q):
    return exp(2j*pi*(r%q)/q)
rng=Random(122306)
cells=groups=points=shared=signchecks=0
for _ in range(100):
    P=rng.choice((47,83,127,179,223,277))
    D=rng.randrange(3,P)
    Q=rng.randrange(isqrt(P)+1,P//2)
    T=rng.randrange(5,3*P)
    U=1<<rng.randrange(0,isqrt(P).bit_length())
    n=rng.randrange(P,10*P)
    inds=rng.sample(range(T+1),4)
    I=[l for l in range(3,P+1,2) if prime(l)]
    O=R(rng.randrange(101),101)
    bins=Counter()
    counts=Counter()
    for q in range(Q+1,2*Q+1):
        if not prime(q) or D%q==0:continue
        exact=sum((n+i*D-l)%q==0 for l in I for i in inds)
        rhs=sum(e(n*r,q)*sum(e(-l*r,q) for l in I)*sum(e(i*D*r,q) for i in inds) for r in range(q))/q
        assert abs(rhs-exact)<1e-8
        signchecks+=1
        for d in range(U,min(2*U,isqrt(P)+1)):
            for r in range(1,q):
                k=(d*r+q//2)%q-q//2
                B=1<<(abs(k).bit_length()-1)
                if D*B>=U*Q:continue
                a0=(d*r-k)//q
                u=gcd(k,d)
                assert u==gcd(a0,d)
                g=gcd(D,d//u)
                assert R(D*a0,d).denominator==d//(u*g)
                cell=int(T*((R(D*r,q)-O)%1))
                bins[B,u,g,cell]+=1
                counts[B,u,g]+=1
                points+=1
                shared+=int(g>1 and u>1)
    for (B,u,g),num in counts.items():
        assert num<=R(8*U*Q*B,u*u*g)
        groups+=1
    for (B,u,g,cell),num in bins.items():
        # interval length, separation of reduced centers, at most 2g lifts of a0,
        # at most 6 integer translates and original Farey spacing
        length=R(1,T)+R(4*D*B,U*Q)
        assert num<=(1+length*R(4*U*U,u*u*g*g))*2*g*6*(1+R(4*Q*Q,D*T))
        cells+=1
assert shared>0
print('samples, both gcds nontrivial, bins, groups, signed prime checks',points,shared,cells,groups,signchecks)

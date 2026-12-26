#!/usr/bin/env python3
"""Exact scalar and small-grid local-density checks. No asymptotic extrapolation."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
def log_upper(x, terms=25):
    z=(x-1)/(x+1)
    assert 0<=z<1
    return 2*sum((z**(2*i+1)/(2*i+1) for i in range(terms)),F(0))+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))

# E1(1/5) upper: even Taylor on [1/5,1], tail <= e^-1 < .368.
c=F(1,5)
from math import factorial
E=log_upper(F(5))+sum((F((-1)**k,k*factorial(k))*(1-c**k) for k in range(1,5)),F(0))+F(368,1000)
assert sum((F(1,factorial(i)) for i in range(7)),F(0))>F(1000,368)
assert E<F(1373,1000)
for alpha,delta,target in [(F(25,1000),F(16,100),F(92,1000)),(F(3,100),F(16,100),F(104,1000)),(F(4,100),F(16,100),F(127,1000)),(F(25,1000),F(167,1000),F(94,1000)),(F(3,100),F(167,1000),F(106,1000)),(F(4,100),F(167,1000),F(129,1000))]:
    C=alpha*(1+E)+delta*c
    assert C<target
    print('alpha, delta, certified coefficient cap:',float(alpha),float(delta),float(C))

ps=primes(100)
def rho(xs,N,p):
    return sum(any((N-x*y)%p==0 for x in xs) for y in range(p))

def G(D, roots):
    # convolution enumerating each squarefree integer once
    a={1:F(1)}
    for p,r in roots.items():
        if not r: continue
        g=F(r,p-r)
        for d,v in list(a.items()):
            if d*p<=D:
                a[d*p]=v*g
    return sum(a.values(),F(0))

count=0
# Actual small polynomial families and exact monotonicity of denominator.
for k in range(1,6):
    for N in range(30,61,2):
        for start in range(1,13,2):
            xs=[start+2*j for j in range(k)]
            rr={p:rho(xs,N,p) for p in ps}
            if any(r==p for p,r in rr.items()): continue
            ext={p:min(k,p-1) for p in ps}
            assert all(r<=ext[p] for p,r in rr.items())
            g=G(100,rr); gmax=G(100,ext)
            assert g<=gmax
            # Finite Rankin identity inequality (a=1): product only over primes<=D.
            prod1=F(1)
            for p,r in ext.items(): prod1*=1+F(r,p*(p-r))
            assert gmax<=100*prod1
            count+=1
print('exact root/factor/Rankin instances:',count)
# Check the p-root obstruction on the actual integer grids from earlier PR;
# distinctness and congruence only, not a new primality certification.
N=100760429942010541132
grids=[(9983353515,10092843971,9983353573,10092843933),
       (9983353515,10092843971,9983353489,10092843959),
       (3327784505,30278531913,3327784521,30278531815),
       (3327784505,30278531913,3327784515,30278531857)]
for x,y,z,w in grids:
    assert len({N-a*b for a in [x,z] for b in [y,w]})==4
    for p in ps: assert rho([x,z],N,p)<p
print('actual two-by-two grid local checks:',len(grids)*len(ps))

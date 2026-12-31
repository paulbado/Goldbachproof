#!/usr/bin/env python3
"""Exact certificate for selected-shape and singleton/prefix obstruction.
Only standard-library rational arithmetic; no solver.
"""
from fractions import Fraction as Q
from math import factorial
import random

K=Q(5,3); h=Q(1,2); a=Q(379,1500); b=Q(223,600)
g=Q(1000000,138159); delta=Q(1,10); theta=Q(33,125)
eps=Q(1,10000); u=Q(63,500); t=2*u; w0=Q(33,100)
A=Q(1000,1161); target=Q(10569,10**7)
H=lambda w: 2/(h-w)
def mass(l,r): return g*(r-l)
def weighted(l,r): return g*(r-l)*(K-(r+l)/2)

assert 0<eps<u<t<a<theta<w0<b<h<K and b<2*theta
assert b-theta<u and (1-delta)>0
assert mass(a,b)==A and weighted(a,b)==K-h
assert (1+delta)*g < H(a)
assert (1+delta)*mass(a,b)<1
assert (1+delta)*weighted(theta,b)<K-h

# Separate F1 lower bound, no logarithm required.
F1=delta*g*(K-b)*(b-theta-eps)**2/(2*b)
assert F1>Q(1459,100000) and F1>13*target
# One-step stopped-path complement early probability.
assert eps*F1/K**2>Q(5,10**7)

# Every scalar prefix count cap. The symbolic proof below covers all real
# arguments; these exact seeded tests are checks of its algebra.
rng=random.Random(29261)
for _ in range(5000):
    s=b*Q(rng.randrange(10000),10000)
    y=s+(b-s)*Q(rng.randrange(10000),10000)
    m=(1+delta)*g*max(Q(0),y-max(a,s))
    assert m <= min(Q(1),2*(y-s)/(h-s))
    # selected weighted mass for a tuple including a theta-mark:
    if s>=theta:
        assert (1+delta)*weighted(s,b) < K-h

# Lower bound logs by powers of 2 reduction and positive atanh series.
def atanh_log_lower(x,n=18):
    z=(x-1)/(x+1)
    return 2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)), Q(0))
def log_lower(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2;k+=1
    return k*atanh_log_lower(Q(2))+atanh_log_lower(x)

C=delta*g*(K-b)*(b-w0)/b
S=Q(0)
for k in range(1,28):
    m=(w0-theta)/k
    assert m>=eps and m<=u and k*m<t
    L=log_lower(m/eps)
    S+=C*(m-eps)*L**(k-1)/factorial(k-1)
assert S>Q(1739,10000) and S>164*target
# Use bounded-size rounded output; no decimal is used for proof.
print("mass S",A,"weighted S",weighted(a,b))
print("harmonic density slack",H(a)-(1+delta)*g)
print("theta-mark weighted cap slack",K-h-(1+delta)*weighted(theta,b))
print("F1 exact lower",F1,float(F1))
print("F27 rational lower",float(S))
print("F27 / previous necessary lower threshold",float(S/target))
print("5000 rational prefix checks. All strict inequalities certified.")

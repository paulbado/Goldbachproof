from fractions import Fraction as F
from random import Random
from collections import Counter
from math import sqrt, pi
from cmath import exp
assert __debug__
z=F(1,5)
U=2*(sum(z**(2*j+1)/(2*j+1) for j in range(9))+z**19/(19*(1-z*z)))
assert F(5,6)-2*U>F(224,10000)>F(5,3)*F(13,1000)
rng=Random(230623)
def e(k):return exp(2j*pi*k)
def poly(A,x):return sum(e(a*x) for a in A)/len(A)
cases=shared=0
for _ in range(300):
    A=rng.sample(range(-10,16),rng.randrange(1,18))
    B=rng.sample(range(7,25),rng.randrange(1,18))
    w=Counter(a+b for a in A for b in B)
    if max(w.values())>1:shared+=1
    N=len(A)*len(B)
    assert sum(w.values())==N
    vals=[]
    for k in range(73):
        x=k/73
        f=poly(A,x)*poly(B,x)
        assert abs(f-sum(c*e(i*x) for i,c in w.items())/N)<1e-11
        vals.append(abs(f))
    assert sum(vals)/73<=1/sqrt(N)+1e-12
    assert abs(sum(v*v for v in vals)/73-sum(c*c for c in w.values())/N**2)<1e-11
    cases+=1
print('rational lower gap',float(F(5,6)-2*U))
print('discrete Fourier tests and repeated-sum cases',cases,shared)
# The discrete tests check the finite identities, not the continuous sampling theorem.

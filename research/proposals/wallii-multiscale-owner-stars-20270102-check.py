"""Exact rational certificates and finite owner-star diagnostics; no asymptotic inference."""
from fractions import Fraction as Q
from random import Random
from math import prod
from itertools import product

def log_lo(x, n):
    t=(x-1)/(x+1)
    return 2*sum((t**(2*j+1)/ (2*j+1) for j in range(n)), Q(0))
def log_hi(x,n):
    t=(x-1)/(x+1)
    return log_lo(x,n)+2*t**(2*n+1)/((2*n+1)*(1-t*t))
assert log_lo(Q(10),10)>Q(137,60)
assert log_hi(Q(13,10),10)<Q(263,1000)
cost=4*Q(18,100)/(Q(319,1000)*10000)
assert cost==Q(9,39875)
margin=Q(815,10000)-4*cost-Q(1,150)
assert margin>Q(73,1000)
g=sum((Q(1,10000**j) for j in range(1,5)),Q(0))
assert Q(3,100)-g>Q(2989,100000)
coefficient=27*Q(73,1000)**4/Q(263,1000)**3*Q(99,100)**4
assert coefficient>Q(4,100)
print("Exact certificates:", float(margin),float(coefficient),float(Q(3,100)-g))

rng=Random(20270102)
for _ in range(500):
    # Core owners excluding the center: high sets disjoint, low sets arbitrary.
    highs=[set(range(4*j,4*j+rng.randint(2,4))) for j in range(3)]
    lows=[set(rng.sample(range(24),rng.randint(4,9))) for j in range(4)]
    groups=highs+lows
    count=sum(len(set(v))==7 for v in product(*groups))
    lower=prod(map(len,highs))*prod(max(0,len(s)-3-j) for j,s in enumerate(lows))
    assert count>=lower
print("500 finite disjoint-leaf packing checks passed.")

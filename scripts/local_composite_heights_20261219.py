"""Exact exponent and finite identity checks for local composite heights.

The script checks auxiliary inequalities. It does not itself establish
the Fourier estimates or the asymptotic exceptional-set assertion.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, gcd

if not __debug__:
    raise RuntimeError("Enable assertions")

# Fixed margins for the lower region before O(delta) and dyad losses.
top = Q(".68")
gap = 1-top
small = Q(".1")
m0max = 2*top-1
split = Q(".05")
assert gap == Q(".32") and m0max == Q(".36")
losses = [2*small-gap, Q(".25")-gap, -small/2,
          top/2-gap-split/2, m0max/2-Q(".25"),
          top/6-gap/2, split/2-Q(".5")/6]
assert top < 3*gap and max(losses)<=-Q(".005")
assert top+Q(".01") < 1
# log(5/3) from 2 atanh(1/4), for the comparison in (1).
assert Q("14.472")*Q(".5")**2/6>Q(".5")
assert Q(".004")<Q(".01")*Q(".5")
print("Worst lower-box exponent before slack",float(max(losses)))

# Finite dyadic Brun upper products and the telescoping error estimate.
def upper(n,r):
    return sum((-1)**k*comb(n,k) for k in range(r+1))

for D in range(1,5):
    sizes = [2*(D+h) for h in range(3)]
    assert sum(Q(2*(D+h),2**h) for h in range(100))<4*(D+1)
    for ns in product(range(13),repeat=3):
        e = [int(n==0) for n in ns]
        a = [upper(n,r) for n,r in zip(ns,sizes)]
        b = [comb(n,r) for n,r in zip(ns,sizes)]
        for j,n in enumerate(ns):
            if n: assert a[j]==comb(n-1,sizes[j])
            assert 0<=a[j]-e[j]<=b[j]
        err = a[0]*a[1]*a[2]-e[0]*e[1]*e[2]
        assert 0<=err<=sum(b[j]*a[(j+1)%3]*a[(j+2)%3] for j in range(3))
print("Finite upper products passed.")

# Euler factors, and rational phases reduced by grouping residue classes.
for p in (2,3,5,7,11,13,17,19,23):
    c0 = 1+Q(1,p*(p-1))
    assert (Q(1,p)+Q(1,p*(p-1)))/c0 == Q(p,p*p-p+1)<=Q(2,3)
for d in range(1,35):
    for a in range(1,d+1):
        if gcd(a,d)!=1: continue
        for f in range(1,44):
            order = d//gcd(d,a*f*37*41)
            phases = [(a*f*37*41*b)%d for b in range(d)]
            assert all(phases.count(j*d//order)==d//order for j in range(order))
            assert (order==1)==(f%d==0)
print("Local-factor and additive centering checks passed.")

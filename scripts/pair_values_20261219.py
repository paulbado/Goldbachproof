"""Exact affine checks of the large-values argument in pair-values.md."""
from fractions import Fraction as F
from itertools import combinations


def vertices(slacks):
    # Every vertex of a bounded polygon lies on two independent boundaries.
    base = slacks(F(0), F(0))
    rows = [(a-c,b-c,c) for a,b,c in zip(slacks(F(1), F(0)), slacks(F(0),F(1)),base)]
    points = set()
    for (a,b,c),(d,e,f) in combinations(rows,2):
        det = a*e-b*d
        if det:
            K,u = (b*f-c*e)/det, (c*d-a*f)/det
            if min(slacks(K,u))>=0:
                points.add((K,u))
    assert points
    return points


k0, k1, k2 = F(5,3), F(9,5), F(75,41)
half = F(1,2)
a = F('.755')
b = F('.49')
l = F('.085')
assert 2-k2-F('.005')-F('.001')>F('.16')
assert k2-1<F('.84')<6*F('.16')
assert k2<F(25,13)
assert 1-11*k0/20==F(1,12)
assert 1-11*F(20,11)/20 == 0
assert (75-41*k1)/100 == F('.012')
assert (75-41*k2)/100 == 0


def region(K,u):
    return [K-k0,k2-K,u-half,K-1-u]


for K,u in vertices(lambda K,u: region(K,u)+[u-2*K/5]):
    T = K-1
    assert (2*K-7*u/2-T)/4 <= K/20
    assert K/6-7*u/24 <= K/20
    assert 2*(K-2*u) <= T


def optional(K,u):
    return region(K,u)+[K-k1]


def A(K):
    return (1-9*K/25)/4


for K,u in vertices(optional):
    assert A(K)>l
    assert 1-K/2-A(K)==(75-41*K)/100
    assert (75-41*K)/100<=F('.012')
assert a/6-b/12==l
assert b<k1-1-2*a/5

for K,u in vertices(lambda K,u: optional(K,u)+[u-a]):
    T = K-1
    assert u>2*K/5
    assert (2*K-7*u/2-T)/4 < l
    assert K/6-7*u/24 < l
for K,u in vertices(lambda K,u: optional(K,u)+[2*K/5-u]):
    T = K-1
    assert max(8*u/5-T,2*u/5)/4<=A(K)
for K,u in vertices(lambda K,u: optional(K,u)+[u-2*K/5,a-u]):
    T = K-1
    w = K-2*u
    assert 2*w<=u
    assert 8*u/5-T>=2*u/5
    assert 8*u/5-T+max(16*w/5-T,4*w/5)<=8*A(K)
print("All affine corner and optional large-value comparisons passed.")

"""Rational margins and finite checks for semiprime_rectangles."""
from fractions import Fraction as F
from itertools import product
from math import gcd, factorial
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

c, a, loss = F('.0003'), F('.00017'), F('.000104')
# Upper bound e^(1/2) by truncation and a geometric upper tail.
half = F(1, 2)
exp_upper = sum(half**j / factorial(j) for j in range(6))
exp_upper += half**6 / factorial(6) / (1-half/7)
assert 200*c*exp_upper < F('.1')
assert F('.4')/(2*(F(1,3)+F(1,3)**3/3)) < F('.58')  # lower log 2
assert F(100,9) < 12
assert F('.58')*F('.2')+F('.006')*12 < F('.20')
assert F('.2')/12 == F(1,60)
assert sum((40000*loss)**j / factorial(j) for j in range(12)) > 60
assert a+loss < c
print("Small-cofactor cost below .1, positive graph and selection margins")

# Count ordered tuples of rows and one common column in two ways.
neighbors = [{1,2,4,5}, {1,2,3,4}, {2,4}, {1,5}]
for k in range(1,5):
    direct = sum(len(set.intersection(*rows))
                 for rows in product(neighbors, repeat=k))
    degrees = [sum(x in r for r in neighbors) for x in range(1,6)]
    assert direct == sum(d**k for d in degrees)
    assert F(direct,5) >= F(sum(degrees),5)**k

for N in range(6,130,2):
    for p in range(3,N,2):
        if gcd(N,p) != 1:
            continue
        for r in range(3, N//p+1,2):
            assert gcd(N-p,N-p*r) == gcd(N-p,r-1)
print("Finite counting and gcd checks passed")

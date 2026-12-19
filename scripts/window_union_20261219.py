#!/usr/bin/env python3
"""Upper bounds for the two consecutive-gap scores by exact fractions."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

K, r, S, C = map(F, ("1.68", ".726", ".438362", "1.152"))
c2, c4 = F(15, 7), F(1490595879, 1394168776)
n = 4000

# g and 1/(K-x) increase. The weight r-x decreases.
def g(x):
    return 1 / (1-x+max(0, (5*x-K)/17))**2

V = F(0)
for i in range(499*n//1000):
    x, y = F(i, n), F(i+1, n)
    cell = (r-x)*g(y)
    assert cell <= F(2, 3)*(K-y)
    V += 16*c4*cell/n
assert V < 7
m = 128*c2*F(2, 3)*(K-F(1, 2))*C
assert m < 294 and (294-m)**2 > 294*7

def check(label, X, upper8, upper36):
    factor = F(4*4+5*5, 9)
    assert 2*S < X and factor == F(41, 9)
    bound8 = S-S*S/X
    bound36 = S-S*S/(factor*X)
    assert bound8 < F(upper8) and bound36 < F(upper36)
    print(label, 'G8', float(bound8), 'G36', float(bound36))

check("direct", r*(1+2*379*C), ".438060", ".438296")
check("weighted", F(294), ".43771", ".43822")

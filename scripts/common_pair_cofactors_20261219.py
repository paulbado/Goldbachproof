"""Check losses from passing to the same cofactors at both endpoints."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable assertions")
sigma = F(1,10**10)
eps = F(1,10**5)
beta, big = F('.03'), F('.0301')
assert (big-beta)/6 > eps
# The signed checker gives a uniform lower bound of .07025.
assert F('.07025')-(big-beta)/2 > F('.070')
h = F('.1185')
assert F('.36')/F('.076')*h**2 < F('.070')*F(2,3)+(1+beta)*h/6
assert 180*2*sigma < eps
assert h-2*sigma-eps > F('.118')
a = F(2671,2000)
loss = 3*eps
assert F('.070')+(1+beta)*h/4-loss*F(3,2) > F('.100')
assert a*(F('.070')*F(2,3)+(1+beta)*h/6-loss) > F('.089')
assert 3*sigma/100 + 2*sigma/10 < sigma
assert sigma/10 < sigma/2
print("All threshold, mass and mixed-product exponent comparisons passed.")
# On a test cube, inversion bounds all divisor counts simultaneously.
from itertools import combinations
from math import prod
ps = (3,5,7,11,13)
sets = [s for j in range(len(ps)+1) for s in combinations(ps,j)]
def subsets(s):
    return [e for e in sets if set(e).issubset(s)]
v = {s:F((prod(s)**2+1)%41,43) for s in sets}
dif = {s:sum((-1)**(len(s)-len(e))*v[e] for e in subsets(s)) for s in sets}
for s in sets:
    assert sum(dif[e] for e in subsets(s))==v[s]
    assert abs(v[s]-v[()])<=sum(abs(dif[e]) for e in subsets(s) if e)
print("Inversion passed on",len(sets),"divisors.")

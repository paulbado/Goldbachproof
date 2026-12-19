"""Exact bounds for the short-interval mean obstruction at the lower edge.
No numerical verification of prime distribution is used in the argument.
"""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

D = 10**12
T = 300000
a = T // 100000
b = 499 * T // 1000
assert T % 300000 == 0


def log_bounds(u, v):
    """Enclose D * log(u/v) using 16 odd powers for 1 <= u/v <= 2."""
    assert v <= u <= 2 * v
    y = D * (u-v) // (u+v)
    y2 = y*y // D
    term = y
    total = 0
    for j in range(16):
        total += 2 * term // (2*j+1)
        term = term*y2 // D
    # Error per power is < 2 units, per summand < 5 units.
    # The series remainder is at most 2D * (1/3)^33 / (33*(1-1/9)).
    return total, total+81


def g_bounds(i):
    """Enclose D * g(i/T)."""
    u, v = (2*i-T, T) if 2*i <= 3*T else (T, i-T)
    lo, hi = log_bounds(u, v)
    return lo*T // i, hi*T // i + 1


# The integral decreases on the entire interval.
K0 = 5*T // 3
K1 = 168*T // 100
assert K1-b < 3*T//2 < K0-a
assert g_bounds(K0-a)[1] < g_bounds(K0-b)[0]

# Only odd local factors through 97 are needed for a lower bound.
c = Q(1)
for p in range(3, 98, 2):
    if all(p % j for j in range(2, isqrt(p)+1)):
        c *= 1 + Q(1, (p-1)**3)
        direct = p * ((p-1)**2 + (p-1)*(p-2)**2)
        assert Q(direct, (p-1)**4) == 1 + Q(1, (p-1)**3)

# The turn at v=3/2 is a mesh point, so the lower endpoint
# of the range of g on each cell is one of the two values.
last = g_bounds(K1-b)[0]
total = 0
for i in range(K1-b+1, K1-a+1):
    current = g_bounds(i)[0]
    total += min(last, current)**2
    last = current
lower = 4 * c * Q(total, T*D**2)
assert lower > Q('.31319')
print('partial product lower bound', float(c))
print('uniform mean comparison lower bound', float(lower))

# Product after averaging over all classes, including multiples of p.
c_mean = Q(1)
for p in range(3, 98, 2):
    if all(p % j for j in range(2, isqrt(p)+1)):
        local_unit = 1 + Q(1, (p-1)**3)
        local_zero = Q(p*(p-1)**3, (p-1)**4) * Q(p-1,p)
        loc = Q(p-1,p) * local_unit + Q(1,p) * local_zero
        assert local_zero == 1 and loc == 1 + Q(1,p*(p-1)**2)
        c_mean *= loc
mean_lower = 4 * c_mean * Q(total, T*D**2)
assert mean_lower > Q('.30042')
print('all-classes product lower bound', float(c_mean))
print('uniform all-classes mean lower bound', float(mean_lower))

# Independent finite enumeration of the residue-class factor at W=30.
from math import gcd
W = 30
units = [r for r in range(W) if gcd(r, W) == 1]
for n in range(0, W, 2):
    total = sum(sum(gcd(n-u*t,W) == 1 for t in units)**2 for u in range(W))
    rho = Q(1)
    target = Q(1)
    for p in (2, 3, 5):
        if n % p:
            target *= 1 + Q(1,(p-1)**3)
        else:
            rho *= Q(p-1,p)
    assert rho * W * total / len(units)**4 == target
print('all local class identities at W=30 passed')
assert 512*Q('1.152')*(Q('.501')**-3-Q('.99999')**-3)<4101
assert Q('.300005')+4101*Q('1e-7')<Q('.30042')

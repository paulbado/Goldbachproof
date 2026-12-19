"""Rational margins and finite projections for the normalized mean reduction."""
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from math import gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

with redirect_stdout(StringIO()):
    from mean_obstruction_20261219 import D, T, K0, K1, a, b, g_bounds

# The projection in section 9, including nonsquarefree odd parts.
for W in (2, 6, 30, 90):
    units = [s for s in range(W) if gcd(s, W) == 1]
    phi = len(units)
    groups = defaultdict(list)
    for n in range(0, W, 2):
        lam = [Q(sum(gcd(n-u*m, W) == 1 for m in units), phi)
               for u in range(W)]
        lam2 = sum(z*z for z in lam)
        groups[gcd(n, W)].append((n, lam, lam2))
        assert sum(lam[(n-s) % W] for s in units) == lam2
        for m in units:
            inv = pow(m, -1, W)
            for s in units:
                assert lam[((n-s)*inv) % W] == lam[(n-s) % W]
    for group in groups.values():
        lam2 = group[0][2]
        assert all(sq == lam2 for n, lam, sq in group)
        for s in units:
            assert sum(lam[(n-s) % W] for n, lam, sq in group) == len(group)*lam2/phi
print("Projection identities verified at W=2,6,30,90")

# For every theta <= b/T, the derivative of B_theta is nonpositive.
# The minimum of g on [k-b/T,k-a/T] is attained on the right.
assert K1-b < 3*T//2 < K0-a
assert g_bounds(K0-a)[1] < g_bounds(K0-b)[0]

# Lower Darboux sums with the peak v=3/2 on the mesh.
requested = [50, 100, 200, 300, 400, 499]
widths = {j*T//1000 for j in requested}
bounds = {}
previous, total = g_bounds(K1-a)[0], 0
for j in range(a+1, b+1):
    current = g_bounds(K1-j)[0]
    total += min(previous, current)**2
    if j in widths:
        bounds[j] = Q(4*total, T*D**2)
    previous = current
balance = Q('.300') - bounds[b]
print("Uniform semiprime variance budget", float(balance / 4))
for j in sorted(widths):
    print("theta, lower B_theta, upper prime variance budget",
          j / T, float(bounds[j]), float(balance / bounds[j]))
assert bounds[b] > Q('.27224')
assert balance / 4 < Q('.00694')
assert balance / bounds[T // 10] < Q('.845')
assert balance / bounds[T // 5] < Q('.274')
assert balance / bounds[b] < Q('.102')

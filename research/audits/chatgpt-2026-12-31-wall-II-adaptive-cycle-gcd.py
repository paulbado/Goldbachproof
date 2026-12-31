#!/usr/bin/env python3
"""Exact interval/arithmetic verifier for adaptive cofactor-frustration packing.

No external packages. This verifies rational certificate inequalities and
integer cancellation identities, not an asymptotic prime-counting theorem.
"""
from fractions import Fraction as F
from math import gcd, prod
from random import Random

D = 30000
K = [50000] + list(range(50001, 50400, 3)) + [50400]
W = [800] + list(range(801, 3006, 3)) + [3006]
# K in [5/3,1.68], W in [2/75,.1002]; .0002 dyadic endpoint slack.
assert K[0] == 50000 and K[-1] == 50400
assert W[0] == 800 and W[-1] == 3006
# Growth epsilon = 1e-4 = 3/D, 5epsilon=15/D.
limits = [1200, 1500, 1800, 2100, 2400, 2700, 3006]
bounds = {
    1200: (F(6667,7164), F(499,10000), F(93,100)),
    1500: (F(6667,7230), F(143,2500), F(92,100)),
    1800: (F(100,117),   F(17,150),    F(85,100)),
    2100: (F(50,63),     F(13,75),     F(79,100)),
    2400: (F(6747,8800), F(2053,10000),F(76,100)),
    2700: (F(93,125),    F(144,625),   F(74,100)),
    3006: (F(1133,1615), F(723,2500), F(7,10)),
}
stats = {x: [F(100), F(0), 100] for x in limits}
count = 0
min_growth = 10**9
min_gap = 10**9
max_hW = 0
radii = set()

for kl, kh in zip(K, K[1:]):
    for wl, wh in zip(W, W[1:]):
        # Actual W <= K-1.58 + .0002. Discard only impossible rectangles.
        if wl > kh-47400+6:
            continue
        # A lower bound in units 1/D for the final weighted growth exponent.
        def growth(h):
            return (wl + (h//2)*(wl-15)
                    + ((h-1)//2)*(min(wl,1500)-15)
                    - (kh-D) - 3)
        h = next((h for h in range(2, 27) if growth(h) >= 3), None)
        assert h is not None
        radii.add(h)
        count += 1
        min_growth = min(min_growth, growth(h))
        # 10*(Klo-1)-7*h*Whi >= 0 in units 1/D gives 70% ratio.
        gap = 10*(kl-D)-7*h*wh
        min_gap = min(min_gap, gap)
        max_hW = max(max_hW, h*wh)
        for limit in limits:
            if wh <= limit:
                rat = F(kl-D, h*wh)
                g = F(h*wh-(kl-D), D)
                bet = bounds[limit][2]
                margin = F(kl-D,D)-bet*F(h*wh,D)
                assert margin > 0
                stats[limit][0] = min(stats[limit][0], rat)
                stats[limit][1] = max(stats[limit][1], g)
                stats[limit][2] = min(stats[limit][2], margin)

assert count == 89846
assert min_growth == 3
assert F(min_gap,10*D) == F(3,2000)
assert F(max_hW,D) == F(969,1000)
assert min(radii) == 9 and max(radii) == 26
for x in limits:
    assert tuple(stats[x][:2]) == bounds[x][:2]
    assert stats[x][2] > 0
    print("W <=", F(x,D), "ratio >=", stats[x][0],
          "gcd exponent <=", stats[x][1], "+ log(52)/log(P)",
          "strict margin", stats[x][2])

# Test common-factor bookkeeping on the genuine finite C6 from 364a17ca
# (that witness lies in I, not D), and on 1000 seeded arbitrary even cycles.
# Put labels cyclically; q-side pairs (0,1),(2,3),... and r pairs shifted.
# Both products of adjacent gcds divide gcd(A,B).
def check(v):
    j = len(v)//2
    assert j >= 2 and len(v) == 2*j
    A, B = prod(v[::2]), prod(v[1::2])
    g = gcd(A,B)
    da = [gcd(v[2*i],v[2*i+1]) for i in range(j)]
    db = [gcd(v[2*i+1],v[(2*i+2)%(2*j)]) for i in range(j)]
    assert g % prod(da) == 0 and g % prod(db) == 0
    # Arbitrary *cycle-specific* endpoint factors a_i,b_i, with a_i*b_j|v.
    # Taking endpoint gcd factors with removal avoids overlap.
    rem = [v[k]//da[k//2] for k in range(2*j)]
    bd = [gcd(rem[2*i+1],rem[(2*i+2)%(2*j)]) for i in range(j)]
    assert g % (prod(da)*prod(bd)) == 0
    if A != B:
        assert g <= abs(A-B)
    return A, B, g

assert check([105,143,105,109,123,87]) == (1356075,1356069,3)
rng = Random(20261231)
for _ in range(1000):
    n = 2*rng.randrange(2,27)
    check([rng.randrange(1,10000) for _ in range(n)])
print("rectangles", count, "radius range", min(radii), max(radii),
      "min-growth",F(min_growth,D),"min 70%-gap",F(min_gap,10*D),
      "max hW",F(max_hW,D))
print("1001 cancellation-bookkeeping checks PASS; finite data do not certify D asymptotics")

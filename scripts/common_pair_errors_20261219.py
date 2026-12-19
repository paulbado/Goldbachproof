"""Rational safeguards for allocations of the original weights.

All computations use exact fractions. The grids test the finite row
inequalities. They do not replace the analytic estimates.
"""
from fractions import Fraction as F
from itertools import combinations, product

a = F(2671, 2000)
one, half, third, sixth = F(1), F(1, 2), F(1, 3), F(1, 6)


def check_constants():
    assert F(".00070") - F(".00033") - F(".0001")*F(".694") - (
        2*F(".00002")/F(".49999")) > F(".0002")
    assert F(".0002")/3 == F(1, 15000)
    assert sixth > F(".166")
    assert F(5, 3)/2 + 1/(3*a) > 1
    assert 1/a+F(".948") > F("1.68")
    assert 1/(3*a) > F(1,6)
    assert F(3,5) + F(2,10) < 1
    print("signed threshold, prime mass and capacity checks passed")


def check_rows():
    cases = 0
    sizes = [F(i, 40) for i in range(21, 40)]
    for K in (F(5,3), F("1.68"), F("1.75"), F("1.9"), F("1.99")):
        critical = K <= F("1.68")
        theta = F(".948") if critical else 1-(2-K)/50
        x = K/2-1/(3*a)

        def w(t):
            return max(0, 1-a*(K-t))

        def g(t):
            return max(sixth, half+a*(t-K/2)-w(t))

        def d(t):
            return 1/(6*min(t,x)) if critical else max(0, third-g(t))/t

        for t in sizes:
            assert g(t)+d(t)*(K-theta-t) >= sixth
        for n in (2, 3):
            for row in combinations(sizes, n):
                rem = K-sum(row)
                if rem < 0:
                    continue
                low = [t for t in row if t <= theta]
                floors = active = high = 0
                weight = F(0)
                for t,v in combinations(row,2):
                    affine = 1-a*(K-t-v)-w(t)-w(v)
                    weight += max(third, affine)
                    if v > theta and critical:
                        assert n == 2 and a*t == affine
                        high += a*t
                    elif affine <= third:
                        floors += 1
                    else:
                        active += 1-a*K + (a*t-w(t)) + (a*v-w(v))
                assert weight == high + floors*third + active <= one
                for mask in product((0,1), repeat=len(low)):
                    costs = [g(t)+d(t)*(K-2*t-rem*b) for t,b in zip(low,mask)]
                    if n != len(low):
                        assert n == 2 and len(low) == 1
                        v,t = row
                        costs[0] += a*v-g(v)-d(v)*(t-v) if critical else g(one)
                    assert min(costs) >= 0 and sum(costs) >= weight > 0
                    assignments = [z*weight/sum(costs) for z in costs]
                    assert sum(assignments) == weight
                    assert all(0 <= z <= min(1,c) for z,c in zip(assignments,costs))
                    cases += 1
    print("finite row and assignment checks passed", cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for assertions")
    check_constants()
    check_rows()

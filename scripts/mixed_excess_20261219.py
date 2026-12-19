"""Rational checks for simultaneous prime and cofactor excess in the lower band."""
from fractions import Fraction as Q
from joint_excess_20261219 import ceil, g_upper, log_bounds, scale

mesh = 2000
kappa = Q(101, 100)
multiplier = Q(105, 100)


def margin(lo, hi):
    a = hi - 1 + Q(1, 10000)
    z = Q(615, 1000) if hi <= Q(171, 100) else Q(3, 4)
    c = a / (2 * (3 * z - hi))
    assert 2 * z + Q(1, 2) >= hi
    assert Q(1, 2) < a < 1 and 3 * z > hi
    I = Q(1, 2) - a / 2 * log_bounds(Q(2))[0] + c * (
        z * log_bounds(2 * z)[1] - z + Q(1, 2))
    X = 1 - a - a * log_bounds(1 / a)[0]

    def triple(v):
        return (v - a + c * (z - Q(1, 2) + max(z + Q(1, 2) - v, 0))) / 2

    n = (hi - 1) * mesh
    assert n.denominator == 1
    total = 0
    v = Q(1)
    for j in range(1, int(n) + 1):
        w = 1 + Q(j, mesh)
        h = min(w - a, a)
        if v < hi - Q(1, 2):
            h = max(h, triple(v), triple(w))
        total += ceil(scale * h) * g_upper(w if w <= Q(3, 2) else v)
        v = w
    H = Q(total, mesh * scale**2)
    return lo - Q(1, 2) - a - kappa * I - multiplier * (H + X) - Q(2, 10000)


if __name__ == "__main__":
    lo = Q(5, 3)
    for k in [1670, 1675, 1680, 1690, 1700, 1710, 1720, 1740, 1770, 1812]:
        hi = Q(k, 1000)
        result = margin(lo, hi)
        print(lo, hi, "margin in millionths >", int(result * 10**6))
        assert result > Q(25, 10000)
        lo = hi


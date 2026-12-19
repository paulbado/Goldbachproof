"""Rational checks for the joint prime and cofactor excess."""
from fractions import Fraction as Q
from functools import lru_cache

a = Q(94, 100)
z = Q(3, 4)
kappa = Q(1001, 1000)
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
scale = 10**13
mesh = 10000


@lru_cache(None)
def log_bounds(x):
    assert 1 <= x <= 2
    y = (x - 1) / (x + 1)
    lo = 2 * sum(y**j / j for j in range(1, 22, 2))
    hi = lo + 2 * y**23 / (23 * (1 - y**2))
    return lo, hi


def ceil(x):
    return -((-x.numerator) // x.denominator)


def g_upper(v):
    # On [1, 3/2] the profile increases, then it decreases.
    x = 2 * v - 1 if v <= Q(3, 2) else 1 / (v - 1)
    return ceil(scale * log_bounds(x)[1] / v)


def envelope_upper(v, c):
    t = v - a
    return ceil(scale * max(t, (t + c * (Q(1, 4) + max(0, Q(5, 4) - v))) / 2))


def cost_upper(K):
    c = (a / 2) / (3 * z - K)
    n = (K - 1) * mesh
    assert n.denominator == 1
    total = 0
    v = Q(1)
    h = envelope_upper(v, c)
    for j in range(1, int(n) + 1):
        w = 1 + Q(j, mesh)
        h2 = envelope_upper(w, c)
        # The envelope is convex, hence bounded by the endpoint maximum.
        total += max(h, h2) * g_upper(w if w <= Q(3, 2) else v)
        v, h = w, h2
    return Q(total, mesh * scale**2)


tail = 1 - a - a * log_bounds(1 / a)[0]
T_slope = 1 - 16 * tail
num = z * log_bounds(2 * z)[1] - z + Q(1, 2)
c_slope = (a / 2) / (3 * z - 2)**2
I_slope = num * c_slope
H_slope = ((1 - a / 2) * log_bounds(Q(1000, 812))[1]
           + c_slope / 2 * (Q(41, 100)**2 / 4 + Q(1, 4)**3 / 3))
assert c_slope == Q("7.52")
assert T_slope - kappa * I_slope - Q(19, 10) * H_slope > Q(1, 100)


def margin(K, multiplier):
    T = (K - Q(1, 2) - a - (12 + 16 * (K - Q(5, 3))) * tail
         + 16 * (1 - a)**3 / 6)
    I = (a - Q(1, 2) - a / 2 * log_bounds(2 * a)[0]
         + a / 2 * log_bounds(1 / a)[1] + a / 2 * num / (3 * z - K))
    return T - kappa * I - Q(120, 10**6) - multiplier * cost_upper(K)


if __name__ == "__main__":
    for k, l in [(1812, 1001), (1815, 1020), (1820, 1050), (1850, 1230),
                 (1890, 1450), (1900, 1500), (1920, 1600), (1950, 1730),
                 (1970, 1810), (2000, 1900)]:
        result = margin(Q(k, 1000), Q(l, 1000))
        print(k, l, "margin in millionths >", int(result * 10**6))
        assert result > Q(500, 10**6)


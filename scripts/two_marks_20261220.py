"""Integer/rational verifier for the K=5/3 two-mark certificate.

Run with Python 3.9+ (standard library). No external data or solver.
This certifies the cover and its projected cost, not the distribution hypothesis.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Enable assertions")

SCALE = 10**9
# Integers represent coefficients divided by SCALE.
# wb[i] = (w_i(i), w_i(i+1), B_i(i), B_i(i+1)).
lambda_mu = [1625437, 2420241]
wb = {
    10: (650716029, 851809256, -9560842, 6430532),
    11: (1107435695, 1176788874, 35063622, 42769531),
    12: (1176019808, 1217686597, 42769531, 47399174),
    13: (1219594684, 1261640982, 47610012, 52281823),
    14: (1315074232, 1330270880, 58242133, 62075789),
    15: (1349114561, 1355682596, 64403540, 69123901),
    16: (1355376919, 1340327516, 69123901, 72621556),
    17: (1340058521, 1307793421, 72621556, 75043230),
    18: (1307548880, 1261687292, 75043230, 76486739),
    19: (1261458035, 1205117859, 76486739, 77013219),
    20: (1205076318, 1141069105, 77013219, 76652902),
    21: (1142189146, 1069581923, 76652902, 71812420),
    22: (1069581923, 1001815181, 71812420, 66971939),
    23: (1004741131, 637516014, 66971939, 50427655),
    24: (635457018, 502379605, 50427655, 42119356),
    25: (502576786, 369499372, 42119356, 33022334),
    26: (375480700, 8255583, 33022334, 0),
}
cpair = {
    (10,10): 57598112,
    (10,11): 402892012,
    (10,12): 468768326,
    (10,13): 490393208,
    (10,14): 529029268,
    (10,15): 668239258,
    (10,16): 654669678,
    (11,11): 404841480,
    (11,12): 403131360,
    (11,13): 413437762,
    (11,14): 409819878,
    (11,15): 234998114,
    (12,12): 408261720,
    (12,13): 422543173,
    (12,14): 343943563,
    (13,13): 400074938,
}


lam, mu = lambda_mu
assert mu >= 0
assert set(wb) == set(range(10, 27))
assert all(min(wb[i][2:]) >= 0 for i in wb if i + 1 + 10 > 27)
assert all(10 <= i <= j and i+j < 27 and c >= 0
           for (i,j), c in cpair.items())


def check_neighborhood():
    """Bounds for the short right neighborhood and nonsmooth rows."""
    assert 0 <= lam < F(2,1000)*SCALE and 0 <= mu < F(25,10000)*SCALE
    assert max(cpair.values()) < F(67,100)*SCALE
    for i,(w0,w1,b0,b1) in wb.items():
        assert min(b0,b1) > -F(1,100)*SCALE
        assert max(abs(b0),abs(b1)) < F(78,1000)*SCALE
        assert abs(w1-w0) < F(37,100)*SCALE
        for s in (0,F(501,10)-i):
            assert abs((w1-w0) - s*(b1-b0)) < F(45,100)*SCALE
        if i==10:
            assert min(w0,w1) > F(65,100)*SCALE and max(b0,b1) < F(7,1000)*SCALE
        if 11<=i<=20:
            assert min(w0,w1) > SCALE


def cover():
    """Check all integer vertices of the relaxed polytope, allowing ties."""
    count = 0
    lower = None
    # Tail count 0 or 1, with total tail weight in [27*tail,30*tail].
    for tail in (0, 1):
        low, high = 50 - 30*tail, 50 - 27*tail
        for size in range(high//10 + 1):
            for cells in combinations_with_replacement(wb, size):
                if sum(cells) > high:
                    continue
                paircost = sum(cpair.get((i,j), 0)
                               for k,i in enumerate(cells) for j in cells[k+1:])
                for bits in product((0,1), repeat=size):
                    total = sum(cells) + sum(bits)
                    for s in range(max(0, low-total), high-total+1):
                        score = 4*lam*s + mu*(4*s*s-1) - 4*paircost
                        for i,b in zip(cells,bits):
                            w0,w1,b0,b1 = wb[i]
                            score += 4*((w0,w1)[b] - s*(b0,b1)[b]) - abs(b1-b0)
                        count += 1
                        lower = score if lower is None else min(lower,score)
    return count, F(lower,4*SCALE)


def log_bounds(i):
    """Alternating series for log(1+1/i)."""
    upper = sum(F((-1)**(k+1), k*i**k) for k in range(1,14))
    return upper - F(1,14*i**14), upper


def projected_cost():
    """Exact rational upper bound using affine integrals and Jensen."""
    out = {'small': F(10*lam + 150*mu), 'single': F(0),
           'mixed': F(0), 'medium pairs': F(0)}
    for i,(w0,w1,b0,b1) in wb.items():
        # For a linear function a(x) through a0,a1, I = integral a(x) dx/x
        # equals (a1-a0) + (a0 - i*(a1-a0))*log(1+1/i).
        def integral(a0,a1):
            return [a1-a0 + (a0-i*(a1-a0))*L for L in log_bounds(i)]
        out['single'] += max(integral(w0,w1))
        lower_B = min(integral(b0,b1))
        if i+1+10 <= 27:
            out['mixed'] -= 10*lower_B
        else:
            out['mixed'] += F(b0+b1,2) - 27*lower_B
    for (i,j),c in cpair.items():
        if i+j+2 <= 27:
            area_weight = log_bounds(i)[0] * log_bounds(j)[0]
        else:
            assert i+j == 26
            # 1/(xy) is jointly convex. Triangle area 1/2,
            # centroid (i+1/3, j+1/3).
            area_weight = F(9,2*(3*i+1)*(3*j+1))
        out['medium pairs'] -= F(c, 1+(i==j)) * area_weight
    return {k:v/SCALE for k,v in out.items()}


if __name__ == '__main__':
    check_neighborhood()
    n, lower = cover()
    parts = projected_cost()
    cost = sum(parts.values())
    print(f'{n} vertices; minimum relaxed score = {float(lower):.12f}')
    for k,v in parts.items():
        print(f'{k:16s}  {float(v): .12f}')
    print(f'cost upper bound = {float(cost):.12f}')
    print(f'gap lower bound  = {float(lower-cost):.12f}')
    assert lower > F(99999,100000)
    assert cost < F(997372052527,10**12)
    assert lower == F(999999996,10**9)
    assert lower-cost > F(26279,10**7)
    assert lower-cost-F(225,100000) > F(3779,10**7)


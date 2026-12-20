"""Integer/rational verifier for the two-mark extension to K=2.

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
lambda_mu = [0, 2268860]
wb = {
    10: (572730000, 634312891, -13936833, -13936833),
    11: (891272763, 1033718045, 11451408, 23761225),
    12: (1195145040, 1255486246, 41846087, 48369461),
    13: (1308836923, 1328867434, 54016218, 58379829),
    14: (1334646328, 1334082262, 58937945, 62334198),
    15: (1336065399, 1319125948, 62468828, 65046658),
    16: (1320635474, 1290398466, 65150323, 67028051),
    17: (1291506622, 1250164053, 67106760, 68301069),
    18: (1250940860, 1200597194, 68359214, 68881319),
    19: (1200614419, 1148927748, 68886643, 69136889),
    20: (1149559566, 1091826619, 69176016, 68941794),
    21: (1092902494, 1026229560, 68941794, 64404074),
    22: (1026229560, 964094345, 64404074, 59866354),
    23: (1010709963, 771855818, 61528901, 50083715),
    24: (772039344, 533185199, 50083715, 37904424),
    25: (533440145, 294585999, 37904424, 24705348),
    26: (297462567, 58608421, 24705348, 0),
    27: (52432084, 0, 0, 0),
    28: (0, 0, 0, 0),
    29: (0, 93023256, 0, 0),
}
cpair = {
    (10,10): 0,
    (10,11): 209763147,
    (10,12): 463606086,
    (10,13): 565785637,
    (10,14): 618188327,
    (10,15): 659443962,
    (10,16): 649853203,
    (11,11): 277371864,
    (11,12): 464676342,
    (11,13): 562747262,
    (11,14): 550310507,
    (11,15): 475378180,
    (12,12): 417258503,
    (12,13): 292964658,
    (12,14): 219716753,
    (13,13): 169856198,
}


lam, mu = lambda_mu
assert mu >= 0
assert set(wb) == set(range(10, 30))
assert all(min(wb[i][2:]) >= 0 for i in wb if i + 1 + 10 > 27)
assert all(10 <= i <= j and i+j < 27 and c >= 0
           for (i,j), c in cpair.items())


def cover():
    """Integer endpoints, or one coordinate 1/4 above an integer."""
    assert lam >= 0
    for i in range(27,30):
        assert min(wb[i][:2]) >= 0 and wb[i][2:] == (0,0)
    # A nonsmooth row has exposed sum at most 20.25.
    assert min(wb[10][:2]) > 0 and max(wb[10][2:]) <= 0 and cpair[10,10] == 0
    for i in range(11,21):
        assert min(wb[i][:2]) > F(85,100)*SCALE
        assert max(wb[i][2:]) < F(7,100)*SCALE
    count = 0
    lower = None
    for size in range(6):
        for cells in combinations_with_replacement(wb, size):
            if sum(cells) > 50:
                continue
            paircost = sum(cpair.get((i,j), 0)
                           for k,i in enumerate(cells) for j in cells[k+1:])
            for bits in product((0,1), repeat=size):
                s = 50 - sum(cells) - sum(bits)
                if s < 0:
                    continue
                # -2 means all integral, -1 means s+1/4, otherwise x_j+1/4.
                for j in range(-2,size):
                    if j>=0 and bits[j]:
                        continue
                    S = 4*s + (j == -1)
                    score = 4*lam*S + mu*(S*S-4) - 16*paircost
                    for k,(i,b) in enumerate(zip(cells,bits)):
                        w0,w1,b0,b1 = wb[i]
                        T = 4*b + (k==j)
                        score += 4*(4*w0+T*(w1-w0)) - S*(4*b0+T*(b1-b0))
                        score -= 4*abs(b1-b0)
                    count += 1
                    lower = score if lower is None else min(lower,score)
    return count, F(lower,16*SCALE)


def high_band(K):
    """Upper bound on .9 + 5 log(1 + .04/(.6-84K/390)) - K."""
    x = F(4,100)/(F(6,10)-F(84,390)*K)
    assert 0 < x < 1
    upper = sum((-1)**(j+1)*x**j/j for j in range(1,18))
    return F(9,10) + 5*upper - K


def log_bounds(i):
    """Alternating series for log(1+1/i)."""
    upper = sum(F((-1)**(k+1), k*i**k) for k in range(1,14))
    return upper - F(1,14*i**14), upper


def projected_cost():
    """Exact rational upper bound using affine integrals and Jensen."""
    out = {'small': F(10*lam + 150*mu), 'single': F(0),
           'mixed': F(0), 'medium pairs': F(0), 'terminal': F(0)}
    for i,(w0,w1,b0,b1) in wb.items():
        # For a linear function a(x) through a0,a1, I = integral a(x) dx/x
        # equals (a1-a0) + (a0 - i*(a1-a0))*log(1+1/i).
        def integral(a0,a1):
            return [a1-a0 + (a0-i*(a1-a0))*L for L in log_bounds(i)]
        if i >= 27:
            out['terminal'] += 9*max(integral(w0,w1))
            continue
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
    n, lower = cover()
    parts = projected_cost()
    cost = sum(parts.values())
    print(f'{n} vertices; minimum relaxed score = {float(lower):.12f}')
    for k,v in parts.items():
        print(f'{k:16s}  {float(v): .12f}')
    print(f'cost upper bound = {float(cost):.12f}')
    print(f'gap lower bound  = {float(lower-cost):.12f}')
    assert lower > F(99999,100000)
    assert cost < F(99201,100000)
    assert lower-cost > F(799,100000)
    for K in (F(67,40), F(2)):
        v = high_band(K)
        print(f'K={K}: high-band upper bound {float(v):.12f}')
        assert v < -F(18,10000)


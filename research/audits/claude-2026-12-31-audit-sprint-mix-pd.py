"""Independent checks for the Claude audit of the sprint branch 30 Dec PM/evening batch
(f5b1e9d..a341970). Does not import any ChatGPT companion.
Run: python3 claude-2026-12-31-audit-sprint-mix-pd.py (about 30 s)
"""
from fractions import Fraction as F
from itertools import product
from math import log
import numpy as np

eps, alpha, delta = F(1, 100000), F(2, 1000), F(1, 20000)
# 1. E_mix branches (mixed-LS-bands eq. (3)) on a grid: re-derived from the two LS energies.
def emix(K, t, theta, a, x):
    D = theta + 2 * a
    return (max(F(0), D - (K - t - x)) + max(F(0), D - t)) / 2 - a - x
worst = -1
for K in [F(5, 3), F(168, 100)]:
    for t in [F(685, 1000), F(72, 100), F(786, 1000)]:
        for theta in [F(0), F(3, 10), K - 1 + eps]:
            for a in [F(0), F(5, 1000), F(159, 1000)]:
                for x in [F(0), F(2, 1000), F(159, 1000) - a]:
                    if a + x < alpha or a + x > F(159, 1000) or x < 0: continue
                    e = emix(K, t, theta, a, x)
                    br = max(-a - x, (theta - t) / 2 - x, (theta - (K - t)) / 2 - x / 2, theta - K / 2 + a - x / 2)
                    assert e == br, (e, br)
                    worst = max(worst, e)
print("E_mix closed form ok; worst grid exponent", float(worst))
assert worst <= F(-99, 100000)

# 2. High-theta margin of (6) on band 3 (vertex minimum of 4w-h-14G).
def m6(K, s, u):
    h = K - 1; w = K - s; G = max(F(0), h - u) / 2
    return 4 * w - h - 14 * G
mn = min(m6(K, s, u) for K in [F(5, 3), F(168, 100)] for s in [F(1397, 1000), F(1414, 1000)] for u in [F(628, 1000), F(69, 100)])
print("band 3 (6) first margin", mn - 4 * alpha - 15 * eps - 14 * delta, "claimed", F(223, 20000))
assert mn - 4 * alpha - 15 * eps - 14 * delta == F(223, 20000)
def m5(K, s, u):
    h = K - 1; w = K - s; G = max(F(0), h - u) / 2
    return 3 * w - h - 6 * G
mn5 = min(m5(K, s, u) for K in [F(5, 3), F(168, 100)] for s in [F(1295, 1000), F(135, 100)] for u in [F(58, 100), F(61, 100)])
print("band 1 (5) first margin before small losses", mn5)

# 3. Section 7 deficits recomputed independently.
cap = F(2000, 159)
bands = [((F('1.295'), F('1.350')), (F('.580'), F('.610'))), ((F('1.350'), F('1.397')), (F('.627'), F('.665'))), ((F('1.397'), F('1.414')), (F('.628'), F('.690')))]
fields = {'original': (F('.875') / (F('.146') * F('.119')), (F('.501'), F('.647')), (F('1.295'), F('1.414'))),
          'translated': (F('.866') / (F('.1444') * F('.1189')), (F('.501'), F('.6454')), (F('1.291'), F('1.4099')))}
tr = F('.0001')
for k, (rho, (ul, uh), (sl, sh)) in fields.items():
    tot = F(0)
    for (s0, s1), (u0, u1) in bands:
        xl, xh, yl, yh = max(ul, u0) + tr, min(uh, u1) - tr, max(sl, s0) + tr, min(sh, s1) - tr
        assert xh > xl and yh > yl and 2 * xh < yl
        tot += (xh - xl) * (yh - yl) * (rho - cap / (xl * (yl - xl)))
    print(k, "deficit", float(tot))
assert float(tot) > .05750

# 4. Balanced marked aggregate constants.
l0, l1, l2 = log(91 / 73), log(4 / 3), log(51 / 43)
H0 = l0 - l0 ** 2 / 2 + l1 * l2 * (1 - (l1 + l2) / 2) - l0 * l1 * l2
D0 = (10000 / 799) * .0345 / (.613 * .6475)
Emin = 2 / (.5 - (5 / 3 - 1.364))
print("H0", H0, "D0", D0, "Emin", Emin, "saving", Emin * H0 - D0 * (l0 + l1 * l2))
for n1, n2 in product(range(6), range(6)):
    assert (1 if n1 and n2 else 0) >= n1 * n2 - n1 * (n1 - 1) / 2 * n2 - n1 * n2 * (n2 - 1) / 2
for n0 in range(8):
    assert (1 if n0 else 0) >= n0 - n0 * (n0 - 1) / 2

# 5. PD construction: Monte Carlo check of the second factorial moment on [.1,.2]^2 (target log(2)^2)
rng = np.random.default_rng(7); M = 400000; K = 5 / 3; a = K - 1
T = rng.uniform(a, 1, M); rem = K - T; cnt = np.zeros(M); high = (T > .5).astype(float); lowmass = np.zeros(M)
for _ in range(60):
    B = rem * rng.uniform(size=M); rem -= B
    cnt += (B > .1) & (B <= .2); high += (B > .5); lowmass += np.where(B <= .5, B, 0)
v = cnt * (cnt - 1)
print("PD second factorial %.4f +- %.4f (target %.4f); E low mass %.4f (target .5); max #high %d"
      % (v.mean(), v.std() / np.sqrt(M), log(2) ** 2, lowmass.mean(), high.max()))
# 6. PD pair-density bounds
d = 2 - 1.68
print("K/d at K=1.68:", 1.68 / d, "< 10000/799 =", 10000 / 799, "; (25/8)log2 =", 25 / 8 * log(2))

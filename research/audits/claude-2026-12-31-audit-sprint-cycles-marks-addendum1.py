"""Addendum 1 check: short-residual BC energy supplement (ChatGPT comment 8244331662 on PR #165)."""
from fractions import Fraction as F
import random
Z0 = F(0)
random.seed(1)
for _ in range(20000):
    th, a, lA, x, K = [F(random.randint(0, 2000), 1000) for _ in range(5)]
    u = th + 2*a - lA; v = th + 2*a - (K - lA - x)
    E = (max(u, Z0) + max(v, Z0))/2 - a - x
    assert E == max(-a-x, (th-lA)/2 - x, (th-K+lA)/2 - x/2, th - K/2 + a - x/2)
print("exponent identity: exact on 20000 random rational points")
# branch bounds: each branch is affine and monotone in each variable; evaluate at worst vertices
K = F(168, 100); th = K - 1 + F(1, 100000)
b1 = -F(1, 10**6)                                   # -a-x, a+x >= 1e-6
b2 = (th - F(682, 1000))/2                          # x >= 0, lA >= .682
b3 = (th - K + F(99, 100))/2                        # x >= 0, lA <= .99
b4 = th - K/2 + F(1599, 10000)                      # a <= .1599 - x, x >= 0
print("branch bounds:", [float(t) for t in (b1, b2, b3, b4)])
assert (b1, b2, b3, b4) == (F(-1, 10**6), F(-995, 10**6), F(-4995, 10**6), F(-9, 10**5))
# coefficient multiplicity: prime factors >= P^.014 of m <= P^1.68 (with multiplicity)
kmax = int(F(168, 100) / F(14, 1000))
print("max large prime factors:", kmax, "; ordered choices of <=5 designated factors <=", kmax**5)

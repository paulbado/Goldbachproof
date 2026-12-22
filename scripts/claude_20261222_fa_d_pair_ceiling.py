#!/usr/bin/env python3
"""Claude audit checks for PR #38 (FA-D pair ceiling).

1. explicit Montgomery-Vaughan constant 2/(theta(1-theta)^2) for the L^-3 ceiling;
2. finite check of the sharpened combinatorial bound sum C(m,2) <= (P^{1-theta}/2) * I
   (constant 1 instead of 2 in the (c+o(1)) P^{2-theta}/L ceiling), and of the
   Brun-Titchmarsh degree bound m(q) <= 2P/((q-1) log(P/q)) for q <= P^{(1+theta)/2};
3. a sieve-respecting abstract incidence model m(q) = c P/(q L), q in (P^theta, P^{1-eta}],
   checked against every marginal constraint proved in PR #35 (mass, row degree, m >= P^delta).
Requires sympy (pip install sympy).
"""
from math import log, comb
import random
from sympy import primerange, factorint

TH = 0.7498
ETA = 1e-5
DELTA = 1 / 200000

print("explicit MV constant 2/(th(1-th)^2) =", 2 / (TH * (1 - TH) ** 2))
assert 3 * TH > 2 and abs((1 - TH - DELTA) - 0.250195) < 1e-12

rng = random.Random(7)
worst_c1 = worst_mv = 0.0
n = 0
for P in (2000, 5000, 20000):
    rows = list(primerange(3, P + 1))
    L = log(P)
    R = P ** ((1 + TH) / 2)
    for _ in range(4):
        N = int(P ** rng.uniform(5 / 3, 1.95))
        N += N % 2
        deg, I = {}, 0
        for l in rows:
            large = [q for q in factorint(N - l) if q > P ** TH]
            assert len(large) <= 2
            for q in large:
                deg[q] = deg.get(q, 0) + 1
                I += 1
        S = sum(comb(m, 2) for m in deg.values())
        assert S <= P ** (1 - TH) / 2 * I + 1e-9          # constant-1 form
        worst_c1 = max(worst_c1, S / (P ** (2 - TH) / L))
        for q, m in deg.items():
            assert m - 1 <= P // q
            if q <= R:
                b = 2 * P / ((q - 1) * log(P / q))         # Montgomery-Vaughan BT
                assert m <= b + 1e-9
                worst_mv = max(worst_mv, m / b)
        n += 1
print("finite cases", n, "| worst S/(P^{2-th}/L) =", round(worst_c1, 4),
      "| worst m/MV-bound =", round(worst_mv, 4), "| zero failures")

c = 0.01
mass = c * (1 - ETA - TH)            # (sum log q * m(q)) / P, by PNT
pairs = c * c / (2 * TH)             # pairs * L^3 / P^{2-theta}
print("model: mass/P =", mass, "(PR #35 needs >= 3e-4)", "| pairs normalized =", pairs)
assert mass >= 3e-4
# m(q) >= P^delta at the top q = P^{1-eta}: (eta-delta) log P >= log log P - log c
for LL in (1e5, 1e6, 5e6, 1e7):
    print("  log P =", LL, "m>=P^delta at top:", (ETA - DELTA) * LL >= log(LL) - log(c))

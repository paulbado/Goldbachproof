"""Independent checks for the Claude audit of #121 076cbf1..02d2e90 (30 Dec 2026).
Does not import any ChatGPT companion. Run: python3 claude-2026-12-31-audit-121-slack-coupling.py
"""
from math import log
import numpy as np
from scipy.optimize import linprog
from scipy.integrate import quad

h, eta = 0.5, 0.05
L = [0.05 + 0.05 * i for i in range(9)]
U = [l + 0.05 for l in L]
lam = [log(u / l) for l, u in zip(L, U)]

# 1. Closed form of the residual signed score B_lambda(t) against direct quadrature.
for (t, lm, l, y) in [(.1, .7, .167, .2), (.05, 2.5, .2, .37), (.2, 0, .25, .3), (.12, 1111 / 1500, .17, .21)]:
    Lc = max(l, t, t + eta * lm)
    direct = quad(lambda w: max((w - t) / eta - lm, 0) * 2 / (h - w), max(l, t), y)[0] if max(l, t) < y else 0
    closed = (2 / eta) * ((h - t - eta * lm) * log((h - Lc) / (h - y)) - (y - Lc)) if Lc < y else 0
    assert abs(direct - closed) < 1e-9, (direct, closed)
print("B_lambda closed form: ok")

# 2. Greedy support function of {0<=x_j<=cap_j, sum x_j=A} equals the LP optimum (any signs).
rng = np.random.default_rng(1)
for _ in range(500):
    k = 7; Q = rng.normal(size=k); cap = rng.integers(0, 4, size=k) * 0.05; A = rng.uniform(0, cap.sum())
    r = linprog(-Q, A_eq=[np.ones(k)], b_eq=[A], bounds=list(zip([0] * k, cap)))
    S = A; g = 0.0
    for j in np.argsort(-Q):
        u = min(S, cap[j]); S -= u; g += u * Q[j]
    assert abs(-r.fun - g) < 1e-9
print("greedy support function: ok (500 random cases)")

# 3. First-moment identity m_cj and the two quoted targets.
def m(c, j):
    mu = 1.0
    for k in c: mu *= lam[k]
    from collections import Counter
    for v in Counter(c).values():
        from math import factorial
        mu /= factorial(v)
    cj = c.count(j)
    return mu * (1 + cj / lam[j]) * (U[j] - L[j] - L[j] * lam[j])
t_empty = sum(m((), j) for j in (4, 5, 6, 7))
assert abs(t_empty - 0.01432520517219) < 1e-12
terms = [((0,), 4, 1), ((1,), 4, 1.5), ((4,), 0, 1), ((4,), 1, 1), ((0, 1), 2, 1.25), ((0, 2), 1, .5), ((1, 2), 0, .5)]
seven = sum(b * m(c, j) for c, j, b in terms)
assert abs(seven - 0.01451532267622) < 1e-12
assert max(sum(U[k] for k in c) + U[j] for c, j, b in terms) < h
print("empty-tuple D={4..7} target", t_empty, "; seven-term target", seven)

# 4. Tiny-prime mixed moments (reciprocal measure du/u on (0,d)), d=eta.
d = eta
I = lambda f: quad(lambda u: f(u) / u, 0, d, limit=200)[0]
ER, EZ = I(lambda u: u), I(lambda u: (u / d) ** 2)
ER2 = I(lambda u: u * u) + ER ** 2
ERZ = I(lambda u: u * (u / d) ** 2) + ER * EZ
EZ2 = I(lambda u: (u / d) ** 4) + EZ ** 2
for got, want in [(ER, d), (EZ, .5), (ER2, 1.5 * d * d), (ERZ, 5 * d / 6), (EZ2, .5)]:
    assert abs(got - want) < 1e-9, (got, want)
print("mixed moments E R, E Z, E R^2, E RZ, E Z^2: ok")

# 5. Inclusion bounds used in the marked-slack averaging: a fixed prime of bin j lies in
#    T_c*c_j/n_j of the c-tuples.
from math import comb
for n in range(1, 7):
    for c in range(1, n + 1):
        assert comb(n - 1, c - 1) * n == comb(n, c) * c
print("tuple-share identity: ok")

# 6. Squareful deletion: P/(P^eta-1)+P^(K/2) = o(P/log P) for K<=1.68.
for P in [1e8, 1e12, 1e20]:
    print("deletion ratio at P=%.0e:" % P, (P / (P ** eta - 1) + P ** 0.84) / (P / log(P)))

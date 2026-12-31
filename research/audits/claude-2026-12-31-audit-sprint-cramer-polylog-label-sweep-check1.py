#!/usr/bin/env python3
"""Audit check 1 (Claude audit lane, 2026-12-31 20 UTC run).

Omega short-window saturation (9804385) and progression/cutoff window (87d010d, 084aac5).
 (a) Re-derive the Markov/optimisation bound from first principles in exact rationals.
     The bad fraction is <= (1-theta)/(k'-theta-eta), with theta -> (1+rho)/2.
     Saturation: k' = k.  Progression: k' = (k-.5-eta)/c + .5 + eta, and the BT factor A.
     Then reproduce every tabulated fraction exactly.
 (b) Check the monotonicity of the target p -> (log_p N - .5 - eta) p, used in 87d010d.
 (c) Exact finite check of the single-factor reversal identity
     sum_{N even in block} sum_ell a(N-ell) = sum_n a(n) #{ell : X <= n+ell < X+Y}.
     Uses my own sieve, independent of the companion scripts.
 (d) Finite diagnostic only: the distribution of R_1/P on a window at P = 10007, N ~ P^{5/3}.
This is NOT evidence for the asymptotic analytic inputs (GM Cor. 1.4, dual large sieve).
"""
from fractions import Fraction as F
from math import log, isqrt

# ---------- (a) exact constants ----------
k = F(5, 3); eta = F(1, 500)

def bad_sat(rho):
    th = (1 + rho) / 2                    # endpoint limit of theta
    return (1 - th) / (k - th - eta)

sat_claim = {F(67, 500): F(1299, 3293), F(1, 5): F(600, 1597),
             F(1, 2): F(750, 2744), F(4, 5): F(150, 1147)}
for rho, cl in sat_claim.items():
    v = bad_sat(rho)
    assert v == cl, (rho, v, cl)
    assert v == (1 - rho) / (2 * k - 1 - rho - 2 * eta)   # closed form (1)
    print('saturation rho', rho, 'bad', v, float(v), 'good', float(1 - v))
assert 1 - bad_sat(F(67, 500)) > F(605, 1000)

def bad_prog(rho, c, A):
    th = (1 + rho) / 2
    thr = (k - F(1, 2) - eta) / c + F(1, 2) - th   # required tail/Q - mean shift
    D = (k - F(1, 2) - eta) / c - rho / 2
    v = A * (1 - th) / thr
    assert v == A * (1 - rho) / (2 * D)
    return v

prog_claim = [(F(67, 500), F(6, 5), 1, F(4235, 8132)),
              (F(17, 100), F(6, 5), 1, F(847, 1594)),
              (F(3, 4), F(11, 10), None, F(2313, 4513)),
              (F(4, 5), F(6, 5), None, F(577, 1027))]
for rho, c, A, good in prog_claim:
    if A is None:
        A = 2 / rho                       # Brun-Titchmarsh factor 2/rho0, rho0 -> rho
    g = 1 - bad_prog(rho, c, A)
    assert g == good, (rho, c, g, good)
    print('progression rho', rho, 'c', c, 'good', g, float(g))
# (iii) needs d <= P^sigma with sigma < 1 - rho: .24 < .25 and .19 < .2
assert F(24, 100) < 1 - F(3, 4) and F(19, 100) < 1 - F(4, 5)

# ---------- (b) target monotone in p ----------
for Nexp in (F(5, 3), F(17, 10), F(19, 10)):
    for p in (10**3, 10**5, 10**8):
        N = p ** float(Nexp)
        g = lambda x: (log(N) / log(x) - .5 - float(eta)) * x
        assert g(p * 1.001) > g(p)
print('target (log_p N - .5 - eta)p increasing: checked')

# ---------- sieve ----------
def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

# ---------- (c) exact reversal identity ----------
P = 1009
pr = primes_upto(P)
odd_ell = [l for l in pr if l > 2]
th = F(9, 10)
qs = [q for q in pr if q > 2 and q > P ** 0.9]
L = log(P)
def a(n):
    return sum(log(q) for q in qs if n % q == 0) / L if n % 2 else 0.0
cnt = 0
for X, Y in [(10**5, 40), (123456, 77), (250000, 128)]:
    X += X % 2
    lhs = sum(a(N - l) for N in range(X, X + Y) if N % 2 == 0 for l in odd_ell)
    rhs = 0.0
    for n in range(X - P, X + Y):
        if n % 2:
            mult = sum(1 for l in odd_ell if X <= n + l < X + Y)
            rhs += a(n) * mult
    assert abs(lhs - rhs) < 1e-6 * max(1, abs(lhs)); cnt += 1
print('exact reversal identity: %d windows OK' % cnt)

# ---------- (d) finite diagnostic of R_1/P ----------
P = 10007
pr = primes_upto(P)
odd_ell = [l for l in pr if l > 2]
qbig = [q for q in pr if q * q > P]
res = {q: {} for q in qbig}
for q in qbig:
    d = res[q]
    for l in odd_ell:
        d[l % q] = d.get(l % q, 0) + 1
X = int(P ** (5 / 3)); X += X % 2
vals = []
for N in range(X, X + 2000, 2):
    R1 = sum(log(q) * res[q].get(N % q, 0) for q in qbig)
    vals.append(R1 / P)
K = log(X) / log(P)
mean = sum(vals) / len(vals)
print('finite diagnostic P=%d, K=%.4f: mean R1/P=%.4f max=%.4f target K-.5-eta=%.4f'
      % (P, K, mean, max(vals), K - .5 - float(eta)))
print('check1: all assertions passed')

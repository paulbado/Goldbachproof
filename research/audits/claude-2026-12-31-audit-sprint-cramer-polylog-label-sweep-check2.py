#!/usr/bin/env python3
"""Audit check 2: Omega "Cramer-model" notes d4b623b, 50cbe22, 47ea6e9 (with f474d26).

 (a) Exact exponent bookkeeping in log T for (A), (B), (C), the local L^{-7/5},
     and the arbitrary log-power exceptional set.
 (b) The parameter chain of the model evaluation.
     Q = P exp(-10 L^.1 log L), D_s = exp(5 L^.1 log L), R = exp(L^.1).
     I check s = log D_s / log R = 5 log L >= 4 log L.
     I check the rounding exponent D_s Q / P = exp(-5 L^.1 log L) < 0.
     I check the window range rho in (1/3, 5 sigma / 3) and H = o(X^sigma).
 (c) Independent finite test of the exact interpolation inclusion
         R_u(A,N) - D(A,B) <= R_theta(P,N) <= R_v(B,N) + D(A,B),
     with D(A,B) = sum_{sqrt A < q <= sqrt B} log q (B/q + 1).
     This is my own implementation: residue tables, not factorint.
     I also report the observed ratio D(A,B)/(delta B) against the asymptotic claim <= 4.
Finite tests check arithmetic inclusions only, not MRSTT II / Tao-Teravainen inputs.
"""
from fractions import Fraction as F
from math import log, sqrt, isqrt, exp
import random

# ---------- (a) exponents ----------
model_bias_sq = F(-8, 5)                 # (L^{-4/5} log L)^2
beta = F(3, 20)                          # delta = T^{-3/20}
grid = 1 + 2 * beta                      # O(T delta^-2) grid points
A_exp = grid + model_bias_sq             # union over grid of mean squares
assert A_exp == F(-3, 10) and -2 * beta == F(-3, 10)
print('(A) exponent', A_exp, '= interpolation exponent', -2 * beta)
assert 1 + model_bias_sq == F(-3, 5)     # (B): O_h(T) grid points times T^{-8/5}
print('(B) exponent', 1 + model_bias_sq)
assert 2 * F(-7, 10) == F(-7, 5)         # local note: model error L^{-.7}
# log-power note: delta = b0 = T^{-4/5} log T; grid O(T delta^-2) = T^{13/5}/log^2
g = 1 + 2 * F(4, 5)
assert g == F(13, 5)
for A in (4, 5, 10, 20):
    mean_max_G2 = g - 2 * A              # T^{13/5-2A}/log^2 T
    assert mean_max_G2 < -2 * F(4, 5)    # o(b0^2), needs A >= 4 (A=4: -27/5 < -8/5)
    frac = mean_max_G2 + 2 * F(4, 5)     # Markov at b0 -> T^{21/5-2A}
    assert frac == F(21, 5) - 2 * A
for B in (1, 3, 7, 50):
    A = max(4, (B + F(21, 5)) / 2 + F(1, 10))
    assert F(21, 5) - 2 * A < -B
print('log-power: exception density T^{21/5-2A}; any B reachable by A > (B+21/5)/2')

# ---------- (b) parameter chain, symbolic in Lam = L^.1, l = log L ----------
for L in (1e4, 1e8, 1e20, 1e60):
    l = log(L); Lam = L ** 0.1
    s = 5 * Lam * l / Lam
    assert s >= 4 * l
    assert 5 * Lam * l - 10 * Lam * l < 0     # D_s Q/P -> exp(-5 L^.1 log L)
    # sieve relative error exp(9 - s) = e^9 L^{-5}: o(L^{-4}) eventually
    # top tail L^{-.9} * log(P/Q)/L * L = 10 L^{-.8} log L
print('model chain: s = 5 log L, rounding exponent -5 L^.1 log L, top tail 10 L^-.8 log L')
for sigma in (F(21, 100), F(1, 4), F(1, 2), F(9, 10)):
    lo, hi = F(1, 3), min(F(1), 5 * sigma / 3)
    assert lo < hi
    rho = (lo + hi) / 2
    assert rho * F(3, 5) < sigma         # H = P^rho <= (2X)^{3rho/5} = o(X^sigma)
print('window: 1/3 < rho < 5 sigma/3 nonempty iff sigma > 1/5 (checked on samples)')
assert 5 * F(1, 5) / 3 == F(1, 3)

# ---------- (c) exact inclusion on finite rows ----------
def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

rng = random.Random(31122026)
tests = 0; worst_ratio = 0.0
for X in (2 * 10**5, 3 * 10**6):
    Pmin, Pmax = X ** 0.55, (2 * X) ** 0.6
    pr = primes_upto(int(Pmax * 1.2) + 2)
    odd = [p for p in pr if p > 2]
    for _ in range(4):
        N = 2 * rng.randrange(X // 2, X)
        # incidence list: for each odd prime ell <= Pmax*1.2, the large prime factors q of N-ell
        def R(P, t):
            lo, hi = sqrt(P), P ** t
            tot = 0.0
            for q in pr:
                if q <= lo: continue
                if q > hi: break
                c = sum(1 for l in odd if l <= P and (N - l) % q == 0)
                tot += log(q) * c
            return tot
        for _ in range(6):
            A = rng.uniform(Pmin, Pmax); delta = rng.choice([0.02, 0.05, 0.1])
            B = A * (1 + delta); P = rng.uniform(A, B)
            u = rng.uniform(0.5, 0.95); v = min(1.0, u + rng.uniform(0, delta)); t = rng.uniform(u, v)
            D = sum(log(q) * (B / q + 1) for q in pr if sqrt(A) < q <= sqrt(B))
            lo, mid, hi = R(A, u) - D, R(P, t), R(B, v) + D
            assert lo - 1e-9 <= mid <= hi + 1e-9, (X, N, A, P, B, u, t, v)
            worst_ratio = max(worst_ratio, D / (delta * B))
            tests += 1
print('exact inclusion: %d random (X,N,A,P,B,u,t,v) tests OK; max finite D/(delta B) = %.3f'
      % (tests, worst_ratio))
print('(finite D/(delta B) may exceed 4 at small X; the note claims <= 4 only for large X)')
print('check2: all assertions passed')

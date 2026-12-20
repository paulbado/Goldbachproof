"""Enclose B(4001) of crt-frequencies, conditional on check_crt_prefix.cpp.
Python 3.9+, NumPy (int64 only). Run with assertions. See chatgpt-2026-12-20-b-actual.md
for error propagation. The finite kernel has H<2: no Poisson shortcut.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from itertools import combinations
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

P, N, t = 4001, 2084940, 3251
S, T, U = 10**21, 10**16, 10**24
I = [i for i in range(3, P+1, 2)
     if all(i % d for d in range(3, isqrt(i)+1, 2))]
qs = [q for q in I if q > t and N % q]
assert len(I) == 550 and len(qs) == 93 and t < P < 2*t
assert len(I)*T < 2**63 and P*P < S//100


def scaled_log(q):
    def atanh2(x):
        return sum(2*x**j/j for j in range(1, 63, 2))
    k = q.bit_length()-1
    assert 13*3*S < 3**63
    return int(S*(k*atanh2(F(1, 3)) + atanh2(F(q-2**k, q+2**k))))


def arctan_reciprocal(n):
    return sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(24))


# Machin and alternating-series bounds. Absolute argument error < 4/U.
PI = int(U*(16*arctan_reciprocal(5)-4*arctan_reciprocal(239)))
assert 20*U < 5**49 and U*4**49 < factorial(49)


def root(i, q):
    """cos and sin, each in T units with error < 2 units."""
    x = 2*PI*min(i, q-i)//q
    assert 0 <= x < 4*U
    term, c, s = U, U, 0
    for j in range(1, 49):
        term = term*x//(j*U)
        v = -term if j % 4 >= 2 else term
        if j % 2:
            s += v
        else:
            c += v
    if 2*i > q:
        s = -s
    return c*T//U, s*T//U


def height_floor():
    x = P**999*S**1000//t**1000
    lo, hi = S, 2*S
    assert lo**1000 <= x < hi**1000
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**1000 <= x:
            lo = mid
        else:
            hi = mid
    return lo


H = height_floor()
indices = N-np.array(I, dtype=np.int64)


def column(q):
    # Approximate z_h = c_{h/q} e(Nh/q) and the phase h/q in S units.
    roots = np.array([root(i, q) for i in range(q)], dtype=np.int64)
    assert np.abs(roots).max() <= T
    logq = scaled_log(q)
    out = [None]
    for a in range(1, q, 256):
        h = np.arange(a, min(a+256, q), dtype=np.int64)
        k = (h[:, None]*indices) % q
        sums = roots[k].sum(axis=1, dtype=np.int64)
        for j, (c, s) in zip(h, sums):
            out.append((int(j)*S//q, int(c)*logq//(P*q*T), int(s)*logq//(P*q*T)))
    return out


def triangle(rows):
    # Ordered distinct vertices, both orientations. Entire kernel is linear
    # on either side of distance 1/2, since S <= H < 2*S.
    left = acc = c0 = s0 = c1 = s1 = l0 = l1 = u0 = u1 = 0
    for a, c, s in rows:
        while left < len(rows) and 2*(a-rows[left][0]) > S:
            b, v, w = rows[left]
            l0 += v
            l1 += b*v
            u0 += w
            u1 += b*w
            left += 1
        near = S*S-H*a
        far = S*S-H*(S-a)
        re = near*(c0-l0)+H*(c1-l1)+far*l0-H*l1
        im = near*(s0-u0)+H*(s1-u1)+far*u0-H*u1
        acc += c*re+s*im
        c0 += c
        c1 += a*c
        s0 += s
        s1 += a*s
    return 2*H*acc


def edge(x, y):
    a, c, s = x
    b, v, w = y
    dist = min(abs(a-b), S-abs(a-b))
    return H*(S*S-H*dist)*(c*v+s*w)


def removed(q, r, cols):
    # Conjugate the second frequency. With 1<P/t<2 all exclusions
    # reduce to one of M*(hr +/- jq) = +/-1 modulo qr, M in {1,N}.
    bad = set()
    for M in (1, N):
        for k in (-1, 1):
            h = k*pow(M*r, -1, q) % q
            for sign in (-1, 1):
                j = k*pow(sign*M*q, -1, r) % r
                assert (M*(h*r+sign*j*q)-k) % (q*r) == 0
                bad.add((h, j))
    assert len(bad) == 8
    return 2*sum(edge(cols[q][h], cols[r][j]) for h, j in bad)


def main():
    cols = {q: column(q) for q in qs}
    rows = sorted(x for col in cols.values() for x in col[1:])
    tiny = rows[::4500]
    assert triangle(tiny) == 2*sum(edge(x, y) for x, y in combinations(tiny, 2))
    total = triangle(rows)-sum(triangle(c[1:]) for c in cols.values())
    excl = sum(removed(q, r, cols) for q, r in combinations(qs, 2))
    approx = F(total-excl, S**5)
    # Euclidean coefficient error at most eps, kernel error at most 12/S.
    eps = F(1, 10**18)
    assert 2*(F(1, S)+F(2*len(I)*9, P*t*T)+F(2*len(I), S*P*t)) < eps
    mass = sum(F(abs(c)+abs(s), S) for _, c, s in rows)
    delta = len(rows)*eps
    error = 2*delta*(2*mass+delta)+F(12, S)*(mass+delta)**2
    scale = 10**10
    lo = (approx-error)*scale
    hi = (approx+error)*scale
    assert 905852 < lo <= hi < 905854
    print("P =", P, "N =", N, "t =", t, "moduli =", len(qs), "vertices =", len(rows))
    print("B(4001) in [905852,905854] * 10^(-10)")
    print("Additional decimal diagnostics only:", float(approx), "+/-", float(error))


if __name__ == "__main__":
    main()

"""Finite checks of the arithmetic identities in the local GRH argument.

These checks do not certify any of the asymptotic analytic estimates.
Run with python3 scripts/square_root_windows_20261220.py.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def mobius(n):
    m = 1
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            m = -m
        p += 1
    return -m if n > 1 else m


def ramanujan(v, n):
    return sum(k * mobius(v // k) for k in range(1, v + 1)
               if v % k == n % k == 0)


def phi(v):
    return sum(gcd(u, v) == 1 for u in range(v))


def rational_projection():
    # The branch rule must work even when v contains powers and a tuple
    # has repeated primes. Test all orders of up to four coordinates.
    ncases = 0
    for v in range(1, 91):
        denom = phi(v)
        for m in range(1, 5):
            for row in product((2, 3, 5, 7, 11), repeat=m):
                r, h, rest = v, 1, 1
                for p in row:
                    if r % p == 0:
                        h *= p
                        r //= p
                    else:
                        rest *= p
                n = prod(row)
                assert r*h == v and n == h*rest
                assert h == gcd(n, v) and gcd(rest, r) == 1
                assert Q(ramanujan(v, n), denom) == Q(mobius(r), phi(r))
                ncases += 1
    print("Rational phases checked", ncases)


def small_classes():
    # For each fixed q, v and N mod q test every subinterval using
    # the range of the prefix discrepancies, all scaled by q.
    ncases = 0
    for v in range(1, 24):
        values = [ramanujan(v, i) for i in range(120)]
        for q in (2, 3, 7, 11, 17, 23, 29):
            if gcd(q, v) != 1:
                continue
            for n in range(q):
                x = low = high = 0
                for i, a in enumerate(values):
                    x += a * (q * ((n-i) % q == 0) - 1)
                    low, high = min(x, low), max(x, high)
                assert high - low <= 2*v*v*q
                ncases += 1
    print("CRT prefix ranges checked", ncases)


def sparse_heights():
    # A translated Fourier frequency is absorbed into the coefficients.
    # Real rational coefficients suffice for this orthogonality test.
    for heights in ([19], [19, 20, 21, 37, 53, 77, 157], list(range(15, 112, 3))):
        w = {n: Q((n*n + 3*n) % 11 - 5, 5) for n in heights}
        for v in range(1, 54):
            grouped = v*sum(sum(w[n] for n in heights if n % v == a)**2
                            for a in range(v))
            direct = v*sum(w[n]*w[k] for n in heights for k in heights
                           if (n-k) % v == 0)
            assert direct == grouped
            assert direct <= v*sum((n-k) % v == 0 for n in heights for k in heights)
    print("Sparse orthogonality checked")


if __name__ == "__main__":
    rational_projection()
    small_classes()
    sparse_heights()

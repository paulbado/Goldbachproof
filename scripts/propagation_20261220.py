"""Finite tests for the translated prime sample at a prescribed height.

Run from the repository root with Python 3. These tests check exact arithmetic,
not the analytic bounds on the errors, GRH or the asymptotic statements.
"""
from fractions import Fraction as Q
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def is_prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def factors(n):
    assert n >= 1
    out = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def mobius(v):
    ps = factors(v)
    return (-1)**len(ps) if len(set(ps)) == len(ps) else 0


def phi(v):
    return sum(gcd(k, v) == 1 for k in range(v))


def ramanujan(v, n):
    return sum(d * mobius(v // d) for d in range(1, v + 1)
               if v % d == n % d == 0)


def projection():
    total = 0
    for w, R in [(2, 17), (3, 34), (5, 74)]:
        W = prod(p for p in range(2, w + 1) if is_prime(p))
        assert W <= R
        B = Q(W, phi(W))
        divs = [e for e in range(1, W + 1) if W % e == 0]
        assert sum(1 / Q(phi(e)) for e in divs) == B
        weights = {i: Q(i % 7 - 3, 3) for i in range(203, 248)
                   if gcd(W, i) == 1}
        for j in (-5, -3, -1, 1, 2, 5):
            h = W * j
            def wave(v):
                return sum(a * ramanujan(v, i+h) for i, a in weights.items())
            direct = sum(Q(mobius(v), phi(v))*wave(v) for v in range(1, R+1))
            grouped = B * sum(weights.values())
            for d in range(2, R+1):
                if gcd(d, W) > 1:
                    continue
                assert len({s*W % d for s in range(d) if gcd(s,d)==1}) == phi(d)
                part = sum(1 / Q(phi(e)) for e in divs if e*d <= R)
                grouped += Q(mobius(d), phi(d)) * part * wave(d)
            assert direct == grouped
            total += 1
    print("Exact projections", total)


def translated_rows():
    # A small example. Integer exponents avoid rounding cutoffs.
    P = 1009
    N = 200000
    assert P**5 <= N**3 and N <= P**2 and N % 2 == 0
    moduli = [q for q in range(2, P) if q**8 > P**5 and is_prime(q)]
    rows = []
    witnesses = []
    for i in range(2, P+1):
        fs = factors(i)
        if 2 <= len(fs) <= 4 and fs[0]**500 > P**37:
            rows.append(i)
        if (len(fs) == 2 and fs[0] < fs[1] and fs[0]**10 > P
                and gcd(i,N)==1 and factors(N-i)[-1] > P):
            witnesses.append(i)
    assert rows and witnesses
    mask = set(rows)
    checks = transfers = 0
    for h in (-90,-60,-30,30,60,90):
        picked = [i for i in rows if 3 <= i+h <= P and is_prime(i+h)]
        primes = [p for p in range(3,P+1) if is_prime(p) and p-h in mask]
        assert [i+h for i in picked] == primes
        for q in moduli:
            before = sum((N-i) % q == 0 for i in picked)
            after = sum((N+h-p) % q == 0 for p in primes)
            assert Q(len(picked),q)-before == Q(len(primes),q)-after
            checks += 1
        marks = []
        for i in witnesses:
            if 3 <= i+h <= P and is_prime(i+h):
                r = factors(N-i)[-1]
                assert r > P and (N+h-(i+h)) % r == 0
                marks.append(r)
        assert len(set(marks)) == len(marks)
        transfers += len(marks)
    assert transfers > 0
    print("Prime-modulus comparisons", checks, "transferred witnesses", transfers)


def exponents():
    theta = Q(4,5)
    w = theta/8
    r = theta/4
    j = theta-w
    assert w < r and 2*r < j
    assert j == Q(".70") > Q(".69") > Q(1,2) > theta/2
    assert Q(".09077") > Q(".0907") > Q(".0906")
    assert Q(".3448") > Q(".3447")
    print("Exponent and threshold comparisons passed")


if __name__ == "__main__":
    projection()
    translated_rows()
    exponents()

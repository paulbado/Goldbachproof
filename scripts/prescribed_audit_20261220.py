"""Check selected large heights, exact bounds, and all small heights. Requires SymPy."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
from re import fullmatch, search
from sys import argv

from sympy import isprime, primerange

if not __debug__:
    raise RuntimeError("Enable assertions")

A = 4 * 10**18
P = 2000000011
T = P**2 - 1
U = A + 2 * 10**9


def small():
    h = 63274
    largest = [0] * (h + 1)
    primes = []
    for p in range(2, h + 1):
        if not largest[p]:
            for j in range(p, h + 1, p):
                largest[j] = p
            if 3 <= p <= isqrt(h):
                primes.append(p)
    for c in (1, 3):
        fails = [n for n in range(6, h + 1, 2)
                 if not any(largest[n-p]**5 > c**5*n**3
                            for p in primes if p*p <= n)]
        print("multiplier", c, "exceptions", fails)
        if c == 1:
            assert fails == [6, 8, 12, 18, 30]
        else:
            assert fails[-1] == 220
    assert 63276 > 4**2 and 63276**2 > 4**5  # sqrt n < n/4, n^.6 < n/4


def rank(path):
    assert all(P % d for d in range(2, isqrt(P) + 1))
    assert all((2*10**9+j) % p == 0 for j, p in zip(range(1, 11, 2), [3,17,5,3,7]))
    assert T < 2**64 and (A+2-9781)**5 > 3**5*T**3
    pat = r"N = (\d+)\.\.(\d+) by 2, count (\d+), max least summand (\d+) at (\d+)"
    a, b, h, m, n = map(int, search(pat, Path(path).read_text()).groups())
    assert (a, b, h, m, n) == (A+2, T, 22000000060, 4937, 4000000043520061696)
    assert a <= n <= b and n % 2 == 0
    ps = list(primerange(3, 9782))
    assert len(ps) == 1205

    def first(x):
        return next(p for p in ps if isprime(x-p))

    assert first(n) == m
    ids = {0, h-1}
    for i in range(2**27, h, 2**27):
        ids.update([i-1, i])
    assert len(ids) == 328 and all(first(a+2*i) <= m for i in ids)
    print("Rank check,", len(ids), "boundaries and the extreme", n, "=", m, "+", n-m)


def billion(path):
    lines = Path(path).read_text().splitlines()
    assert lines[0] == f"N {A+2}..{U} step 2, count 1000000000"
    pat = (r"range (\d+)\.\.(\d+), prime indices (\d+), representations (\d+), "
           r"min (\d+) at (\d+), largest minimum (\d+) at (\d+)")
    rows = [tuple(map(int, fullmatch(pat, line).groups()))
            for line in lines if line.startswith("range ")]
    assert rows == [
        (3, 9999, 1228, 57341348459, 10, 4000000000933688398, 4801, 4000000001938673762),
        (400000001, 400099999, 5032, 234954659516, 93, 4000000000783782964,
         400012891, 4000000001782381682)]
    for lo, hi, count, total, minimum, pos, worst, at in rows:
        ps = list(primerange(lo, hi+1))
        assert len(ps) == count and minimum*10**9 <= total <= count*10**9
        for n in (pos, at):
            assert n % 2 == 0 and A < n <= U
            valid = [p for p in ps if isprime(n-p)]
            assert len(valid) >= minimum and valid[0] <= worst
            if n == pos:
                assert len(valid) == minimum
            if n == at:
                assert valid[0] == worst
            print(n, "range", lo, hi, "count", len(valid), "first", valid[0])
    assert (2*10**9+1)**2 > U
    assert (4*380000000)**500 <= A**247 and U**247 < (4*400000001)**500
    assert 2*380000000 >= 400099999 and 400099999**2 <= A
    assert (A+2-400099999)**5 > 3**5*U**3
    # Bound the terms in exp(1) from 10! on by a geometric series.
    upper = sum(F(1, factorial(j)) for j in range(10)) + F(11, 10*factorial(10))
    assert upper < F(2719, 1000) and F(2719, 1000)**42 < A+2-400099999
    assert U**3 < (145*10**9)**5
    assert F(103*42, 145*10**9) > F(298, 10**10)


if __name__ == "__main__":
    small()
    rank(argv[1])
    billion(argv[2])
    print("All audit checks passed")

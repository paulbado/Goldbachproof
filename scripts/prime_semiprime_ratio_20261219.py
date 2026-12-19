"""Exact checks for the local witness comparison, Python 3 standard library.

Finite tests of counting identities and numerical margins only.
No estimate of the starting point of any asymptotic is intended.
"""
from bisect import bisect_right
from fractions import Fraction as Q
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run without -O to enable the checks")


def ceil_root(n, k):
    a, b = 0, 1
    while b**k < n:
        b *= 2
    while b - a > 1:
        m = (a+b)//2
        if m**k < n:
            a = m
        else:
            b = m
    return b


# log 9 = 4 atanh(1/2), geometric upper bound for the positive tail.
lo = 4*sum(Q(1, j*2**j) for j in range(1, 81, 2))
hi = lo + 4*Q(1, 81*2**81)/(1-Q(1, 4))
assert Q("2.1972245773362") < lo < hi < Q("2.1972245773363")
assert Q("5.5")*Q(".9995")*Q(".4") > hi
assert Q(".44") < Q(10, 9)*Q(2, 5) < Q(10, 9)*Q(5, 2) < Q("2.8")
assert Q(8, 33) < Q(1, 4)
assert (1+Q(8, 33))/2 == Q(41, 66) < Q(".63")
assert Q(2, 15) < Q(".14") == 2*Q(".57")-1
print("Certified 2.1972245773362 < log(9) < 2.1972245773363")


def primes_to(limit):
    sieve = bytearray(b"\x01")*(limit+1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1+(limit-p*p)//p)
    return [p for p in range(2, limit+1) if sieve[p]]


def check(P):
    primes = primes_to(P)
    assert P >= 2**10 and primes[-1] == P
    one = [p for p in primes if p**10 > P]
    two = sorted(p*r for p in one if p*p < P for r in one if p < r and p*r <= P)
    assert len(two) == len(set(two)) and not set(one).intersection(two)
    assert all(i % 2 for i in one+two)
    bottom = ceil_root(P**5, 3)
    tested = 0
    for numerator in [14, 57, 63]:
        H = ceil_root(P**numerator, 100)
        for N0 in [bottom, (bottom+P**2)//2, P**2-H]:
            assert N0**3 >= P**5 and N0+H <= P**2
            start = N0-P
            # Divide out all prime powers <= P by prime base.
            rem = list(range(start, N0+H+1))
            for p in primes:
                for j in range((-start) % p, len(rem), p):
                    while rem[j] % p == 0:
                        rem[j] //= p
            F = [r > 1 for r in rem]
            assert all(r == 1 or r > P for r in rem)
            totals = []
            for indices in [one, two]:
                direct = removed = kept = 0
                for N in range(N0+1, N0+H+1):
                    if N % 2:
                        continue
                    for i in indices:
                        if F[N-i-start]:
                            direct += 1
                            if gcd(i, N) == 1:
                                kept += 1
                            else:
                                removed += 1
                # Equation (17), counting in the other order.
                reverse = sum(bisect_right(indices, N0-n+H)
                              - bisect_right(indices, N0-n)
                              for n in range(start | 1, N0+H+1, 2)
                              if F[n-start])
                assert direct == reverse == kept + removed
                totals.append(kept)
            # The exact finite sign is determined, with no assumption on its value.
            x, y = totals
            assert x == 0 or hi*x < y or lo*x > y
            tested += 1
    print(f"P={P}  |I1|={len(one)}  |I2|={len(two)}  windows verified={tested}")


for P in [1031, 1553, 2017, 4099]:
    check(P)


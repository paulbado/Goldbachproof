"""Semiprime witness counts. Rational margins and finite identity checks.

Run from the repository root with Python 3. No third-party packages.
The checks do not bound the starting height of an asymptotic estimate.
"""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def log_lower(x):
    """Positive truncation of 2 atanh((x-1)/(x+1)), for x >= 1."""
    z = (x-1)/(x+1)
    assert 0 <= z < 1
    return 2*sum(z**j/j for j in range(1, 52, 2))


a = 2*log_lower(F(3))
c, k = F(6, 5), F(5, 3)
lower = (a*log_lower(k), a*log_lower(c), a*(log_lower(c)+1-c/k))
for value, margin in zip(lower, [F("1.12239"), F(".40060"), F("1.01582")]):
    assert value > margin
print("Lower bounds (rounded down):", *(int(v*10**8)/10**8 for v in lower))

# A fixed-height consequence of the proposed mixed bound A >= .339297 M.
# exp(-x/(2a)) <= 1 - t + t^2/2 - t^3/6 + t^4/24.
# Thus mean log b >= x^2/(8a) - x^3/(48a^2) with a=log 9.
# Use a lower bound on the subtracted term's denominator, and an upper
# bound on the first denominator, to round the resulting expression down.
au = a + 4*F(1, 2)**53/(53*(1-F(1, 4)))
assert a < au
for kmax, x in [(F(2), F(".3425")), (F("1.68"), F(".3431"))]:
    loss = x*x/(8*au) - x**3/(48*a*a)
    assert x-loss/kmax < F(".339297")
    print("Support test:", float(kmax), "margin above zero:",
          float(F(".339297")-x+loss/kmax))


def prime_divisors(n):
    p = 2
    while p*p <= n:
        while n % p == 0:
            yield p
            n //= p
        p += 1
    if n > 1:
        yield n


def finite(P):
    semi = []
    for i in range(2, P+1):
        ps = list(prime_divisors(i))
        if len(ps) == 2 and ps[0] < ps[1] and ps[0]**10 > P:
            semi.append(i)
    primes = [q for q in range(P+1, P**2+1)
              if all(q % p for p in range(2, isqrt(q)+1))]
    heights = [N for N in range(2, P**2+1, 2) if N**3 >= P**5]
    first, last = heights[0], heights[-1]
    direct = direct_band = 0
    for N in heights:
        for i in semi:
            ps = list(prime_divisors(N-i))
            large = [p for p in ps if p > P]
            assert len(large) <= 1
            direct += len(large)
            direct_band += sum(q**5 <= P**6 for q in large)
            if large:
                q = large[0]
                b = (N-i)//q
                assert b < P and gcd(N, b) == gcd(N, i)
            # Exact product form of log accounting, including repeated factors.
            total = 1
            for p in ps:
                total *= p
            assert total == N-i
    # Independently count all even N=i+bq with b of the same parity as i.
    by_q = by_q_band = 0
    def count_through(n, parity):
        return (n+parity)//2
    for i in semi:
        for q in primes:
            count = (count_through((last-i)//q, i % 2)
                     - count_through((first-1-i)//q, i % 2))
            by_q += count
            if q**5 <= P**6:
                by_q_band += count
    assert (direct, direct_band) == (by_q, by_q_band)
    print("P, even heights, raw witnesses, short-band witnesses:",
          P, len(heights), direct, direct_band)


for P in (29, 53, 101):
    finite(P)


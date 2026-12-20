"""Finite identity checks for the quartic boundary note. Standard library only.

Small P and Q here test algebra, not the asymptotic cutoffs or distribution.
"""
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt, prod, pi
from cmath import exp

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def primes(n):
    return [i for i in range(3, n+1, 2)
            if all(i % j for j in range(3, isqrt(i)+1, 2))]


def check_contrast():
    for P, Q in ((1021, 80), (3000, 120), (5137, 211)):
        I = primes(P)
        M = Q//8
        for q in (p for p in I if Q < p <= 2*Q):
            counts = Counter(i % q for i in I)
            direct = sum(counts[2*n]-counts[2*n+2*M] for n in range(1, M+1))
            intervals = 0
            for b in range(1, P//Q+1, 2):
                intervals += sum((b*q < i <= b*q+2*M) -
                                 (b*q+2*M < i <= b*q+4*M) for i in I)
            assert direct == intervals
            for N in range(2, P+1, 2):
                # On all of [1,P] both signs of k must be used.
                for i in I[:6]:
                    if i % q == N % q:
                        k = (i-N)//q
                        assert k % 2 and 0 < abs(k)*q < P


def divisors(n):
    return [e for e in range(1, n+1) if n % e == 0]


def mu(n):
    ps = [p for p in divisors(n) if p > 1 and len(divisors(p)) == 2]
    return (-1)**len(ps) if prod(ps) == n else 0


def ram(d, k):
    return sum(e*mu(d//e) for e in divisors(d) if k % e == 0)


def check_ramanujan():
    for d in (3, 5, 7, 15, 21, 35, 105):
        units = [a for a in range(d) if gcd(a, d) == 1]
        for k in range(d):
            assert sum(ram(d, a-2*k) for a in units) == mu(d)*ram(d, k)
        for Y in (F(7, 3), F(d, 4), F(d, 2), F(3*d, 4), F(99, 7)):
            direct = sum(ram(d, k)*(1-abs(k)/Y)
                         for k in range(-int(Y), int(Y)+1) if k % 2)
            midpoint = sum(mu(d//e)*(Y/2-2*e*e/Y*abs(Y/(2*e)-round(Y/(2*e)))**2)
                           for e in divisors(d))
            assert direct == midpoint
    for d in (53, 59, 53*59, 61*67):
        for Y in (F(d, 4), F(d, 2), F(99*d, 100)):
            W = sum(mu(d//e)*(Y/2-2*e*e/Y*abs(Y/(2*e)-round(Y/(2*e)))**2)
                    for e in divisors(d))
            assert W <= -F(17, 50)*Y


def check_taper():
    a, b, s = 55, 108, 6
    r = a//(4*s)
    R = 2*r+1
    weights = Counter({n: 1 for n in range(a-s*r, b+s*r+1)})
    for _ in range(s):
        new = Counter()
        for n, v in weights.items():
            for j in range(-r, r+1):
                new[n+j] += v
        weights = new
    assert min(weights) == a-2*s*r and max(weights) == b+2*s*r
    assert min(weights) >= a/2 and max(weights.values()) == R**s
    assert all(weights[n] == R**s for n in range(a, b+1))
    assert sum(weights.values()) == (b-a+1+2*s*r)*R**s
    for D in (35, 97, 143):
        for k in range(-(D//2), D//2+1):
            z = exp(2j*pi*k/D)
            u = sum(z**n for n in range(-r, r+1))/R
            if abs(k)*R > D:
                assert abs(u) <= 0.5+1e-12
            direct = sum(z**n*v for n, v in weights.items())/R**s
            fourier = sum(z**n for n in range(a-s*r, b+s*r+1))*u**s
            assert abs(direct-fourier) < 1e-9


if __name__ == "__main__":
    check_contrast()
    check_ramanujan()
    check_taper()
    assert 3-5*14-4 == -71 and 3-4*14-4 == -57
    assert 3-2*14-1-2 == -28 and F(197, 1000) < F(16, 81)
    delta = F(1, 1000000)
    margin = F(2, 3)-2*delta/F(11, 100)**2
    assert margin == F(12097, 18150) and margin**4 > F(1973, 10000)
    print("Passed contrast, Ramanujan, midpoint, taper, Fourier and exponent checks.")

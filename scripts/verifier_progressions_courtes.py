"""Contrôles finis pour Goldbach dans les progressions courtes, Python 3.9+.

Exécuter avec python3 verifier_progressions_courtes.py
Ces calculs testent les identités arithmétiques, les marges numériques
et une famille de hauteurs de Williamson. Ils ne prouvent aucune asymptotique.
"""
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt, log, pi, exp


@lru_cache(None)
def factors(n):
    out = []
    for p in range(2, isqrt(n) + 1):
        if n % p:
            continue
        a = 0
        while n % p == 0:
            a += 1
            n //= p
        out.append((p, a))
    if n > 1:
        out.append((n, 1))
    return tuple(out)


@lru_cache(None)
def mu(n):
    fs = factors(n)
    return 0 if any(a > 1 for _, a in fs) else (-1)**len(fs)


@lru_cache(None)
def phi(n):
    out = n
    for p, _ in factors(n):
        out -= out // p
    return out


@lru_cache(None)
def divisors(n):
    return tuple(t for t in range(1, n + 1) if n % t == 0)


def ramanujan(n, a):
    return sum(t * mu(n // t) for t in divisors(gcd(n, a)))


def check_lifts():
    total = 0
    limit = 20
    for d in range(1, 41):
        centers = set()
        for q in range(1, limit + 1):
            m = d * q
            for b in range(q):
                if gcd(q, b) > 1:
                    continue
                seen = Counter()
                for j in range(d):
                    k = j * q + b
                    x = Fraction(k, m)
                    assert x not in centers
                    centers.add(x)
                    den = x.denominator
                    assert den // gcd(den, d) == q
                    assert ramanujan(m, k)*phi(den) == mu(den)*phi(m)
                    e = den // q
                    assert d % e == 0
                    seen[e] += 1
                    assert seen[e] <= e
        expected = sum(phi(n) for n in range(1, limit*d + 1)
                       if n // gcd(n, d) <= limit)
        assert len(centers) == expected
        total += expected
    print(f"Centres rationnels contrôlés exactement : {total}")


def check_series():
    count = 0
    for f in range(1, 501):
        if not mu(f):
            continue
        lhs = sum(abs(ramanujan(f, n)) for n in range(f))
        assert lhs == 2**len(factors(f)) * phi(f)
        count += 1
    print(f"Moyennes exactes de sommes de Ramanujan : {count}")
    ncases = 0
    for d in range(1, 13):
        for Q in range(1, 11):
            ids = [l for l in range(1, d*Q+1) if mu(l) and l//gcd(l,d) <= Q]
            for N in range(2, 162, 2):
                vals = [Fraction(ramanujan(l, N), phi(l)**2) for l in ids]
                core = sum((v for l, v in zip(ids, vals) if N % l == 0), Fraction())
                assert core >= 1
                assert sum(map(abs, vals)) - core < Fraction(51, 100) * core
                assert sum(vals) - sum(map(abs, vals)) / 10 > Fraction(1, 4)
                ncases += 1
    print(f"Séries tronquées, minoration de la page 10 : {ncases}")


def checks_margins():
    m = 0.499
    lo = log(2)/3 * (log(1.97)/0.99**2 - (1-m)/0.99)
    hi = log(2)**2/6 * (1/0.98**2 - m/0.98)
    assert lo > 0.0429 > 0.0427 > hi
    assert exp(pi**2/24)-1 < 0.51
    rank = 3*(Fraction(1,2)-Fraction(10002,30000)-Fraction(1,10000))/Fraction(10002,10000)
    assert rank > Fraction(4994,10000)
    print(f"Avant les termes o(1), bornes pour U1 et U2 : {lo:.10f}, {hi:.10f}")
    print(f"Changement de rang, seuil inférieur pour m : {float(rank):.10f}")


def check_rank(X=100_000):
    bound = 6*X + 3
    is_prime = bytearray([1]) * (bound+1)
    is_prime[0:2] = bytes(2)
    for k in range(2, isqrt(bound)+1):
        if is_prime[k]:
            is_prime[k*k::k] = bytes((bound-k*k)//k + 1)
    primes = [k for k in range(bound+1) if is_prime[k]]
    first, last = bisect_left(primes, X), bisect_right(primes, 2*X)
    best = None
    for idx in range(first, last):
        p, rank = primes[idx], primes[idx+1]
        N = 3*p + 3
        lower = bisect_left(primes, (rank+2)//3)
        upper = bisect_right(primes, rank//2)
        assert N - rank//2 > rank
        g = sum(is_prime[N-i] for i in primes[lower:upper])
        best = min(best, (g, p, rank, N)) if best else (g, p, rank, N)
    print(f"Rangs pour p premier dans [{X}, {2*X}] : {last-first}")
    print(f"Minimum observé (G, p, rang suivant, N) : {best}")
    assert best and best[0] > 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Relancer sans l'option -O pour conserver les assertions.")
    check_lifts()
    check_series()
    checks_margins()
    check_rank()

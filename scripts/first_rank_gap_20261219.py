"""Exact counts for the p|N slice. No assumption that a candidate is a bad family."""
from math import isqrt


def primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for r in range(2, isqrt(limit) + 1):
        if sieve[r]:
            sieve[r*r::r] = bytes((limit - r*r)//r + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


def last_multiple(P, p):
    """Largest c with (2cp)^25 <= P^42."""
    lo, hi = 0, P
    target = P**42
    while hi > lo + 1:
        c = (lo + hi)//2
        if (2*c*p)**25 <= target:
            lo = c
        else:
            hi = c
    assert (2*lo*p)**25 <= target < (2*hi*p)**25
    return lo


def large_factor(n, P, divisors):
    """Remove factors in increasing order. Return a prime >= P, or zero."""
    for q in divisors:
        if q*q > n:
            return n if n >= P else 0
        if n % q == 0:
            if q >= P:
                return q
            while n % q == 0:
                n //= q
    raise RuntimeError("The table did not cover the smallest possible factor.")


def candidates(P, p, s, prime_set, pr):
    lo, hi = 0, P
    target = P**5
    while hi > lo + 1:
        c = (lo + hi)//2
        if (2*c*p)**3 >= target:
            hi = c
        else:
            lo = c
    assert (2*lo*p)**3 < target <= (2*hi*p)**3
    first = max(hi, (3*p + 3 + 2*p - 1)//(2*p))
    last = last_multiple(P, p)
    gap = p - s
    # (2c+1)(p-s) < p+3 iff 2c(p-s) <= p+2-(p-s)
    cut = (p + 2 - gap)//(2*gap)
    assert (2*cut+1)*gap < p+3 <= (2*cut+3)*gap
    a = max(0, last-first+1)
    b = max(0, min(last, cut)-first+1)
    if P <= 1000:
        direct = [N for N in range(2*p, P*P+1, 2*p)
                  if 3*p+3 <= N and P**5 <= N**3 and N**25 <= P**42]
        assert len(direct) == a
        assert sum((N+p)*gap < p*(p+3) for N in direct) == b
    remaining = largest_index = 0
    for c in range(max(first, cut + 1), last + 1):
        N = 2*c*p
        i = 1 + (N - 1) % s
        if i >= 3 and i in prime_set:
            remaining += 1
            assert (N - i) % s == 0 and i <= s
            assert (N+p)*gap >= p*(p+3)
            for ell in pr:
                assert ell <= P
                r = large_factor(N - ell, P, pr)
                if r:
                    assert r >= P and (N - ell) % r == 0
                    largest_index = max(largest_index, ell)
                    break
            else:
                raise AssertionError((P, N))
    return a, b, remaining, largest_index


def compare_absences(P, N):
    S = primes(P)[1:-1]
    I = set(primes(P)[1:])
    geo = {r for r in S if 2*r > P and
           not any(m % r == 0 and m % 2 for m in range(N-P, N+1))}
    top = {r for r in S if 2*r > P-3 and 3+(N-3-r) % (2*r) not in I}
    direct = {r for r in S if 2*r > P-3 and all((N-i) % r for i in I)}
    assert geo <= top == direct
    return geo, top


if __name__ == "__main__":
    assert compare_absences(13, 128) == (set(), {7})
    for P in primes(151)[2:]:
        for N in range(P+3, P+402, 2):
            compare_absences(P, N)
    print("Geometric vs exact top-half test passed, including P=13, N=128.")
    for limit in (1000, 10_000, 100_000, 1_000_000):
        pr = primes(limit)[1:]
        prime_set = set(pr)
        pairs = [candidates(P, p, s, prime_set, pr)
                 for s, p, P in zip(pr, pr[1:], pr[2:]) if P >= 74]
        all_pairs = sum(a for a, b, c, e in pairs)
        removed = sum(b for a, b, c, e in pairs)
        remaining = sum(c for a, b, c, e in pairs)
        print("largest tested index", max(e for a,b,c,e in pairs))
        print(limit, all_pairs, removed, all_pairs - removed, remaining,
              f"{100*removed/all_pairs:.5f}%", f"{100*(all_pairs-remaining)/all_pairs:.5f}%")

"""Cross-check ordered exact-gcd counts against cofactor incidence counts.
Run with python3 scripts/gcd_window_20261219.py. All inputs are deterministic.
Only the combinatorial counts are exact. Decimal scores are illustrative.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt, log, prod


if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def primes(n):
    flags = bytearray(b"\1") * (n + 1)
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(n) + 1):
        if flags[p]:
            flags[p*p:n+1:p] = bytes((n-p*p)//p+1)
    return [i for i, bit in enumerate(flags) if bit]


small = primes(200000)
twin = 2 * prod(1 - 1/(p-1)**2 for p in small if p > 2)


def floor_root(x, n):
    lo, hi = 0, 1 << ((x.bit_length()+n-1)//n)
    while lo+1 < hi:
        m = (lo+hi)//2
        if m**n <= x:
            lo = m
        else:
            hi = m
    return lo


def min_even(P):
    N = floor_root(P**5, 3)
    return 2*(N//2 + 1)  # P is prime, so P**(5/3) is not an integer.


@lru_cache(None)
def bases(x):
    result = []
    assert 1 <= x < small[-1]**2
    for p in small:
        if p*p > x:
            break
        if x % p == 0:
            result.append(p)
            while x % p == 0:
                x //= p
    if x > 1:
        result.append(x)
    return tuple(result)


def sample(P, N):
    assert P in small and P**5 < N**3 and N <= P**2 and N % 2 == 0
    I = [p for p in small if 3 <= p <= P]
    # d>=2 is exactly d>=P**.00001 in this finite range.
    assert P < 2**100000
    top = floor_root(P**24, 25)
    eligible = lambda q: q*q > P and q <= P
    groups = defaultdict(list)
    for i in I:
        large = [p for p in bases(N-i) if eligible(p)]
        for q, r in combinations(large, 2):
            d = (N-i)//(q*r)
            if 2 <= d <= top:
                groups[d].append((i, q, r))

    exact = Counter()
    by_index = set()
    conflicts = 0
    for d, G in groups.items():
        assert len({i for i, _, _ in G}) == len(G)
        deg = Counter(q for _, p, r in G for q in (p, r))
        shared = sum(v*(v-1) for v in deg.values())
        conflicts += shared
        count = len(G)*(len(G)-1) - shared
        if count:
            exact[d] = count
            assert gcd(d, N) == 1
        if P <= 10007:
            for ((i, _, _), (j, _, _)) in combinations(G, 2):
                if gcd(N-i, N-j) == d:
                    key = (i, j)
                    assert key not in by_index
                    by_index.add(key)

    if P <= 10007:
        # Independent test using trial division, without reusing the incidence lists.
        def good(m):
            p = isqrt(P) + 1
            while p*p <= m:
                if m % p == 0:
                    q = m//p
                    return p != q and q <= P and p in prime_set and q in prime_set
                p += 1
            return False

        prime_set = set(I)
        check = Counter()
        for i, j in combinations(I, 2):
            d = gcd(N-i, N-j)
            if 2 <= d <= top and good((N-i)//d) and good((N-j)//d):
                check[d] += 2
        assert check == exact and sum(check.values()) == 2*len(by_index)

    def singular(d):
        return twin * prod((p-1)/(p-2) for p in set(bases(N)+bases(d)) if p>2)

    score = log(P)**3 / P**2 * sum(d*c/singular(d) for d,c in exact.items())
    return len(I), sum(exact.values()), conflicts, score


if __name__ == "__main__":
    print("P N indices exact_ordered excluded_overlap score_approx")
    for P in (251, 1009, 5003, 10007, 50021, 100003):
        N = min_even(P)
        m, pairs, excluded, score = sample(P, N)
        print(P, N, m, pairs, excluded, f"{score:.8f}")
    print("Exact pair counts verified independently for P <= 10007 at the listed heights.")


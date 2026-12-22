"""Finite diagnostics only, with toy bands. Requires Python 3.10+ and SymPy."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, prod
from random import Random
from sympy import factorint, primerange


def split(primes, U, V):
    # Exact coefficients of logarithms of primes, for squarefree m.
    I, II = Counter(), Counter()
    for j in range(len(primes) + 1):
        for terms in combinations(primes, j):
            dst = I if prod(terms) <= U else II
            for p in primes:
                if p > V and p not in terms:
                    dst[p] += (-1)**j
    for p in primes:
        assert I[p] + II[p] == int(len(primes) == 1 and p > V)
    return any(II.values())


def local():
    tests = 0
    for N in range(10, 160, 2):
        for a in (3, 5, 7, 21, 55):
            if gcd(a, N) != 1:
                continue
            for p in primerange(2, 38):
                H = F(p, p-1)
                density = 1 if N % p == 0 else (F(p-1, p) if a % p == 0 else F(p-2, p-1))
                S = H if N % p == 0 else 1 - F(1, (p-1)**2)
                assert H * density / S == (1 / S if a % p == 0 else 1)
                tests += 1
    return tests


def main():
    # Rigorous lower bound for the one-band main coefficient.
    twin_lower = F(999, 1000) * prod(1-F(1, (p-1)**2) for p in primerange(3, 1001))
    log2_lower = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(6))
    assert twin_lower * log2_lower > F(4571, 10000)
    print("one-band lower bound, rounded for display", float(twin_lower * log2_lower))
    counts = Counter()
    first_zero = None
    rng = Random(20261222)
    for P in (127, 257, 509, 1009, 2017):
        rows = list(primerange(P//2 + 1, P+1))
        X = round(P**(5/3))
        X += int(X**3 < P**5)
        assert (X-1)**3 < P**5 <= X**3
        for N in [X + X%2, P*P-1] + [2*rng.randint((X+1)//2, (P*P)//2) for _ in range(72)]:
            for bands in (((3, 5),), ((3, 5), (7, 11))):
                z = bands[-1][-1]
                marks = [prod(v) for v in product(*bands)
                         if gcd(prod(v), N) == 1 and prod(v)*P < N-P]
                if not marks:
                    continue
                counts['samples'] += 1
                hits = candidates = 0
                for ell in rows:
                    if N % ell == 0:
                        continue
                    counts['rows'] += 1
                    selected = 0
                    for a in marks:
                        if (N - ell) % a:
                            continue
                        m = (N-ell)//a
                        assert m > P
                        fs = factorint(m)
                        small = [p for p in fs if p <= z]
                        for k in (1, 2, 3, 4):
                            trunc = sum((-1)**i * comb(len(small), i) for i in range(k))
                            assert abs(int(not small)-trunc) <= comb(len(small), k)
                            counts['bonferroni'] += 1
                        if any(a % p == 0 for p in small):
                            counts['overlap'] += 1
                        if small:
                            continue
                        selected += 1
                        if max(fs.values()) > 1:
                            counts['rough_squareful'] += 1
                            continue
                        candidates += 1
                        hits += int(len(fs) == 1)
                        for U, V in ((int(P**0.24), int(P**0.24)), (13, 19), (31, 11), (61, 53)):
                            counts['nonzero_remainder'] += int(split(list(fs), U, V))
                            counts['identities'] += 1
                    assert selected <= 1
                if not hits and candidates:
                    counts['zero_with_candidates'] += 1
                    if first_zero is None:
                        first_zero = (P, N, marks, candidates)
                counts['hits'] += hits
    for name in ('overlap', 'rough_squareful', 'nonzero_remainder', 'zero_with_candidates', 'hits'):
        assert counts[name] > 0
    print(dict(counts))
    print('first zero with candidates (P,N,marks,count)', first_zero)
    print('exact local factor checks', local())


if __name__ == '__main__':
    main()

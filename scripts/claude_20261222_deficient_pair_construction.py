#!/usr/bin/env python3
"""Independent finite check of the ChatGPT construction (PR #39 comment 7937232191).

For prime P, q in (P^theta, 2P^theta], y = P^0.49, odd b in [X/q, 1.5X/q] whose maximal
prime powers are <= y and "good" (every reduced class mod d has >= 2 odd primes <= P), and
N = l + q b: whenever an (N,q) group has >= 2 rows, every row l is tested against the
repository definition Deficient(P,N,l) = Index(P,l) and not Private(P,N,l), by brute force
over ALL prime powers r^a | N-l and ALL indices j != l (3 <= j <= P prime).
"""
from math import ceil
from collections import defaultdict
from sympy import primerange, factorint, isprime

TH = 0.7498
for P in (1009, 2003):
    assert isprime(P)
    X = ceil(P ** (5 / 3)); Y = P ** TH; y = P ** 0.49
    idx = list(primerange(3, P + 1)); idxset = set(idx)
    def good(d):
        cnt = defaultdict(int)
        for j in idx:
            if j % d: cnt[j % d] += 1
        from math import gcd
        return all(cnt[a] >= 2 for a in range(1, d) if gcd(a, d) == 1)
    goodcache = {}
    def ok_b(b):
        f = factorint(b)
        for p, a in f.items():
            d = p ** a
            if d > y: return False
            if d not in goodcache: goodcache[d] = good(d)
            if not goodcache[d]: return False
        return True
    def deficient(N, l):
        for r, a in factorint(N - l).items():
            for c in range(1, a + 1):
                if not any(j != l and (N - j) % (r ** c) == 0 for j in idx):
                    return False
        return True
    groups = checks = fails = 0
    for q in list(primerange(int(Y) + 1, int(2 * Y) + 1))[:6]:
        B = X / q
        bs = [b for b in range(ceil(B) | 1, int(1.5 * B) + 1, 2) if ok_b(b)]
        byN = defaultdict(list)
        for b in bs:
            for l in idx:
                if l > y: byN[l + q * b].append(l)
        for N, ls in byN.items():
            if len(ls) >= 2:
                groups += 1
                for l in ls:
                    checks += 1
                    if not deficient(N, l): fails += 1
    print(f"P={P}: multirow (N,q) groups={groups}, deficiency checks={checks}, failures={fails}")
    assert fails == 0

"""Exact finite probes for the abstract factor-law obstruction, not Goldbach tests."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial, prod

def cycles(p):
    visited = set()
    out = []
    for i in range(len(p)):
        if i in visited:
            continue
        k = 0
        while i not in visited:
            visited.add(i)
            k += 1
            i = p[i]
        out.append(k)
    return out

def partitions(n, minpart=1):
    if n == 0:
        yield ()
    for k in range(minpart, n+1):
        for tail in partitions(n-k, k):
            yield (k,) + tail

checks = 0
for n in range(1, 8):
    for r in range(1, 4):
        c = Counter()
        for p in permutations(range(n)):
            c.update(permutations(cycles(p), r))
        for h in product(range(1,n+1), repeat=r):
            expected = Q(1,prod(h)) if sum(h)<=n else Q(0)
            assert Q(c[h],factorial(n)) == expected, (n,r,h)
            checks += 1
print("exact factorial identities:", checks)

K = Q(5,3)
a = K-1
b = 2-K
delta = Q(1,500)
gapchecks = 0
for n in range(1,25):
    for parts in partitions(n):
        for j in range(31):
            m = a+b*Q(j,30)
            # Compare the cycle lengths on the common denominator n*90.
            sizes = [m*Q(k,n) for k in parts]
            inner_large = [x for x in sizes if x>Q(1,2)]
            s = m-sum(inner_large,Q(0))
            assert len(inner_large)<=1
            assert Q(1,2)>=s or s>=a
            assert not a-delta<=s<=a-delta/4
            assert a<=K-m<=1 and sum(sizes)+K-m==K
            gapchecks += 1
print("exact row/window probes:",gapchecks)

assert (a-Q(1,2))+(1-a)/b == Q(7,6)
assert 1/b==3 and K/b==5 and 2/b==6 and 32/b**2==288
for n in range(1,101):
    for j in range(301):
        m = a+b*Q(j,300)
        smean = Q(m,n)*(Q(n,2)/m).__floor__()
        assert 0<=Q(1,2)-smean<=Q(1,n)
print("exact density and small-mean checks passed")

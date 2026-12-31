"""Finite checks for biased-trace rainbow-cycle bound (not a proof by experiment)."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod
import random


def dfactorial_odd(n):
    return prod(range(1, n + 1, 2))


def moment_shifted_gaussian(d, lam):
    return sum(F(comb(d, j)) * lam ** (d-j) * dfactorial_odd(j-1)
               for j in range(0, d+1, 2))


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col))
             for col in zip(*b)] for row in a]


def trpow(a, n):
    b = a
    for _ in range(n-1):
        b = matmul(b, a)
    return sum(row[i] for i, row in enumerate(b))


def walks(adj, n):
    out = []
    def rec(v, start, path, colors):
        if len(colors) == n:
            if v == start:
                out.append((path, colors))
            return
        for u, c in adj[v]:
            rec(u, start, path + [u], colors + [c])
    for v in range(len(adj)):
        rec(v, v, [v], [])
    return out


def split_closed(path, colors):
    # Partition consecutive positions into simple closed cycles (2-edge backtracks allowed).
    seen = {}
    for i, v in enumerate(path):
        if v in seen:
            j = seen[v]
            if j == 0 and i == len(colors):
                return [colors]
            inner = colors[j:i]
            assert len(inner) >= 2
            return [inner] + split_closed(path[:j] + path[i:], colors[:j] + colors[i:])
        seen[v] = i
    raise AssertionError("walk was not closed")


def test():
    rng = random.Random(20261231)
    checks = 0
    for _ in range(100):
        left, right, nc = rng.randrange(1,4), rng.randrange(1,4), rng.randrange(1,4)
        size = left+right
        adj = [[] for _ in range(size)]
        edges = []
        for i in range(left):
            for j in range(left,size):
                if rng.randrange(4):
                    c = rng.randrange(nc)
                    edges.append((i,j,c))
                    adj[i].append((j,c)); adj[j].append((i,c))
        if not edges:
            continue
        lam=F(1,3)
        for n in (2,4,6):
            ws=walks(adj,n)
            parity = F(0); gauss = F(0); bad=0
            for path, colors in ws:
                counts = Counter(colors)
                o=sum(c%2 for c in counts.values())
                parity += lam ** o
                gauss += prod(moment_shifted_gaussian(c,lam) for c in counts.values())
                if len(counts)<n:
                    assert o<=n-2
                    bad+=1
                else:
                    cycles=split_closed(path,colors)
                    assert all(len(C)>=4 and len(set(C))==len(C) for C in cycles)
                    assert sum(map(len, cycles))==n
            direct=F(0)
            for signs in product((-1,1), repeat=nc):
                prob=prod((1+s*lam)/2 for s in signs)
                A=[[0]*size for _ in range(size)]
                for i,j,c in edges:
                    A[i][j]=A[j][i]=signs[c]
                direct+=prob*trpow(A,n)
            assert direct==parity<=gauss
            assert bad*lam**(n-2)<=parity
            checks+=1
    assert F(1,2000)/2590-F(1,10_000_000)>F(9,100_000_000)
    # ln P > 2/3 * 10^9 and ln(e² k²) < 18, since k <=2590<e^8.
    assert F(9,100_000_000)*F(2,3)*10**9>18
    # ln λ <= 8 - (1/2000)/(2*2590)*(2/3)*10^9<0.
    assert 8-F(1,2000)/(2*2590)*F(2,3)*10**9<0
    # Elementary upper/lower exp enclosures certifying e^8>2590, log2>2/3.
    assert sum(F(8**j,prod(range(1,j+1))) for j in range(0,15))>2590
    assert F(2,3)<2*(F(1,3)+F(1,3)**3/3)
    print(f"{checks} graph-length cases verified; exact exponent checks PASS")


if __name__=="__main__":
    test()

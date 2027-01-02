"""Independent integer checks of the claims in M23Rows.lean. No Lean verification."""
from collections import Counter
from functools import lru_cache
from math import comb, prod

@lru_cache(maxsize=None)
def factors(n):
    assert n >= 1
    out, q = [], 2
    while q*q <= n:
        while n % q == 0:
            out.append(q)
            n //= q
        q += 1 if q == 2 else 2
    if n > 1:
        out.append(n)
    return tuple(out)

def root3(x):
    a, b = 0, x + 1
    while a+1 < b:
        c = (a+b)//2
        if c**3 <= x:
            a = c
        else:
            b = c
    assert a**3 <= x < (a+1)**3
    return a

C = Counter()
def check(P, N, u, v):
    assert P < N < P**2
    I = [i for i in range(3, P+1) if factors(i) == (i,)]
    S = P**(u+v)
    T = N**v
    margin = T <= (N-P)**v * P**u
    C['families'] += 1
    C['margin'] += margin
    # A nonnegative nonconstant weight, and unit weights.
    moments = [[0]*6 for _ in range(2)]
    smooth_moments = [[0]*6 for _ in range(2)]
    for i in I:
        n = N-i
        Q = factors(n)
        A = prod(q for q in Q if q*q <= P)
        high = [q for q in Q if q*q > P]
        m = len({q for q in Q if P < q*q <= N})
        narrow = n*n < A*A*(P+1)**3
        C['rows'] += 1
        C['repeatedHigh'] += len(high) != len(set(high))
        C['upperBoundary'] += any(q*q == N for q in high)
        C['lowerBoundary'] += any(q*q == P for q in Q)
        assert A * prod(high) == n and m <= len(high) <= 3
        assert not narrow or m <= 2
        if A**v * S >= T:
            continue
        C['selected'] += 1
        assert not margin or A*P < n
        smooth = all(q < P for q in Q)
        assert not (smooth and margin) or m >= 1
        C['coveredBySmoothness'] += smooth and margin
        C['selectedTriple'] += m == 3
        C['selectedNarrowDouble'] += narrow and m == 2
        vec = [comb(m, j) for j in range(4)] + [narrow*comb(m, 2), int(m == 0)]
        for k, w in enumerate((1, (N+3*i) % 7)):
            for j, x in enumerate(vec):
                moments[k][j] += w*x
                if smooth and margin:
                    smooth_moments[k][j] += w*x
    for vectors in [moments,smooth_moments]:
        for M0,M1,M2,M3,B2,uncovered in vectors:
            assert M1+M3+uncovered == M0+M2
            assert 3*M3+B2 <= M2
            if vectors is smooth_moments:
                assert uncovered == 0 and 3*M1 >= 3*M0+2*M2+B2
            C['weightedChecks'] += 1
    return moments[0]

if __name__ == '__main__':
    for P in range(3, 41):
        for N in range(P+1, P**2):
            check(P, N, 1, 6)
    for P in (101, 211, 401, 809, 1601, 3203, 6407, 10007):
        for j in range(3):
            N = 2*(root3(P**5)//2+1+j)
            ms = check(P, N, 1, 60)
            print(P,N,ms)
    print(dict(C))

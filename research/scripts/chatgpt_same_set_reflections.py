"""Finite diagnostics for prescribed gaps in a single prime-like set.
All checks use integer arithmetic. The large example uses a fixed random seed.
"""
from math import gcd, isqrt
from random import Random


def exact_law():
    # Exact joint moments, inversion, and recovery on a reflection graph.
    vertices = list(range(5, 33, 2))
    forbidden = {28, 32, 36}
    assert not any(2*v in forbidden for v in vertices)
    n = len(vertices)
    masks = range(1 << n)
    neighbors = [sum(1 << i for i, v in enumerate(vertices) if v+w in forbidden)
                 for w in vertices]
    degree = max(bin(b).count("1") for b in neighbors)
    assert degree == 3
    denom = 64
    numer = [1 + (v % 3) for v in vertices]
    assert 4*degree*max(numer) <= denom

    def joint(mask):
        out = 1
        for i in range(n):
            if mask & (1 << i):
                if neighbors[i] & mask:
                    return 0
                out *= numer[i]
            else:
                out *= denom
        return out

    moments = [joint(s) for s in masks]
    law = moments[:]
    for sign in [-1, 1]:
        for i in range(n):
            for s in masks:
                if not s & (1 << i):
                    law[s] += sign * law[s | (1 << i)]
        if sign == -1:
            assert min(law) >= 0 and sum(law) == denom**n
            assert all((law[s] > 0) == (moments[s] > 0) for s in masks)
            print("masks, positive atoms", len(law), sum(x > 0 for x in law))
    assert law == moments
    # If the formal moment prescription is used without a smallness bound
    # on the path with 3 vertices, P(empty)=1-3u+u^2 < 0 at u=2/5.
    assert 25-3*2*5+4 == -1
    # A midpoint is not a simple edge. Leaving it in creates a sum.
    assert any(2*v == 34 for v in vertices)


def sieve(n):
    f = bytearray([1]) * (n+1)
    f[:2] = bytes(2)
    for d in range(2, isqrt(n)+1):
        if f[d]:
            f[d*d::d] = bytes((n-d*d)//d+1)
    return f


def matching():
    p = 100003
    N = 3*p+3
    prime = sieve(N)
    assert prime[p]
    P = next(i for i in range(p+1, N) if prime[i])
    rng = Random(716)
    flag = bytearray(N+1)
    # Constant marginal 1/4 on eligible vertices in this toy experiment.
    # Select at most one end of each matching edge. Exclude the midpoint.
    for v in range(1, N//2):
        w = N-v
        draw = rng.randrange(4)
        flag[v] = int(draw == 0 and gcd(v, 210) == 1)
        flag[w] = int(draw == 1 and gcd(w, 210) == 1)
    for v in range(p, P+1):
        flag[v] = int(v in (p, P))
    for v in (p, P):
        flag[N-v] = 0
    assert flag[p] and flag[P] and not any(flag[p+1:P])
    assert not any(flag[i] and flag[N-i] for i in range(1, N))

    def count(a, b, h):
        return sum(a[i]*b[h-i] for i in range(p//2+1, p+1))

    values = [count(a, b, N) for a, b in ((flag, flag), (prime, flag),
                                          (flag, prime), (prime, prime))]
    nearby = [count(flag, flag, N+t) for t in range(-100, 101, 2) if t]
    assert values[0] == 0 and min(values[1:]) > 0 and min(nearby) > 0
    print("p,P,N", p, P, N)
    print("AA,LA,AL,LL", values, "minimum on 100 nearby even heights", min(nearby))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    exact_law()
    matching()

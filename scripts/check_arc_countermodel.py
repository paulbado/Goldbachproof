"""Rational checks of constants in the arc countermodel, with finite examples.

No external packages. Incidence counts and the example matchings are exact.
The displayed finite ratios are diagnostic only.
"""
from collections import Counter
from fractions import Fraction as F
from math import exp, factorial, isqrt, log


def exponential_bounds(x):
    assert 0 < x < 1
    lo = sum(x**i / factorial(i) for i in range(12))
    hi = lo + x**12 / factorial(12) / (1-x/13)
    return lo, hi


def constants():
    lo, hi = F(150, 1000), F(151, 1000)
    assert exponential_bounds(2*lo)[1] < 1+F(7, 3)*lo
    assert exponential_bounds(2*hi)[0] > 1+F(7, 3)*hi
    assert exponential_bounds(lo)[0]/2 > F(57, 100)
    assert exponential_bounds(2*hi)[1]/2 < F(69, 100)
    assert F(9, 10)+F(1, 42) == F(97, 105) < F(13, 14)
    assert 3-F(194, 105) < F(5, 3)
    a, b = float(lo), float(hi)
    for _ in range(45):
        m = (a+b)/2
        if exp(2*m)-1 < 7*m/3:
            a = m
        else:
            b = m
    print(f"m={m:.10f}, beta={1.05-m:.10f}, u2={exp(2*m)/2:.10f}")
    return m


def example(P, N, m):
    sieve = bytearray([1])*(P+1)
    for q in range(2, isqrt(P)+1):
        if sieve[q]:
            for n in range(q*q, P+1, q):
                sieve[n] = 0
    labels = []
    for q in range(isqrt(P)+1, P+1):
        if sieve[q]:
            c = (N-1)//q-(N-P-1)//q
            assert c == len(range((N-1) % q+1, P+1, q))
            labels.extend([q]*c)
    # Use the empirical finite F mean, not its limit. The floor and the
    # endpoints here are numerical diagnostics. The counts are integral.
    J = int(P-sum((P//q)*log(q)/log(P) for q in range(2, P+1)
                  if sieve[q] and P**.05 < q <= P**(1.05-m)))
    assert 2*J <= len(labels) <= P
    left, right = labels[:J], labels[J:2*J]
    from random import Random
    rng = Random(P)
    rng.shuffle(right)
    edges = list(zip(left, right))
    counts = Counter(edges)
    for i in range(J):
        u, v = edges[i]
        if u != v and counts[u, v] == 1:
            continue
        offset = rng.randrange(J)
        for k in range(J):
            j = (offset+k) % J
            x, y = edges[j]
            if ({x, y}.isdisjoint({u, v})
                    and not counts[x, v] and not counts[u, y]):
                counts[u, v] -= 1
                counts[x, y] -= 1
                counts[x, v] += 1
                counts[u, y] += 1
                edges[i], edges[j] = (u, y), (x, v)
                break
        else:
            raise AssertionError("No valid switch for this example")
    assert all(p != q for p, q in edges)
    assert len({tuple(sorted(edge)) for edge in edges}) == J
    assert Counter(p for edge in edges for p in edge) == Counter(labels[:2*J])
    assert max(p*q for p, q in edges) <= N-P
    print(f"P={P}, N={N}, labels={len(labels)}, unique pairs={J}, "
          f"pair log mean/L={sum(log(p*q) for p, q in edges)/(J*log(P)):.6f}")


if __name__ == "__main__":
    m = constants()
    for P in (100003, 200003, 500009):
        N = int(P**(5/3))+1
        example(P, N+N%2, m)

"""Finite diagnostic for the extra mass of the real cyclotomic quotient.

Counts are integral. Log comparisons for the census are floating point.
The separate witness P=101, N=2272 is checked with rational intervals.
"""
from fractions import Fraction as F
from math import isqrt, log
import numpy as np
from sympy import integer_nthroot, primerange, prevprime


def log_interval(n, terms=24):
    """Bound log n after removing a power of 2, using twice atanh."""
    def partial(t):
        t = F(t)
        s = sum(2*t**(2*k+1)/(2*k+1) for k in range(terms))
        return s, s+2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    b = n.bit_length()-1
    return tuple(b*x+y for x, y in zip(
        partial(F(1, 3)), partial(F(n-2**b, n+2**b))))


def witness():
    P, N = 101, 2272
    assert N**3 >= P**5 and N % 97 == 41 and N % 2 == 0
    rows = list(primerange(3, P+1))
    assert [i for i in rows if (2200-i) % 13 == 0] == [3, 29]
    assert [i for i in rows if (2200+i) % 13 == 0] == [23, 101]
    costs = []
    for sign in (-1, 1):
        bounds = [F(0), F(0)]
        for q in rows:
            if q*q <= P or (sign == 1 and N % q == 0):
                continue
            m = sum((N+sign*i) % q == 0 for i in rows)
            for k, val in enumerate(log_interval(q)):
                bounds[k] += m*val
        costs.append(bounds)
    a, b = costs
    l, u = log_interval(N)
    v, w = log_interval(P)
    lo, hi = P*(l/w-F(1, 2)), P*(u/v-F(1, 2))
    assert a[1] < lo < hi < a[0]+b[0]
    for bounds in (a, b, (lo, hi)):
        print(tuple(float(x) for x in bounds))


def census(P):
    p = int(prevprime(P))
    rows = list(primerange(3, P+1))
    root, exact = integer_nthroot(P**5, 3)
    X = int(root)+int(not exact)
    N = np.arange(X+X%2, 2*X+1, 2)
    N = N[np.isin(N % p, [i % p for i in rows if i <= p])]
    a, b = np.zeros(len(N)), np.zeros(len(N))
    for q in rows:
        if q <= isqrt(P):
            continue
        counts = np.bincount(np.array(rows) % q, minlength=q)
        a += counts[N % q]*log(q)
        b += counts[(-N) % q]*(N % q != 0)*log(q)
    threshold = (np.log(N)/log(P)-0.5)*P
    print(P, len(N), sum(a >= threshold), sum(a+b >= threshold),
          min(abs(a+b-threshold)))


if __name__ == "__main__":
    witness()
    for prime in (101, 211, 401, 1009, 4001):
        census(prime)

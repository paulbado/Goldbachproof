"""Finite diagnostics of a parity-conditioned *surrogate*, not prime data.
No assertion of an asymptotic rate is made for these small sizes.
"""
from fractions import Fraction as Q
from math import gcd, isqrt, prod


def factors(N):
    spf = list(range(N + 1))
    for q in range(2, isqrt(N) + 1):
        if spf[q] == q:
            for j in range(q*q, N+1, q):
                if spf[j] == j:
                    spf[j] = q
    lam, mu = [1]*(N+1), [1]*(N+1)
    for j in range(2, N+1):
        p = spf[j]
        m = j//p
        lam[j] = -lam[m]
        mu[j] = 0 if m%p == 0 else -mu[m]
    return spf, lam, mu


def check(N, R):
    assert N%2 == 0
    spf, lam, mu = factors(N)
    ps = [q for q in range(2, N) if spf[q] == q]
    W = prod(q for q in ps if q < R)
    rho = prod(Q(q, q-1) for q in ps if q < R)
    r = next(q for q in ps if N%q)
    A1 = Ar = total = pairs = 0
    # Rational C^1 window; common factor N^-4 cancels.
    for i in range(21*N//100+1, (24*N+99)//100):
        n = N-i
        w = (100*i-21*N)**2*(24*N-100*i)**2
        if gcd(i, W) != 1 or gcd(i, N) != 1:
            continue
        V = 1 + lam[n]
        assert V in (0, 2)
        if not V:
            continue
        assert spf[n] != n and mu[n] == mu[n]**2
        assert gcd(n, N) == 1
        pairs += int(spf[n] == n)
        z = V*w
        total += z
        A1 += z*mu[n]
        Ar += z*mu[n]*int(n%r == 0)
    # First allowed dyadic prefix ending at r equals A1/(r-1)-Ar.
    b = 1 << ((r-1).bit_length()-1)
    assert all(gcd(d, N)>1 for d in range(b+1, r))
    D = Q(A1, r-1)-Ar
    assert pairs == 0 and total > 0
    # Numerically normalize by c N with exact c for the polynomial window:
    # integral_0^3 t^2(3-t)^2 dt / 100 = 81/1000.
    c = Q(81, 1000)
    norm = c*N**5
    return N, R, r, pairs, float(rho*total/norm), float(rho*D/norm)


if __name__ == "__main__":
    for N, R in [(702, 7), (3030, 11), (30024, 19), (300012, 31), (600012, 31)]:
        print(check(N, R))
    for r in range(3, 10000):
        assert Q(r*(r-2), 2*(r-1)**2) >= Q(3,8)
    assert Q(3,80)*Q(5,6) == Q(1,32)

"""Finite cyclic Fourier checks for common dilation. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
from cmath import exp
from math import gcd, pi

if not __debug__:
    raise RuntimeError("Enable assertions")


def e(u):
    return exp(2j*pi*float(u % 1))


def distance(u):
    return abs(u-round(u))


def kernel(H, u):
    return H*max(0, 1-H*distance(u))


def check_exponents():
    # Actual global estimate and the local Type I and Type II bounds.
    v, a = F(996, 1000), F(999, 1000)
    assert a+v-1 == F(995, 1000)
    assert F(102, 200)+F(28, 100)-F(993, 1000) < -F(1, 5)
    assert (F(102, 100)+F(6, 100))/2-3*F(993, 1000)/4 < -F(6, 100)
    assert F(1, 4)-F(65, 200) == -F(75, 1000)
    assert 2*(1-F(993, 1000))-F(3, 100) == -F(16, 1000)
    k, u, h = F(33, 1000), F(15, 100), F(149, 1000)
    saving = F(67, 1000)
    assert (1+k)/2+2*u-(1-k) == -F(1505, 10000)
    assert max(-h, (1+k+h)/2-3*(1-k)/4,
               F(1, 4)-(F(2, 3)-k+h)/2) <= -2*saving
    assert -2*saving+3*k < -k
    for eta in [F(0), F(25, 1000)]:
        cut = 1-(k-eta)/2
        assert cut <= v
        assert a-1+cut == a+(1-k+eta)-cut == F(9825, 10000)+eta/2
    # Sum H* and the two average errors, as powers of log P.
    assert 3-12 == -9 and 2-9 == -7 and 3-9 == -6
    assert -8-8 == -16 and -8-8//2 == -12
    assert (1-v)*2 == F(8, 1000)
    assert -(1-v)-F(1, 1000) == -F(5, 1000)
    assert F(44, 100) < F(4, 9)


def check_finite(q, r, H, N):
    # Tiny exact masks. For each step, compare the spectral calculation
    # with a finite inverse transform evaluated on the shifted arguments.
    D = q*r
    assert 2 < H < D and gcd(N, D) == 1
    I = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    def x(p, a):
        return sum((a-i) % p == 0 for i in I)-F(len(I), p)
    coeff = {p: [sum(e(F(-i*h, p)) for i in I)/p for h in range(p)]
             for p in (q, r)}
    K = [kernel(H, F(k, D)) for k in range(D)]
    assert sum(K) <= 3*D
    folded = [sum(float(K[k])*e(F(-a*k, D)) for k in range(D))/D
              for a in range(D)]
    assert all(abs(x.imag) < 1e-10 and x.real >= -1e-10 for x in folded)
    assert abs(sum(folded)-float(H)) < 1e-10
    phases = {}
    for h in range(1, q):
        for j in range(1, r):
            k = (h*r+j*q) % D
            assert k not in phases and gcd(k, D) == 1
            phases[k] = coeff[q][h]*coeff[r][j]*e(F(N*k, D))
    assert len(phases) == (q-1)*(r-1)
    for s in range(1, D):
        if gcd(s, D) != 1:
            continue
        keep = [k for k in phases if K[s*k % D]]
        assert len(keep) <= 2*D/H
        spectral = sum(phases[k]*float(K[s*k % D]) for k in keep)
        direct = sum(folded[a]*float(x(q, N+s*a)*x(r, N+s*a)) for a in range(D))
        assert abs(spectral-direct) < 1e-8
        for k in keep:
            h, j = k*pow(r, -1, q) % q, k*pow(q, -1, r) % r
            for d in (1, 2):
                for M in (1, N):
                    for sign in (1, -1):
                        phase = d*M*(F(h, q)+sign*F(j, r))
                        z = d*M*(h*r+sign*j*q) % D
                        assert D*distance(phase) == min(z, D-z)


if __name__ == '__main__':
    check_exponents()
    for q, r in combinations((5, 7, 11, 13), 2):
        for H in (F(8, 3), F(11, 2)):
            check_finite(q, r, H, 102)
    print("Passed exponents, dilated transform, counting, phases and CRT masks.")

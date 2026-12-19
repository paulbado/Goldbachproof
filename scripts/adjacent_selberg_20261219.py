#!/usr/bin/env python3
"""Rational check of the truncated logarithmic square on every prime row."""
from fractions import Fraction as F
from math import comb


def mixed(m, n):
    """Normalized overlap contribution from mixed cycles."""
    value = sum(
        comb(i+j-2, i-1) * comb(m+n-i-j, m-i)
        for i in range(1, m+1)
        for j in range(1, n+1)
    )
    return F(value, comb(m+n, m))


def bound(degree):
    k, K, R, T = map(F, (".268", "1.68", ".726", ".25"))
    c = R-K*k
    h = c/(1-k)
    assert 0 < T < h
    coeff = [F(1)]
    for n in range(1, degree+1):
        coeff.append(coeff[-1]*F(2*n-3, 2*n)*T/h)
        assert coeff[-1] < 0
    norm = sum(coeff)**2
    for m in range(1, degree+1):
        for n in range(1, degree+1):
            assert mixed(m, n) == F(m*n, m+n)
            norm += coeff[m] * coeff[n] * F(m*n, m+n)
    return c*norm+k*(K-F(1, 2))


if __name__ == "__main__":
    for degree in (2, 4, 8, 12, 16):
        result = bound(degree)
        print(f"degree {degree:2d}  {float(result):.12f}")
    assert result < F(".438362")

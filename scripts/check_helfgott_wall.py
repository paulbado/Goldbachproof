"""Numerical checks of the centered Fourier decomposition, not a proof.

The finite arc integrals use Ramanujan sums and the exact integrated
exponential formula. No sampling mesh in the Fourier variable is used.
"""
from math import gcd, isqrt, log, pi
import numpy as np
from scipy.signal import correlate
from sympy import integer_nthroot, mobius, primerange, totient


def arc_kernel(P, R):
    assert 2*R*R <= P
    lag = np.arange(1-P, P)
    out = np.zeros(len(lag))
    width_sum = 0.0
    for r in range(1, 2*R+1):
        t = r if r % 2 == 0 else 2*r
        if t > 2*R:
            continue
        w = R/(P*t)
        phi = int(totient(r))
        width_sum += 2*w*phi
        c = []
        for b in range(r):
            d = r//gcd(r, b)
            c.append(int(mobius(d))*phi//int(totient(d)))
        out += np.array(c)[lag % r]*2*w*np.sinc(2*w*lag)
    assert abs(out[P-1]-width_sum) < 1e-10 and width_sum <= 1+1e-12
    return out


def check(P):
    rows = np.array(list(primerange(3, P+1)))
    qs = rows[rows > isqrt(P)]
    prime = np.zeros(P)
    prime[qs-1] = 1
    mu = sum(log(q)/q for q in qs)
    x0 = int(integer_nthroot(P**5, 3)[0])+1
    x = x0 + x0 % 2
    vals = sorted({x, 2*x0, 2*(P**2//2), 2*((P**2//2)//P)*P})
    tests = 0
    for R in (2, 3, 5):
        kernel = arc_kernel(P, R)
        def integral(a, b):
            return np.dot(correlate(a, b, mode="full", method="fft"), kernel)
        a2 = integral(prime, prime)
        assert -1e-7 < a2 < prime.sum()+1e-7
        for N in vals:
            assert N % 2 == 0 and P**5 <= N**3 and N <= P**2
            f = np.zeros(P)
            diag = direct = 0.0
            for q in qs:
                idx = slice((N-1) % q, None, q)
                f[idx] += log(q)
                diag += len(f[idx])*log(q)**2
                direct += log(q)*np.count_nonzero((N-rows) % q == 0)
            g = f-mu
            assert abs(direct-f[rows-1].sum()) < 1e-7
            assert g @ g + 1e-7 >= diag-2*mu*f.sum()+P*mu**2
            low, b2 = integral(prime, g), integral(g, g)
            high = prime @ g-low
            assert -1e-6 < b2 < g @ g+1e-6
            assert low**2 <= a2*b2+1e-5
            assert high**2 <= (prime.sum()-a2)*(g @ g-b2)+1e-5
            small = f[rows[rows <= isqrt(P)]-1].sum()
            assert abs(direct-(small+mu*prime.sum()+low+high)) < 1e-7
            tests += 1
    return tests


if __name__ == "__main__":
    print(sum(check(p) for p in (101, 211, 401, 1009, 4001)), "arc tests passed")

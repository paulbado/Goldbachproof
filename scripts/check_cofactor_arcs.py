"""Checks for cofactor-arcs. Python 3.10+, NumPy, SymPy. No network.

The exponent comparisons and floor identities are exact. The Fourier
identities are tested numerically on finite samples only.
"""
from fractions import Fraction as F
from math import gcd, log, pi
from random import Random

import numpy as np
from sympy import integer_nthroot, primerange


def exponents():
    s, delta = F(1, 14), F(1, 21)
    # Worst endpoint for each affine exponent. Q=P^t, .9 <= t <= 1.
    powers = {"low": F(9, 10)+delta/2,
              "I+": F(1, 3)+(2+s-F(9, 10))/2,
              "I-": 1-(F(2, 3)-delta)/2}
    for t in (F(9, 10), F(1)):
        for tag, b, fmin, fmax in [
            ("lowF", F(1, 6), F(5, 3)-delta-t, F(1)),
            ("highF", F(1, 7), F(1), 2+s-t),
        ]:
            powers[tag+str(t)] = max(t-b/2, 5*t/8+(fmax+b)/4,
                                       9*t/8-(fmin+b)/4)
    assert max(powers.values()) == 1-s
    assert 1-s+3*delta/2 == 1
    assert 1-s+3*F(1, 24)/2 == F(111, 112)
    print("maximum prime exponent", max(powers.values()))


def e(x):
    return np.exp(2j*pi*x)


def check(P, N, t, r, H):
    primes = np.array([q for q in primerange(3, P+1) if q**10 > P**9])
    assert r < primes.min()
    W = np.log(primes)
    a = np.array([i for i in range(r) if gcd(i, r) == 1])
    d = np.arange(r)
    direct = np.zeros(len(a), dtype=complex)
    floors = direct.copy()
    half = direct.copy()
    h = np.arange(-H, H+1)
    h = h[h != 0]
    coeff = -1/(2j*pi*h)
    integer_hits = 0
    incorrect = 0
    err = 0.0
    for q, weight in zip(primes, W):
        bmin, bmax = (N-t-1)//q+1, (N-1)//q
        actual = np.bincount(np.arange(bmin, bmax+1, dtype=int) % r,
                             minlength=r)
        right, left = N-1-q*d, N-t-1-q*d
        expected = right//(r*q)-left//(r*q)
        assert np.array_equal(expected, actual)
        # Deliberate faulty lower floor misses a row at some endpoints.
        incorrect += int(np.any(expected != right//(r*q)-(left+1)//(r*q)))
        phase = e(a[:, None]*((N-q*d) % r)/r)
        direct += weight*(phase @ actual)
        floors += weight*(phase @ expected)
        for Y, sign in [(N-t-1, 1), (N-1, -1)]:
            rem = (Y-q*d) % (r*q)
            integer_hits += int((rem == 0).sum())
            x = rem/(r*q)
            terms = coeff*e(h*(Y % (r*q))/(r*q))
            psi = e(-np.outer(d, h)/r) @ terms
            filtered = r*e(a*(N % r)/r)*(
                ((a[:, None]*q+h) % r == 0) @ terms)
            assert np.allclose(phase @ psi, filtered, rtol=0, atol=1e-8)
            half += sign*weight*filtered
            err += weight*np.abs(x-0.5-psi).sum()
    assert np.allclose(direct, floors, atol=1e-8)
    if r == 1:
        half += t*(W/primes).sum()
    assert np.max(np.abs(direct-half)) <= err+1e-7
    # Parseval for classes of q, and the reduced numerator permutation.
    for k in (1, r, -2, H):
        z = W*e(k*((N-1) % (r*primes))/(r*primes))
        classes = np.zeros(r, dtype=complex)
        np.add.at(classes, primes % r, z)
        vec = ((a[:, None]*primes+k) % r == 0) @ z
        assert np.allclose(np.linalg.norm(vec)**2,
                           np.linalg.norm(classes)**2 if gcd(k, r) == 1 else 0)
        assert np.allclose(np.linalg.norm(classes)**2,
                           np.mean(np.abs(np.fft.fft(classes))**2))
    return integer_hits, incorrect


if __name__ == "__main__":
    exponents()
    rng = Random(4514)
    hits = bad = tests = 0
    for P in (101, 211, 401, 1009):
        root, exact = integer_nthroot(P**5, 3)
        X = int(root)+int(not exact)
        q = list(primerange(P//2, P+1))[-1]
        for r in (1, 2, 3, 4, 5, 6, 9, 10, 12, 17):
            for N in (X+X%2, P*P-1, q*(P-2)+1, rng.randrange(X//2+1, P*P//2)*2):
                for t in (1, P, int((N-1) % q), rng.randint(2, P)):
                    u, v = check(P, N, t, r, 3*r)
                    hits += u
                    bad += v
                    tests += 1
    assert hits and bad
    print(tests, "prefix tests,", hits, "integer endpoints,",
          bad, "detected off-by-one prime blocks")

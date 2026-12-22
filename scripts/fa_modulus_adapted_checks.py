#!/usr/bin/env python3
"""Independent exact/numerical checks for Proposition FA (not a proof)."""
from fractions import Fraction
from math import gcd, isclose, log, sqrt, pi
import cmath
import random


def primes(n):
    out = []
    for x in range(3, n + 1, 2):
        if all(x % p for p in range(3, int(sqrt(x)) + 1, 2)):
            out.append(x)
    return out


def inv(a, m):
    return pow(a, -1, m)


def phase_identity_trials(trials=20000):
    rng = random.Random(20261222)
    ps = primes(97)
    for _ in range(trials):
        s = rng.choice(ps)
        m = rng.randrange(1, 200)
        while gcd(m, s) != 1:
            m = rng.randrange(1, 200)
        a = rng.randrange(1, 50)
        q = rng.randrange(1, 500)
        while gcd(q * (q + m * a), m * s) != 1:
            q = rng.randrange(1, 500)
        n = rng.randrange(1, 500)
        k = rng.choice([x for x in range(-50, 51) if x])
        # Modular phase difference after q -> q+ma, modulo 1.
        # Correlation order f(q) * conjugate(f(q+ma)).
        lhs = Fraction(n * k, m * s) * (
            inv(q + m * a, m * s) - inv(q, m * s)
        )
        rhs = Fraction(-n * k * a * inv(q * (q + m * a), s), s)
        if (lhs - rhs).denominator != 1:
            raise AssertionError((m, s, a, q, n, k, lhs, rhs))
        # Archimedean phase difference is exact over Q.
        arch_lhs = Fraction(n * k, m * s) * (
            Fraction(1, q) - Fraction(1, q + m * a)
        )
        arch_rhs = Fraction(n * k * a, s * q * (q + m * a))
        assert arch_lhs == arch_rhs
    return trials


def complete_sum_checks():
    """Check a uniform O(sqrt(p)*sqrt(gcd(j,p))) shape for prime moduli."""
    worst = (0.0, None)
    count = 0
    rng = random.Random(1980)
    for p in primes(97):
        exhaustive = p <= 31
        triples = ((d, c, j) for d in range(1, p) for c in range(p) for j in range(p)) if exhaustive else (
            (rng.randrange(1, p), rng.randrange(p), rng.randrange(p)) for _ in range(2500)
        )
        for d, c, j in triples:  # d = ma (mod p), c = nka (mod p)
                    total = 0j
                    for x in range(p):
                        if x == 0 or (x + d) % p == 0:
                            continue
                        phase = (-c * inv(x * (x + d), p) + j * x) % p
                        total += cmath.exp(2j * pi * phase / p)
                    scale = sqrt(p * gcd(j, p))
                    ratio = abs(total) / scale
                    count += 1
                    if ratio > worst[0]:
                        worst = (ratio, (p, d, c, j, abs(total)))
    # A generous absolute constant: the experiment is a consistency check only.
    assert worst[0] < 4.01, worst
    return count, worst


def exponent_checks(trials=10000):
    rng = random.Random(622)
    for _ in range(trials):
        K = rng.uniform(5 / 3, 1.999)
        t = rng.uniform(0.5001, 0.9999)
        h = (4 * t - K) / 14
        delta = rng.uniform(1e-7, 0.8 * min(h, 1 - t))
        lam = 1 - t + h - delta
        rho = h - delta / 2
        sigma = 1 - t - delta / 2
        alpha = 4 * h - 2 * delta
        assert isclose(rho + sigma, lam, abs_tol=1e-13)
        assert alpha + 2 * rho < t
        e1 = (1 + t + sigma) / 2
        e2 = lam + t - alpha / 4
        e3 = lam + t - alpha / 4 + (1 + t - K - 2 * rho) / 4
        e4 = lam + 3 * t / 4 + (K - 1 + 2 * rho + sigma + alpha - t) / 8
        assert e1 < 1 and e2 < 1 and e3 < 1 and e4 < 1
        assert isclose(e1, 1 - delta / 4, abs_tol=1e-13)
        assert isclose(e2, 1 - delta / 2, abs_tol=1e-13)
        assert isclose(e4, 1 - 23 * delta / 16, abs_tol=1e-13)
    return trials



def square_root_s_cancellation_ceiling():
    """Best formal cost if the unsupported joint s-sum gains square-root cancellation."""
    K = 5 / 3
    crossing = 29 / 36
    cost = (28 / 11) * log(282 / 161) + 4 * log(23 / 16)
    budget = 7 / 6
    assert abs(cost - 2.8783561353667664) < 1e-13
    assert cost > budget
    # The crossing is lambda_FA,1/2 = lambda_F.
    lam_joint = (15 - K - 11 * crossing) / 14
    lam_f = (6 - K - 3 * crossing) / 6
    assert isclose(lam_joint, lam_f, abs_tol=1e-15)
    return crossing, cost, cost / budget


def numeric_consequences():
    K = 5 / 3
    theta_fa = 0.5 + (9 - K) / 10 * (1 - __import__("math").exp(-5 * (K - 0.5) / 14))
    cost = (14 / 5) * log(198 / 133) + 4 * log(19 / 12)
    assert abs(theta_fa - 0.7498902) < 2e-7
    assert abs(cost - 2.9523) < 1e-4
    return theta_fa, cost


if __name__ == "__main__":
    phase_count = phase_identity_trials()
    count, worst = complete_sum_checks()
    exponent_count = exponent_checks()
    theta, cost = numeric_consequences()
    crossing_sqrt, cost_sqrt, ratio_sqrt = square_root_s_cancellation_ceiling()
    print(f"phase identities: {phase_count} checked")
    print(f"prime complete sums: {count} exact cases; worst normalized ratio={worst[0]:.6f}; case={worst[1]}")
    print(f"block exponent identities/inequalities: {exponent_count} checked")
    print(f"theta_FA(5/3)={theta:.10f}; combined full-range cost={cost:.10f}")
    print(f"formal sqrt(s) ceiling: crossing={crossing_sqrt:.10f}; cost={cost_sqrt:.10f}; budget ratio={ratio_sqrt:.10f}")

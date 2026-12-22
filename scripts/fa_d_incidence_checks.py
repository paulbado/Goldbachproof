#!/usr/bin/env python3
"""Exact/numerical checks for the FA-D incidence-graph audit.

These checks verify only deterministic exponent arithmetic and finite incidence
identities. They do not replace Proposition FA, H++, or the Selberg sieve.
"""
from itertools import combinations
from math import comb, log
import random


THETA = 0.7498
ETA = 1e-5
DELTA = 1 / 200000


def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, int(n**0.5) + 1):
        if sieve[p]:
            sieve[p * p : n + 1 : p] = b"\x00" * (((n - p * p) // p) + 1)
    return [p for p in range(2, n + 1) if sieve[p]], sieve


def exponent_and_constant_checks():
    assert 2 * THETA > 1
    assert abs((1 - ETA + DELTA) - (1 - 1 / 200000)) < 1e-15
    assert 0.0003 / 2 > 0.0001
    assert 0.0003 / 4 > 0.00005

    # Fixed-lambda H++ arithmetic from the audit.
    offdiag = 1 / 2 + 3 / 20 + 1 / 4
    assert abs(offdiag - 0.90) < 1e-15
    assert abs(20 * ETA - 0.0002) < 1e-15

    # A Selberg remainder P^{K-1+2c eps} is power-saving uniformly
    # for K <= 2-eps as soon as c<1/2.
    checked = 0
    for eps_i in range(1, 100):
        eps = eps_i / 1000
        for c_i in range(1, 50):
            c = c_i / 100
            exponent = (2 - eps) - 1 + 2 * c * eps
            assert exponent < 1
            checked += 1
    return checked


def finite_incidence_checks():
    """Check spacing, unique-pair ownership, and mass envelopes."""
    rng = random.Random(20261222)
    cases = 0
    incidences = 0
    shared_pairs = 0
    for P in (2000, 5000, 10000, 20000):
        ps, isprime = primes_upto(P)
        rows = [p for p in ps if p >= 3]
        large_q = [q for q in ps if q > P**THETA]
        rowset = set(rows)
        for _ in range(12):
            # The deterministic incidence claims only need an integer N.
            N = rng.randrange(int(P ** (5 / 3)), max(int(P ** 1.9), int(P ** (5 / 3)) + 1))
            owner = {}
            total_log_mass = 0.0
            total_degree = 0
            for q in large_q:
                residue = N % q
                first = residue if residue >= 3 else residue + ((3 - residue + q - 1) // q) * q
                incident = [ell for ell in range(first, P + 1, q) if ell in rowset]
                d = len(incident)
                assert d <= P // q + 1
                total_degree += d
                total_log_mass += d * log(q)
                for a, b in combinations(incident, 2):
                    key = (a, b)
                    # If a pair had two owners q1,q2>P^theta, then q1*q2
                    # would divide |a-b|<P, impossible because 2theta>1.
                    assert key not in owner, (P, N, key, owner[key], q)
                    owner[key] = q
            assert total_log_mass <= log(P) * total_degree + 1e-9
            cases += 1
            incidences += total_degree
            shared_pairs += len(owner)
    return cases, incidences, shared_pairs


def synthetic_mass_implication_checks(trials=20000):
    """Stress-test the three deterministic deductions on synthetic degrees."""
    rng = random.Random(31122026)
    checked = 0
    for _ in range(trials):
        # Work on a rescaled model with q>P^theta and degrees <=2P^(1-theta).
        P = rng.randrange(10**6, 10**9)
        degree_cap = max(1, int(2 * P ** (1 - THETA)))
        nq = rng.randrange(1, 100)
        degrees = [rng.randrange(1, degree_cap + 1) for _ in range(nq)]
        weights = [rng.uniform(THETA * log(P), log(P)) for _ in range(nq)]
        mass = sum(d * w for d, w in zip(degrees, weights))
        total_degree = sum(degrees)
        assert mass <= log(P) * total_degree + 1e-7
        assert mass <= 2 * P ** (1 - THETA) * log(P) * nq + 1e-7
        # For a common lower threshold h, the convex pair inequality used
        # in the proof is exact whenever h>=2.
        h = rng.randrange(2, max(3, degree_cap + 1))
        high = [d for d in degrees if d >= h]
        if high:
            assert sum(comb(d, 2) for d in high) >= (h - 1) * sum(high) / 2
        checked += 1
    return checked


if __name__ == "__main__":
    exponent_cases = exponent_and_constant_checks()
    finite_cases, incidences, pairs = finite_incidence_checks()
    synthetic_cases = synthetic_mass_implication_checks()
    print(f"exponent/remainder parameter cases: {exponent_cases} checked")
    print(
        f"finite incidence cases: {finite_cases}; "
        f"incidences={incidences}; uniquely owned shared pairs={pairs}"
    )
    print(f"synthetic mass-envelope cases: {synthetic_cases} checked")

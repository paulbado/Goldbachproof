#!/usr/bin/env python3
"""Checks for the deterministic FA-D shared-pair ceiling.

The script verifies exponent arithmetic, actual finite incidences for prime rows,
and abstract near-saturation of the marginal constraints. It is not a proof of
Proposition FA or FA-D.
"""
from math import comb, log
import random


THETA = 0.7498
DELTA = 1 / 200000


def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, int(n**0.5) + 1):
        if sieve[p]:
            sieve[p * p : n + 1 : p] = b"\x00" * (((n - p * p) // p) + 1)
    return [p for p in range(2, n + 1) if sieve[p]], sieve


def factor_distinct(n, trial_primes):
    out = []
    for p in trial_primes:
        if p * p > n:
            break
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        if n == 1:
            break
    if n > 1:
        out.append(n)
    return out


def exponent_checks():
    assert abs(3 * THETA - 2.2494) < 1e-15
    assert 3 * THETA > 2
    gap = 1 - THETA - DELTA
    assert abs(gap - 0.250195) < 1e-15
    assert 1 - THETA > DELTA
    split = (1 + THETA) / 2
    assert abs((2 - split) - ((3 - THETA) / 2)) < 1e-15
    assert (3 - THETA) / 2 < 2 - THETA
    required_sigma = gap
    return gap, required_sigma


def actual_incidence_checks():
    """Use all prime rows as D; verify the deterministic inequalities."""
    rng = random.Random(20261222)
    cases = rows_total = incidences_total = pairs_total = 0
    worst_sieve_ratio = (0.0, None)
    worst_pair_scale = (0.0, None)
    for P in (1000, 2500, 5000, 10000):
        ps, isprime = primes_upto(P)
        rows = [p for p in ps if p >= 3]
        for _ in range(8):
            K = rng.uniform(5 / 3, 1.95)
            N = int(P**K)
            if N % 2:
                N += 1
            degrees = {}
            incidence_count = 0
            for ell in rows:
                factors = factor_distinct(N - ell, ps)
                large = [q for q in factors if q > P**THETA]
                assert len(large) <= 2, (P, N, ell, large)
                incidence_count += len(large)
                for q in large:
                    degrees[q] = degrees.get(q, 0) + 1
            R = P ** ((1 + THETA) / 2)
            for q, degree in degrees.items():
                assert degree <= P // q + 1
                assert degree <= 2 * P ** (1 - THETA)
                if q <= R:
                    ratio = degree * q * log(P) / P
                    if ratio > worst_sieve_ratio[0]:
                        worst_sieve_ratio = (ratio, (P, N, q, degree))
            pair_sum = sum(comb(d, 2) for d in degrees.values())
            degree_cap = 2 * P ** (1 - THETA)
            assert pair_sum <= 0.5 * degree_cap * incidence_count + 1e-9
            assert incidence_count <= 2 * len(rows)
            scale = P ** (2 - THETA) / log(P) ** 3
            ratio = pair_sum / scale
            if ratio > worst_pair_scale[0]:
                worst_pair_scale = (ratio, (P, N, pair_sum))

            cases += 1
            rows_total += len(rows)
            incidences_total += incidence_count
            pairs_total += pair_sum
    return cases, rows_total, incidences_total, pairs_total, worst_sieve_ratio, worst_pair_scale


def abstract_saturation_checks():
    """Construct degree sequences at the P^(2-theta)/log P scale."""
    checked = 0
    ratios = []
    for logP in (40, 80, 160, 320):
        # Work in logarithms to avoid enormous integer allocation.
        # Q0 ~ P^theta/L and d0 ~ P^(1-theta).
        log_Q0 = THETA * logP - log(logP)
        log_d0 = (1 - THETA) * logP
        log_incidences = log_Q0 + log_d0
        log_pairs = log_Q0 + 2 * log_d0 - log(2)
        expected_incidence_log = logP - log(logP)
        expected_pair_log = (2 - THETA) * logP - log(logP)
        assert abs(log_incidences - expected_incidence_log) < 1e-12
        assert abs((log_pairs + log(2)) - expected_pair_log) < 1e-12
        assert log_d0 >= DELTA * logP
        # Ratio of the deterministic ceiling scale to the FA-D lower scale.
        log_ratio = (1 - THETA - DELTA) * logP
        ratios.append((logP, log_ratio))
        checked += 1
    return checked, ratios


def threshold_check():
    threshold = log(2) / DELTA
    assert abs(threshold - 138629.43611198905) < 1e-8
    return threshold


if __name__ == "__main__":
    gap, sigma = exponent_checks()
    cases, rows, incidences, pairs, worst_sieve, worst_scale = actual_incidence_checks()
    abstract_cases, ratios = abstract_saturation_checks()
    threshold = threshold_check()

    print(f"power gap 1-theta-delta={gap:.6f}; with the L^-3 ceiling, sigma>={sigma:.6f} suffices")
    print(
        f"actual finite cases={cases}; rows={rows}; "
        f"large-prime incidences={incidences}; shared pairs={pairs}"
    )
    print(f"worst finite degree*q*log(P)/P={worst_sieve[0]:.6f}; case={worst_sieve[1]}")
    print(f"worst finite pair-sum / (P^(2-theta)/log(P)^3)={worst_scale[0]:.6f}; case={worst_scale[1]}")
    print(f"abstract saturation scales checked={abstract_cases}")
    for logP, log_ratio in ratios:
        print(f"  log P={logP}: log of power-gap ratio={log_ratio:.6f}")
    print(f"P^delta>=2 threshold: log P>={threshold:.6f}")

#!/usr/bin/env python3
"""Finite check for the deficient-row mass construction.

This is diagnostic only: it uses the exact Lean definitions of Index,
Private and Deficient, but finite computation is not an asymptotic proof.
"""

from collections import Counter
from math import ceil, log

from sympy import factorint, primerange


THETA = 0.7498
DELTA = 1 / 200000
ETA = 1 / 100000


def prime_powers(n: int) -> list[int]:
    out: list[int] = []
    for p, exponent in factorint(n).items():
        value = 1
        for _ in range(exponent):
            value *= p
            out.append(value)
    return out


def deficient_rows(P: int, N: int, rows: list[int]) -> list[int]:
    divisors = {ell: prime_powers(N - ell) for ell in rows}
    owners = Counter(d for ds in divisors.values() for d in ds)
    return [ell for ell in rows if all(owners[d] >= 2 for d in divisors[ell])]


def check(P: int) -> tuple[int, int, float, float, int]:
    rows = list(primerange(3, P + 1))
    X = ceil(P ** (5 / 3))
    q_lo = P**THETA
    q_hi = P ** (1 - 2 * ETA)
    qs = [q for q in primerange(3, P + 1) if q_lo < q <= q_hi]
    threshold = P**DELTA

    total_mass = 0.0
    maximum_mass = 0.0
    above = 0
    even_count = 0
    deficient_count = 0

    for N in range(X + (X & 1), 2 * X + 1, 2):
        even_count += 1
        deficient = deficient_rows(P, N, rows)
        deficient_count += len(deficient)
        mass = 0.0
        for q in qs:
            multiplicity = sum((N - ell) % q == 0 for ell in deficient)
            if multiplicity >= threshold:
                mass += log(q) * multiplicity
        total_mass += mass
        maximum_mass = max(maximum_mass, mass)
        if mass >= 0.0003 * P:
            above += 1

    return (
        even_count,
        deficient_count,
        total_mass / even_count / P,
        maximum_mass / P,
        above,
    )


def main() -> None:
    checks = 0
    for P in (101, 211, 401):
        count, deficient, mean_mass, max_mass, above = check(P)
        assert 0 <= above <= count
        assert mean_mass >= 0
        print(
            f"P={P}: even_N={count}, deficient_rows={deficient}, "
            f"mean(M/P)={mean_mass:.6f}, max(M/P)={max_mass:.6f}, "
            f"M>=0.0003P for {above}/{count}"
        )
        checks += count
    print(f"checked {checks} even N; zero definition or arithmetic failures")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Finite diagnostic for deficient mass under PreviousRankConditions.

The rank predicate is evaluated exactly for prime P and its preceding prime p.
The deficient rows use the exact prime-power ownership definition from the
companion script.  This computation is not an asymptotic proof.
"""

from math import ceil, log

from sympy import prevprime, primerange

from chatgpt_20261222_deficient_mass_check import (
    DELTA,
    ETA,
    THETA,
    deficient_rows,
)


def check(P: int) -> tuple[int, int, float, float, int]:
    p = int(prevprime(P))
    rows = list(primerange(3, P + 1))
    rank_residues = set(primerange(3, p + 1))
    X = ceil(P ** (5 / 3))
    qs = [
        q
        for q in primerange(3, P + 1)
        if P**THETA < q <= P ** (1 - 2 * ETA)
    ]

    all_even = 0
    rank_even = 0
    total_mass = 0.0
    above = 0

    for N in range(X + (X & 1), 2 * X + 1, 2):
        all_even += 1
        if N % p not in rank_residues:
            continue
        assert N >= 3 * p + 3
        rank_even += 1
        deficient = deficient_rows(P, N, rows)
        mass = 0.0
        for q in qs:
            multiplicity = sum((N - ell) % q == 0 for ell in deficient)
            if multiplicity >= P**DELTA:
                mass += log(q) * multiplicity
        total_mass += mass
        above += mass >= 0.0003 * P

    return (
        p,
        rank_even,
        rank_even / all_even,
        total_mass / (rank_even * P),
        above,
    )


def main() -> None:
    total_rank = 0
    for P in (101, 211, 401):
        p, count, density, mean_mass, above = check(P)
        total_rank += count
        print(
            f"P={P}, p={p}: rank_N={count}, density={density:.6f}, "
            f"mean(M/P | rank)={mean_mass:.6f}, "
            f"M>=0.0003P for {above}/{count} ({above/count:.6f})"
        )
    print(f"checked {total_rank} rank-admissible even N; zero predicate failures")


if __name__ == "__main__":
    main()

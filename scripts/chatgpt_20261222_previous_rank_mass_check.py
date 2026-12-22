#!/usr/bin/env python3
"""Finite diagnostic for deficient mass under PreviousRankConditions.

The rank predicate is evaluated exactly for prime P and its preceding prime p.
The deficient rows use the exact prime-power ownership definition from the
companion script.  This computation is not an asymptotic proof.
"""

from collections import Counter
from itertools import combinations
from math import gcd, log

from sympy import factorint, integer_nthroot, prevprime, primerange

from chatgpt_20261222_deficient_mass_check import deficient_rows


def check(P: int) -> tuple[int, int, float, float, int]:
    p = int(prevprime(P))
    rows = list(primerange(3, P + 1))
    rank_residues = {j % p for j in primerange(3, p + 1)}
    assert 0 in rank_residues
    root, exact = integer_nthroot(P**5, 3)
    X = root + int(not exact)
    assert 1 < P <= 2**200000  # ceil(P^delta) = 2
    lower = P**3749
    upper = P**49999
    qs = [
        q
        for q in primerange(3, P + 1)
        if q**5000 > lower and q**50000 <= upper
    ]
    # The wider PR #40 band is nonempty in the toy examples. Some q can
    # equal p here, so test the variance step only at invertible moduli.
    d = len(rows)
    classes = {q: Counter(i % q for i in rows) for q in qs}
    variance = Counter()
    sizes = Counter()
    simultaneous = 0
    dyad = {q for q in qs if q**5000 <= (2**5000) * lower}
    assert min(qs)**3 > 2*X and min(qs)**2 > P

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
        sizes[N % p] += 1
        # Independently reconstruct Private via unique positive maxima.
        vals = {i: factorint(N-i) for i in rows}
        private = {}
        for r in set().union(*vals.values()):
            exponent = max(v.get(r, 0) for v in vals.values())
            owners = [i for i, v in vals.items() if v.get(r, 0) == exponent]
            if len(owners) == 1:
                private[owners[0]] = r
        assert set(rows) - set(deficient) == set(private)
        touched = {i for i in private if any((N-i) % q == 0 for q in qs)}
        assert len(touched) == len({private[i] for i in touched})
        assert all(private[i] <= max(max(qs), 2*X//min(qs)) for i in touched)
        mass = 0.0
        lost = pairs = small_pairs = 0
        for q in qs:
            n = classes[q][N % q]
            if gcd(2*p, q) == 1:
                variance[N % p, q] += (q*n - d)**2
            multiplicity = sum((N - ell) % q == 0 for ell in deficient)
            lost += n - (multiplicity if multiplicity >= 2 else 0)
            count = multiplicity * (multiplicity-1) // 2
            pairs += count
            if q in dyad:
                small_pairs += count
            if multiplicity >= 2:
                mass += log(q) * multiplicity
        assert lost <= 2*len(touched) + len(qs)
        shared = [gcd(N-i, N-j) for i, j in combinations(deficient, 2)]
        assert pairs == sum(any(g % q == 0 for q in qs) for g in shared)
        assert small_pairs == sum(any(g % q == 0 for q in dyad) for g in shared)
        simultaneous += mass >= 0.0003 * P and small_pairs > 0
        total_mass += mass
        above += mass >= 0.0003 * P

    assert set(sizes) == rank_residues
    for q in qs:
        if gcd(2*p, q) != 1:
            continue
        energy = sum((q*classes[q][a] - d)**2 for a in range(q))
        for a, T in sizes.items():
            assert variance[a, q] <= ((T+q-1)//q)*energy
    print(f"P={P}, zero residue={sizes[0]}, mass plus dyadic pair={simultaneous}")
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

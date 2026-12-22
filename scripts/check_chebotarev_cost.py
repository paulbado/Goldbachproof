#!/usr/bin/env python3
"""Finite LP checks for signed majorants from bounded cyclic quotients.

Run with Python 3.10+, NumPy and SciPy. The optimizer is numerical.
Matrices use exact 0/1 coset indicators. No analytic claim follows from
the finite list of examples.
"""

from math import gcd, lcm

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, hstack


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def quotient_blocks(n, r):
    """One full block of cosets per distinct kernel on C_n x C_r."""
    size = n * r
    index = np.arange(size)
    x, y = divmod(index, r)
    blocks = {}
    for a in range(n):
        for b in range(r):
            d = lcm(n // gcd(n, a), r // gcd(r, b))
            # (a/n,b/r) has order d. Scale into Z/d before reducing.
            residue = ((d * a // n) * x + (d * b // r) * y) % d
            kernel = tuple(index[residue == 0])
            if kernel not in blocks:
                assert np.all(np.bincount(residue) == size // d)
                blocks[kernel] = csc_matrix(
                    (np.ones(size), (index, residue)), shape=(size, d)
                )
    return x, y, list(blocks.values())


def check(n, r=1):
    x, y, blocks = quotient_blocks(n, r)
    size = n * r
    weight = 0 if r == 1 else 2
    target = (x == 0).astype(float) + weight * (y == 0)
    caps = divisors(lcm(n, r))
    assert sorted({b.shape[1] for b in blocks}) == caps
    worst = 0.0
    for cap in caps:
        d = max(t for t in divisors(n) if t <= cap)
        e = max(t for t in divisors(r) if t <= cap)
        # Exact integer upper certificate. Divide by size for the mean.
        witness = (x % d == 0).astype(int) + weight * (y % e == 0)
        predicted = size // d + weight * (size // e)
        assert np.all(witness >= target) and witness.sum() == predicted
        A = hstack([b for b in blocks if b.shape[1] <= cap], format="csc")
        costs = np.asarray(A.sum(axis=0)).ravel()
        result = linprog(costs, A_ub=-A, b_ub=-target, bounds=(None, None),
                         method="highs")
        assert result.success, (n, r, cap, result.message)
        dual = -result.ineqlin.marginals
        err = max(abs(result.fun - predicted), abs(dual @ target - predicted),
                  np.max(target - A @ result.x), np.max(-dual),
                  np.max(np.abs(A.T @ dual - costs)))
        assert err < 1e-7, (n, r, cap, result.fun, predicted, err)
        worst = max(worst, err)
    return len(caps), worst


if __name__ == "__main__":
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
              53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109,
              113, 127)
    mixed = [(2, 4), (4, 6), (6, 10), (6, 12), (10, 12), (12, 18),
             (12, 16), (10, 18), (16, 18), (6, 30)]
    for label, groups in [("cyclic", [(q-1, 1) for q in primes]),
                          ("mixed", mixed)]:
        tests = [check(n, r) for n, r in groups]
        print(f"{label}: {len(groups)} groups, {sum(k for k, _ in tests)} caps, "
              f"max absolute residual {max(z for _, z in tests):.3g}")

"""Combine an independent small-rank sieve with the four Table 8 upper bounds.

The external record data are inputs. Only integer arithmetic is used here.
Run with Python 3, without -O, from this directory or its parent.
"""
from array import array
from math import isqrt

from first_rank_gap_20261219 import last_multiple, large_factor

# Oliveira e Silva, Herzog and Pardi, Math. Comp. 83 (2014), Table 8.
# Lower and upper rank endpoints, upper bound for both preceding gaps.
BINS = ((30_000_000, 120_000_000, 220),
        (120_000_000, 10**9, 282),
        (10**9, 10**11, 464),
        (10**11, 4*10**18, 1476))


def sufficient(P, G):
    # 99P <= 100p, 100P <= P^(5/3), 20G <= 19P^(8/25).
    return (P >= 100*G and P*P >= 100**3
            and (20*G)**25 <= 19**25*P**8)


def check_bins():
    assert 20*max(g for _, _, g in BINS) < 19*1554
    assert (20*(545_000 + 1476))**25 < 19**25*(10**18)**8
    for i, (left, right, bound) in enumerate(BINS):
        assert left <= right and sufficient(left, bound)
        if i:
            assert BINS[i-1][1] == left
        print("record input", left, right, bound, "integer inequalities passed")


def small_ranks(limit):
    sieve = bytearray(b"\x01")*(limit + 1)
    sieve[0:2] = bytes(2)
    for q in range(2, isqrt(limit)+1):
        if sieve[q]:
            sieve[q*q::q] = bytes((limit-q*q)//q+1)
    odd = array('I', (q for q in range(3, limit+1, 2) if sieve[q]))
    total = skipped = gap_pass = second_pass = largest = last_P = 0
    for k in range(2, len(odd)):
        P, p, s = odd[k], odd[k-1], odd[k-2]
        if P < 74:
            continue
        total += 1
        gap = p - s
        if 100*p >= 99*P and P*P >= 100**3 and (20*gap)**25 <= 19**25*P**8:
            skipped += 1
            continue
        hi = last_multiple(P, p)
        first = max((3*p+3 + 2*p-1)//(2*p), (p+2-gap)//(2*gap)+1)
        for c in range(first, hi+1):
            N = 2*c*p
            if N**3 < P**5:
                continue
            assert N**25 <= P**42 and (N+p)*gap >= p*(p+3)
            gap_pass += 1
            i = 1 + (N - 1) % s
            if i < 3 or not sieve[i]:
                continue
            second_pass += 1
            for ell in odd:
                assert ell <= P
                r = large_factor(N-ell, P, odd)
                if r:
                    assert r >= P and (N-ell) % r == 0
                    largest = max(largest, ell)
                    last_P = max(last_P, P)
                    break
            else:
                raise AssertionError((P, N))
    print("prime ranks", total, "skipped by power inequality", skipped)
    print("after gap", gap_pass, "after residue", second_pass,
          "largest index used", largest, "largest rank needing factorization", last_P)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to retain the checks.")
    check_bins()
    small_ranks(BINS[0][0])

"""Finite tests of the shifted marks. Python 3.10+ and SymPy.

Toy bands and exact congruences, with rational scores to test the
energy inequality separately from the prime-counting asymptotics.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt
from random import Random

from sympy import factorint, integer_nthroot, primerange


def check(P, N, lower, upper, choose_last):
    assert P**5 <= N**3 and N <= P**2 and N % 2 == 0
    assert upper*P < N-P and upper**2 < P
    marks = [a for a in primerange(lower+1, upper+1) if N % a]
    original = set()
    groups = defaultdict(list)
    for ell in primerange(isqrt(P)+1, P+1):
        hits = [a for a in marks if (N-ell) % a == 0]
        for a in hits:
            m = (N-ell)//a
            assert m not in original
            original.add(m)
        if not hits:
            continue
        a = hits[-1] if choose_last else hits[0]
        i = ell//a
        assert ell == a*i+N % a
        assert (N-ell)//a == N//a-i
        # A bounded signed test vector. No logarithms required.
        x = F(ell % 31-15, 8)
        groups[i].append((a, ell, x))

    size = sum(map(len, groups.values()))
    pairs = exceptional = 0
    score = diag = energy = total = F(0)
    example = None
    for i, rows in groups.items():
        D = len(rows)
        s = sum(x for _, _, x in rows)
        total += s
        energy += s*s/D
        diag += sum(x*x for _, _, x in rows)/D
        for (a, ell, x), (b, j, y) in combinations(rows, 2):
            assert a != b and ell != j
            pairs += 1
            assert b*ell-a*j == N*(b-a)-a*b*(N//a-N//b)
            delta = abs(N//a-N//b)
            assert delta > 0
            common = gcd(N-ell, N-j)
            bad = any(q*q > P for q in factorint(common))
            by_shift = any(q*q > P and (N//a-i) % q == 0
                           for q in factorint(delta))
            assert bad == by_shift
            exceptional += bad
            score += 2*x*y/D
            if not bad and example is None:
                example = P, N, i, a, ell, b, j
    assert score+diag == energy and energy*size >= total**2
    assert (2*pairs+size)*len(groups) >= size**2
    return len(original), size, pairs, exceptional, example


def main():
    log3_lower = 2*sum(F(1, (2*i+1)*2**(2*i+1)) for i in range(5))
    fraction = F(1, 2)-1/(1+log3_lower)
    assert fraction > 0 and fraction**2/2 > F(1, 4000)
    assert 2*F(6, 25)+F(1, 2)-F(2, 25) == F(9, 10)
    rng = Random(4655)
    total = [0]*4
    cases = 0
    first = None
    for P in (101, 401, 1009, 4001):
        root, exact = integer_nthroot(P**5, 3)
        X = int(root)+int(not exact)
        for N in [X+X%2, P**2-1]+[rng.randrange((X+1)//2, P**2//2)*2
                                    for _ in range(16)]:
            # The actual band is often empty at small P. Also stress a
            # wider toy band, still satisfying the two geometric conditions.
            B, A = (int(integer_nthroot(P**b, 25)[0]) for b in (2, 6))
            for lower, upper in ((B, A), (2, isqrt(P))):
                for last in (False, True):
                    row = check(P, N, lower, upper, last)
                    cases += 1
                    total = [x+y for x, y in zip(total, row)]
                    first = first or row[-1]
    print("cases, marked incidences, selected rows, pairs, shared-prime pairs")
    print(cases, *total)
    print("first clean pair (P,N,i,a,ell,b,j)", first)
    assert total[2] > total[3] > 0


if __name__ == "__main__":
    main()

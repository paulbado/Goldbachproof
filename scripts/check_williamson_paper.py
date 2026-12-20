"""Reproduce the numerical inequalities in the Williamson paper.

Run python3 -B scripts/check_williamson_paper.py from the project root.
Only the standard library is needed. All assertions use integers or fractions.
The decimal conversions are for display. This script does not test asymptotic
estimates or establish either wall at rank 74.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, isqrt
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
HALF = Q(1, 2)


def reduced_log(y):
    """Lower and upper bounds from the atanh expansion for 1 <= y <= 2."""
    assert 1 <= y <= 2
    v = (y - 1) / (y + 1)
    lo = 2 * sum(v ** (2*i + 1) / (2*i + 1) for i in range(20))
    return lo, lo + 2 * v**41 / (41 * (1 - v*v))


def log_bounds(y):
    assert y >= 1
    y = Q(y)
    n = 0
    while y > 2:
        n += 1
        y /= 2
    return tuple(u + n*v for u, v in zip(reduced_log(y), reduced_log(Q(2))))


def check_height():
    j = 11
    p = Q(2, (j-1)**2 * (j+2))
    a = p + Q(3*j-2, j*(j-1)*(j+2))
    assert p == Q(1, 650) and a == Q(83, 3575)
    m = 3*a / (2*(1+a))
    for k, limit in [(Q(51, 5), Q("10.192")), (Q(15), Q("13.57"))]:
        b = (a - p*(k-1)) / (2*(1+a))
        assert 0 < b < Q(".005") and 0 < b/m < Q(".131")
        upper = HALF + 2*log_bounds(1/(2*b))[1] + 2*m/(1-m)*log_bounds(1/m)[1]
        assert upper < limit < k-Q(".007")
        print(f"Height coefficient at {k} < {float(upper):.10f} (rounded)")
    upper = HALF + 2*log_bounds(10)[1] + 2*log_bounds(1+Q(".05")*225/Q(".14"))[1]
    assert upper < Q("13.91")
    assert Q("1.5") / (2*Q("1.01")*(2+Q(1,15))**2) > Q(".14")
    # The difference is increasing for j >= 30.
    assert Q(".85")*87-28 >= Q("1.5")*30
    assert 4*Q(1, 15) < 1


def check_exception_bounds():
    cases = [(Q(3, 2), Q(".923"), Q(".004"), Q(".846")),
             (Q(5, 3), Q(".9072"), Q(".0009"), Q(".8144"))]
    for start, theta, margin, exponent in cases:
        assert 2*theta-1 == exponent
        for k in (start, Q(2)):
            x = 3*(1-theta)/(3-k)
            assert 0 < x < 1
            upper = sum((-1)**(i+1)*x**i/i for i in range(1, 6))
            gap = k-theta-4*upper
            assert gap > margin
            print(f"G({theta}, {k}) > {float(gap):.10f} (rounded)")
    assert Q(3, 5)*Q(".8144") == Q(".48864")
    assert Q(".0009")-Q(".0008") > Q(".00005")
    for v, floor in [(Q(4, 3), Q(".287")), (Q(17, 12), Q(".348"))]:
        assert (log_bounds(v)[0]-Q(".0004")) / Q(".9996") > floor


def check_integrals():
    s = runpy.run_path(str(HERE / "semiprime_indices_20261219.py"))
    n, integral = s["n"], s["integral"]
    m0 = 1 + log_bounds(9)[0]
    assert m0 > Q("3.1972")
    for k, cap, target in [(Q(3, 2), Q("3.071656"), Q(".083")),
                           (Q(5, 3), Q("3.229630"), Q(".30"))]:
        a = 10*n*(3-k)/3
        b = a/2
        assert a.denominator == b.denominator == 1 and a <= 5*n
        cost = 2*integral(int(b), int(a))
        if a < 5*n:
            cost += integral(int(a), 5*n)
        assert cost < cap and m0 - 2 > target
        gap = (k-HALF)*Q("3.1972") - cap - target*k
        assert gap > 0
        if k == Q(5, 3):
            assert gap > Q(".00043")
        print(f"At K={k} the count coefficient exceeds {target}")
    # The branch called F uses 12/(6-K-3u) on the support of w.
    runpy.run_path(str(HERE / "original_kernel_20261219.py"), run_name="__main__")
    assert Q(".70704657") + Q("2.27")*Q(".1281034") < Q(".997842")
    assert 1-Q(".997842") == Q(".002158")


def check_fixed_level():
    """Rational margins in the shifted quadratic and the signed lower sieve."""
    lo, hi = log_bounds(2)
    assert log_bounds(1/Q(".568"))[1] < Q(".568")
    assert Q(".568") + Q(1, 10*factorial(9)) < Q(".57")
    # On U in [n,n+1), this bound decreases with integers n >= 24.
    assert Q(20*26**2, factorial(10)) < Q(".01")
    # gamma < H_1024 - log(1024)
    harmonic = sum(Q(1, j) for j in range(1, 1025))
    assert harmonic - 10*lo < log_bounds(Q("1.782"))[0]
    a = Q(".57")
    assert (a*(4*Q("1.782")-Q("6.5")+3*hi)+Q(".01"))/3 < Q(".519")

    def primitive(y):
        return Q(y**3, 3) - 2*y**2

    tail = primitive(2) - 2*primitive(4) + primitive(5)
    assert tail == Q(23, 3)
    cost = Q(5, 2) + a*tail
    assert a*cost/3 < Q("1.306")
    assert cost/(3*factorial(18)) < Q(".0001")
    loss = Q("3.826")
    assert 2 + Q(".519") + Q("1.306") + Q(".0001") < loss
    b = Q(17, 10)
    assert 4*b - loss - 4*hi > Q(1, 5)
    assert b/(1-b/12) < 2 and b/(1-b/60) < Q(7, 4)
    assert b/(1000-b) < Q(".00171")
    assert Q(1, 5)/(2*b) == Q(1, 17)
    assert 40*lo*log_bounds(Q(6, 5))[0] > Q("5.055")
    assert 60*Q(".568")*log_bounds(Q(6, 5))[1] < Q("6.214")
    assert Q(".055")/Q("6.214") > Q(".00885")
    print("Fixed-level losses and signed lower-sieve constant checked.")


def check_vaughan():
    """Compare the coefficient of each log(p) without floating point."""
    limit = 512
    divs = [[] for _ in range(limit+1)]
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            divs[n].append(d)
    primes = [n for n in range(2, limit+1) if len(divs[n]) == 2]
    mu = [1]*(limit+1)
    for p in primes:
        for n in range(p, limit+1, p):
            mu[n] = 0 if n % (p*p) == 0 else -mu[n]
    for n in range(1, limit+1):
        assert sum(mu[j] for j in divs[n]) == int(n == 1)
        for m in divs[n]:
            assert mu[m]*mu[n] == mu[n//m]*mu[n]**2
    for z, y in [(1, 1), (3, 7), (8, 5), (11, 11)]:
        short = [sum(mu[d] for d in ds if d <= z) for ds in divs]
        for n in range(2, limit+1):
            if mu[n]:
                assert short[n] == -mu[n]*sum(mu[d] for d in divs[n] if d*z < n)
            for p in (q for q in divs[n] if q in primes):
                powers = []
                power = p
                while n % power == 0:
                    powers.append(power)
                    power *= p
                # The log(p) coefficient in log(n/d) counts the powers dividing n/d.
                first = sum(mu[d]*sum((n//d) % e == 0 for e in powers)
                            for d in divs[n] if d <= z)
                second = sum(short[n//e] for e in powers if e <= y)
                third = int(n <= y and n in powers)
                fourth = -sum(short[n//e] for e in powers if e > y and n//e > z)
                assert first-second+third+fourth == int(n in powers)
    print("Cofactor signs and Vaughan identity checked through 512 at four cutoffs.")


def check_hall_cores():
    # The sufficient upper bound in the last section is a target.
    # Check only its numerical implication, not the bound itself.
    a, b = Q(1, 4), Q(2, 5)
    assert b*(1-a)/(a*(1-b)) == 2
    assert 2-Q("1.38")/log_bounds(2)[0] > Q("0.009")

    # The two linear sieve margins in Section 5.1, at the limiting level.
    # In the first, 3*b/(1/2-b) < 9 iff b < 3/8.
    a, endpoint = Q(1, 8), Q(3, 8)
    assert 3*endpoint == 9*(HALF-endpoint)
    assert 1+endpoint == Q(11, 8) < a+4*Q(1, 3)
    a, b = Q(49, 250), Q(2, 5)
    assert 1+a == Q(299, 250) < 3*b
    assert HALF/b-1 == Q(1, 4)
    assert ((HALF-a)/b)**4 * ((HALF-a)/(HALF-b)) == 4*Q(19, 25)**5 > 1

    # Each tuple is an edge. Labels in different coordinates are disjoint.
    cases = [((2, 3), False, False), ((2, 2, 2), False, True),
             ((2, 4), True, False), ((2, 2, 2), True, False)]
    for sizes, fixed_prime, delete_corner in cases:
        fixed = {(-1, 0)} if fixed_prime else set()
        edges = [fixed | set(enumerate(t)) for t in product(*(range(v) for v in sizes))]
        if delete_corner:
            edges.pop()
        assert len(set().union(*edges)) == len(edges)-1
        for count in range(1, len(edges)):
            for subset in combinations(edges, count):
                assert len(set().union(*subset)) >= count
    print("Both sieve margins and all four minimal Hall configurations checked.")


def check_reflected_example():
    def prime(n):
        return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))

    p, cutoff, height = 32359, 32363, 97080
    assert prime(p) and prime(cutoff) and height == 3*p+3
    assert not any(prime(n) for n in range(p+1, cutoff))
    left, right = (107, 109), (641, 643, 647)
    assert all(prime(n) for n in left+right)
    # eta=6/25, a=11/25, b=47/100, span exponent=37/50.
    assert all(r**25 > cutoff**11 and r**100 <= cutoff**47 for r in left)
    rows = [height-r*q for r, q in product(left, right)]
    assert rows == [28493, 28279, 27851, 27211, 26993, 26557]
    assert all(3 <= i <= cutoff and prime(i) for i in rows)
    assert (max(rows)-min(rows))**50 < cutoff**37
    assert prime(7) and height-7 == 97073 and prime(height-7)
    print("The short six-row core and Goldbach witness at N=97080 coexist.")


def check_small_ranks():
    # Reproduce the committed certificate source without overwriting it.
    with tempfile.TemporaryDirectory() as directory:
        name = "WilliamsonSmallRanksData.lean"
        regenerated = Path(directory) / name
        subprocess.run([sys.executable, "-B", str(HERE / "gen_small_rank_certificates.py"),
                        "74", str(regenerated)], check=True)
        assert regenerated.read_bytes() == (HERE.parent / "Goldbach" / name).read_bytes()
    print("Small rank certificates match the checked-in Lean source byte for byte.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Remove -O to enable exact assertions")
    check_fixed_level()
    check_vaughan()
    check_hall_cores()
    check_reflected_example()
    check_height()
    check_exception_bounds()
    check_integrals()
    check_small_ranks()
    print("All numerical checks passed.")

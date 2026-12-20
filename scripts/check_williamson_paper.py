"""Reproduce the numerical inequalities in the Williamson paper.

Run python3 -B scripts/check_williamson_paper.py from the project root.
Only the standard library is needed. All assertions use integers or fractions.
The decimal conversions are for display. This script does not test asymptotic
estimates or establish either wall at rank 74.
"""
from fractions import Fraction as Q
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
    check_height()
    check_exception_bounds()
    check_integrals()
    check_small_ranks()
    print("All numerical checks passed.")


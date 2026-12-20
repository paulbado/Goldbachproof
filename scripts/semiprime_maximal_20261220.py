"""Finite checks for the joint maximal estimate. Run from scripts, without -O."""
from bisect import bisect_right
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
with redirect_stdout(StringIO()):
    from triple_endpoint_20261220 import log_bounds, triple, row, show


def budget():
    assert row[-1] == min(row) == 69 and len(row) == 15
    y = F(1000, row[-1])
    lo, hi = log_bounds(y-1)
    assert F("2.602152") < lo <= hi < F("2.602153")
    print("H2", show(lo, False), show(hi, True))
    a, b = triple(y)
    assert 0 < a <= b < F("2.638667")
    print("H3", show(a, False), show(b, True))
    assert hi+b < F("5.240820")
    cases = [
        (".97303", "2.602153", ".07018006641", ".567636", ".432", "-.000364"),
        (".98661", "5.240820", ".07017457980", ".583932", ".416", "-.000068"),
    ]
    for case in cases:
        beta, ref, cost, exponent, theta, expected = map(F, case)
        assert F(29,30) < beta < 1
        assert (1-beta)*ref == cost < F(".0702") - F(".00001")
        assert F(3,5)*(2*beta-1) == exponent > F(1,2)
        assert exponent+theta-1 == expected < 0
        print("beta", beta, "cost", cost, "count exponent", exponent,
              "expected window exponent", expected)
    for beta, h, loss, exp in [
            (".9731", "2.602153", ".0699979157", ".9462"),
            (".98665", "5.240820", ".069964947", ".97330")]:
        assert (1-F(beta))*F(h) == F(loss) < F(".070")-F(".000001")
        assert 2*F(beta)-1 == F(exp)
    assert (2*F(".97303")-1, 2*F(".98661")-1) == (F(".94606"), F(".97322"))
    assert F(".54")*F("1.9") > 1
    assert F("1.92")-1 < 2*F(".97")-1
    assert F(".07023") - F(".0702") == F(".00003")
    assert F(1,3) + 2*F(1,40) - F(2,5) == -F(1,60)
    assert (F(5,3)-1)/F(5,3) == F(2,5)


def factors(n):
    d = 2
    out = []
    while d*d <= n:
        while n % d == 0:
            n //= d
            out.append(d)
        d += 1
    if n > 1:
        out.append(n)
    return out


def blocks(items, k):
    # Reconstruct a prefix as a disjoint union of canonical dyadic blocks.
    start = 0
    chosen = set()
    while k:
        w = 1 << (k.bit_length()-1)
        assert start % w == 0
        chosen.update(items[start:start+w])
        k -= w
        start += w
    assert len(chosen) == start
    return chosen


def check_rows(y):
    fs = {n: factors(n) for n in range(2,2*y+1)}
    primes = [n for n, v in fs.items() if len(v) == 1]
    tests = [F(y), F(7*y,5), F(2*y)]
    tests.extend(F(q*q) for q in primes if y < q*q < 2*y)
    for p in tests:
        seen = set()
        for j, b in enumerate(row, 15):
            eligible = {q for q in primes if p**j < q**30 <= p**(j+1)}
            assert not seen & eligible
            seen |= eligible
            selected = {}
            for orders in [(2,), (3,), (2,3)]:
                rows = [n for n,v in fs.items()
                        if len(v) in orders and v[0]**1000 > y**69]
                keys = {n:max(n**b, fs[n][0]**1000) for n in rows}
                off = sorted(rows, key=keys.get)
                active = blocks(rows, bisect_right(rows, p))
                inactive = blocks(off, bisect_right([keys[n] for n in off], p**b))
                assert inactive <= active
                selected[orders] = active - inactive
                assert selected[orders] == {
                    n for n,v in fs.items()
                    if n<=p and len(v) in orders and v[0]**1000>p**b}
            s, t, both = selected[(2,)], selected[(3,)], selected[(2,3)]
            assert not s & t and s | t == both
            assert all(q*q in s for q in primes if q*q<=p and q**1000>p**b)
            if p == 256 and b == 125:
                assert 4 not in s and 9 in s and 8 not in t and 27 in t
            # Section 6, enclosing rectangles for both composite layers.
            A = int(p)
            B = min(2*y,A+2)
            mod_lo = {q for q in primes if B**j < q**30 <= A**(j+1)}
            mod_hi = {q for q in primes if A**j < q**30 <= B**(j+1)}
            assert mod_lo <= eligible <= mod_hi
            n_lo = {n for n,v in fs.items() if n<=A and len(v) in (2,3)
                    and v[0]**1000>B**b}
            n_hi = {n for n,v in fs.items() if n<=B and len(v) in (2,3)
                    and v[0]**1000>A**b}
            assert n_lo <= both <= n_hi
            for q in sorted(eligible)[:2]:
                counts = Counter(n%q for n in both)
                for N in [2*y*y+2, 2*y*y+18]:
                    assert sum(1-q*int((N-n)%q==0) for n in both) == (
                        len(both)-q*counts[N%q])
        assert seen == {q for q in primes if p < q*q and q<=p}
    print("Y", y, "sizes", len(tests), "all row and modulus tests passed")


def log_accounting(p):
    # All equalities are coefficientwise in log(q), without floating point.
    primes = [k for k in range(2,p+1) if len(factors(k)) == 1]
    lower = next(n for n in range(2,p*p+1,2) if n**3 >= p**5)
    for N in sorted({lower, lower+2, p*p-2, p*p}):
        assert N%2 == 0 and p**5 <= N**3 <= p**6
        total, extra, large = Counter(), Counter(), Counter()
        for ell in primes:
            fs = factors(N-ell)
            assert prod(fs) == N-ell
            total.update(fs)
            extra.update({q:a-1 for q,a in Counter(fs).items() if a>1})
            witnesses = [q for q in fs if q > p]
            assert len(witnesses)<=1
            large.update(witnesses)
        small = Counter({q:sum(ell%q==N%q for ell in primes)
                         for q in primes if q<=isqrt(p)})
        prediction, deficit = {}, {}
        for q in primes:
            if q>isqrt(p):
                prediction[q] = F(len(primes), q)
                deficit[q] = sum(F(1,q)-int((N-ell)%q==0) for ell in primes)
        for q in set(primes) | set(total):
            assert large[q] == (total[q] - extra[q] - small[q]
                                - prediction.get(q,0) + deficit.get(q,0))
    print("P", p, "logarithmic identity passed at both ends of the band")


if __name__ == "__main__":
    budget()
    for y in (128, 512):
        check_rows(y)
    for p in (32, 128, 500):
        log_accounting(p)

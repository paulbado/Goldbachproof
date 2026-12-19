"""Rational constants and finite tests of the positive-prime argument."""
from fractions import Fraction as F
from itertools import product
from math import prod


def upper_log(x):
    assert x >= 1
    t = (x-1)/(x+1)
    n = 18
    return (2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
            + 2*t**(2*n+1)/((2*n+1)*(1-t*t)))


def constants():
    e = F(1,3)
    sigma = e*e/25000
    # The deletion cost increases with epsilon.
    top = 8*sigma/((1-sigma)*e*(e-sigma))
    a = F(".99967")
    assert top < F(".000321") < 1-a
    assert a-F(1,2)/(F(5,3)-1) > F(".249")
    assert 3*F(1,5)+2*F(1,10) < 1
    for x,b,lamb in [
        (F(".5002"), F(".5001"), F("2.33")),
        (F(".502"), F(".501"), F("2.32")),
        (F(".508"), F(".507"), F("2.30")),
        (F(".569"), F(".568"), F("2")),
        (F(".667"), F(2,3), F("1.04")),
        (F(".500075"), F(".50005"), F("2.88")),
    ]:
        assert F(1,2) < b < x-F(".00001")
        assert F(".001")-F(".0001")*lamb > F(".0007")
        u = lamb+F(".001")
        if lamb == F("2.88"):
            c = 2-u*upper_log(1/x)
            assert c > 0
            margin = F(".249")*c-2*upper_log(x/(1-x))
        else:
            margin = a*F(5,3)-F(1,2)-2*upper_log(F(1,2)/(1-x))-u*(1-x)
        assert margin > F(".0002") > F(3,30000)
        print("threshold",lamb,"certified margin above",margin*10**7//1,"times 1e-7")
    assert F(2)*5/4 < 3 and F(".0007")*F(".249")/3 > F(1,20000)


def tree_check():
    # Exhaust all binary leaf subsets in a depth-two tree. The test uses
    # both a location prefix and a residue suffix to form the intermediate cells.
    B = 4
    paths = [[(j >> (2-h), a % (2**h)) for h in range(3)]
             for j in range(B) for a in range(B)]
    assert len(set(path[2] for path in paths)) == B*B
    ntests = 0
    for bits in product((0,1), repeat=B*B):
        if sum(bits) <= 10:
            continue
        counts = {}
        for bit,path in zip(bits,paths):
            for h,key in enumerate(path):
                counts[h,key] = counts.get((h,key),0)+bit
        first = set()
        good = []
        for bit,path in zip(bits,paths):
            for h,key in enumerate(path):
                if counts[h,key]*4**h <= 9:
                    first.add((h,key))
                    break
            else:
                good.append(bit)
        assert sum(4**(2-h) for h,_ in first) <= B*B
        # Actual masses are allowed to vary arbitrarily among leaves.
        # Verify the tree identity again with nonconstant positive weights.
        weights = {}
        for j,path in enumerate(paths):
            for h,key in enumerate(path):
                weights[h,key] = weights.get((h,key),0) + (j%3+1)*10000 + 2
        total = weights[0,paths[0][0]]
        stopped = set()
        survivors = 0
        for bit,path in zip(bits,paths):
            for h,key in enumerate(path):
                if counts[h,key]*total <= 9*weights[h,key]:
                    stopped.add((h,key))
                    break
            else:
                survivors += bit
        assert sum(weights[node] for node in stopped) <= total
        assert sum(counts[node] for node in stopped) <= 9
        assert survivors >= sum(bits)-9
        assert sum(counts[node] for node in first) <= 9
        assert sum(good) >= sum(bits)-9
        ntests += 1
    print("tree tests passed",ntests)


def list_check():
    # Ordered lists of leaves in distinct interval rows and residue columns.
    # After j selections at most 2*j*B leaves are forbidden.
    for B in range(8,21):
        m = 3
        exact = prod((B-j)**2 for j in range(m))
        assert exact >= prod(B**2-2*j*B for j in range(m)) >= (B**2//2)**m
    print("ordered list checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    constants()
    tree_check()
    list_check()

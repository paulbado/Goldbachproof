"""Rational margins and finite examples for the many balanced groups note.

This checks constants and the combinatorial reduction. The cited sunflower
bound and analytic number theory estimates are external inputs.
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, prod


def upper_log_1_plus(y):
    assert 0 <= y < 1
    return sum((-1)**(j+1)*y**j/j for j in range(1,42))


def check_constants():
    e = F(1,3)
    beta = e**2/100000
    lam = 4*beta
    # After substituting lambda=4 epsilon^2/100000, both denominator
    # factors 1-lambda and 1-lambda/epsilon decrease with epsilon.
    loss = 8*lam/((1-lam)*e*(e-lam))
    assert loss < F(".000321") < F(".00033")
    assert lam < F(".24")*e and 4*F(".32")**2/100000 < F(".0784")
    assert 1-e/2+lam < 1 and 1-lam+3*beta < 1
    a = F(".99967")
    assert F(".0022")*F(5,3) - (1-a)/(2*a) > F(".0035")
    print("coverage and common signed score margins passed")
    cases = [(".50","2.33",".0004"), (".51","2.27",".006"),
             (".56","2",".011"), (".63","1.50",".0025"),
             (".65","1.25",".004"), (".67","1.005",".0008")]
    for line in cases:
        x,c,b = map(F,line)
        cost = 2*upper_log_1_plus(F(1,2)/(1-x)-1)
        bound = a*F(5,3)-F(1,2)-cost-c*(1-x)
        assert bound > 2*b*x/(1-x)
        print("x =", x, "c =", c, "prime count coefficient exceeds", b)


def check_pair_constants():
    # Same midpoint quadrature, logarithm bounds and derivative bound as
    # original_kernel_20261219, now at K=1.72 for the uncorrected integral.
    from original_kernel_20261219 import A, D, ONE, HALF, g, integral
    t = F("1.72")
    v = lambda s: (1-A*(t-s))*g(s)
    assert ONE < t-D < HALF < t < 2
    upper = integral([(ONE,t-D,lambda s:g(s)/3),
                      (t-D,HALF,v),(HALF,t,v)],20)[1]
    assert upper < F(".128304")
    a = F(".99967")
    assert A*(t-1)<1 and a*A*(t-1)-A/2 > F("2.27")*F(".128304")+F(".001")
    t = F("1.715")
    assert ONE < t-D < HALF < t < 2
    upper = integral([(ONE,t-D,lambda s:g(s)/3),
                      (t-D,HALF,v),(HALF,t,v)],20)[1]
    assert upper < F(".128532")
    width = F(".009")
    assert 1+1/A-F("1.72") > width
    slope = 8/(F(".991")*F(".28")*F(".271"))
    saving = A*sum((a-slope*j*width/256)*width/256 for j in range(1,257))
    assert saving == A*(a*width-slope*width**2*F(257,512))
    assert saving>F(".0062")
    assert a*A*(t-1)-A/2+F(".0062")>F("2.27")*F(".128532")+F(".001")
    assert a-F(".998592")>F(".001")
    assert (a*F(5,3)-F(1,2))**2*2 > F("2.71")
    print("cross-group and original pair bounds passed")


def prime(n):
    return n >= 2 and all(n%d for d in range(2,isqrt(n)+1))


def subsets(items):
    return [frozenset(t) for j in range(len(items)+1)
            for t in combinations(items,j)]


def finite_vectors():
    checked = sunflowers = 0
    rows = range(6)
    all_sets = subsets(rows)
    for colors in product(range(2),repeat=len(rows)):
        def vector(s):
            return len(s), sum(colors[i] for i in s), sum(i%2 for i in s)

        fibers = {}
        for s in all_sets:
            fibers.setdefault(vector(s),[]).append(s)
        for fiber in fibers.values():
            for s,t,u in combinations(fiber,3):
                checked += 1
                if s&t != s&u or s&t != t&u:
                    continue
                core = s&t
                petals = [x-core for x in (s,t,u)]
                assert all(petals)
                assert all(not a&b for a,b in combinations(petals,2))
                assert len({vector(x) for x in petals}) == 1
                sunflowers += 1
    assert sunflowers
    print("equal-vector triples tested", checked, "sunflowers extracted", sunflowers)


def arithmetic_example():
    # This finite example illustrates equal counts. It is outside the band.
    N = 334
    groups = [{269,103},{257,139},{229,191}]
    V = set.union(*groups)
    assert len(V) == 6 and all(prime(i) and gcd(i,N)==1 for i in V)
    for group in groups:
        assert prod(N-i for i in group) == 3*5*7*11*13
    for d in range(1,14):
        m = lambda g: sum((N-i)%d==0 for i in g)
        assert all(3*m(g)==m(V) for g in groups)
        if gcd(d,N) != 1:
            continue
        phi = sum(gcd(d,i)==1 for i in range(d+1)) if d>1 else 1
        e = lambda g: m(g)-F(len(g),phi)
        assert all(3*e(g)==e(V) for g in groups)
    print("three disjoint prime-index groups with matching counts passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions")
    check_constants()
    check_pair_constants()
    finite_vectors()
    arithmetic_example()

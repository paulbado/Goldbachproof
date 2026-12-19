"""Rational lower sums for the shifted cofactor sieve and exact finite checks."""
from fractions import Fraction as F
from itertools import product

A = F(".26")
G = 1-A
E = F(1,3)


def log_bounds(x):
    """Rational enclosure for log(G/(G-x)), from atanh."""
    y = x/(2*G-x)
    y2 = y*y
    term, total = 2*y, F(0)
    for j in range(1,18,2):
        total += term/j
        term *= y2
    return total, total + term/(19*(1-y2))


def check_constants(mesh=4096):
    # Positive term A_E(x)/(G-x) increases by inspection of its integrand.
    # With w=x-v, the derivative of (1-E*w)/(G-w)^2 has positive sign.
    assert 2-E*(G+A) > 0
    # Both subtracted terms are increasing, so we use right endpoints.
    h, scale = A/mesh, 10**14
    total, prev = 0,F(0)
    for j in range(1,mesh+1):
        x = j*h
        lo,hi = log_bounds(x)
        upper = 4*(hi-x/G)
        lower = 4*(lo-x/G)-4*E*((2*G-x)*hi-2*x)
        neg = upper**2/(2*(1-E*x))+2*x**4/(3*G*(G-x)**3)
        total += (scale*(prev-neg/(G-x)))//1
        prev = lower/(G-x)
    gain = 2*h*total/scale
    _,log_upper = log_bounds(A)
    assert 2*G*log_upper < 1+A
    base = 1-E*(1+A)-2*(1-E*G)*log_upper
    assert base+gain > F(".0062")
    assert (2*A/G)**2 < 1-E*A
    assert F(2,3)-2*A/3 > F(".49")
    assert 2*A < G
    assert F(".68")-F(".32")*A == F(".5968")
    print("Rational lower bounds on gain and remaining numerator", gain,
          ((base+gain)*scale)//1, "/",scale)


def check_discounts():
    # Each entry has upper score h and lost contribution r (0 <= r <= h).
    vals = [(F(h,4),F(r,4)) for h in range(5) for r in range(h+1)]
    trials = 0
    for n in range(5):
        for terms in product(vals, repeat=n):
            direct = min(F(1),sum(h-r for h,r in terms))
            lower = sum(h-r for h,r in terms)-sum(
                h*g for i,(h,_) in enumerate(terms) for g,_ in terms[i+1:])
            assert direct >= lower
            trials += 1
    print("Finite discount tests passed",trials)


def check_shifted_squares():
    from math import gcd
    # Finite divisor identity for the quotient q*ell at k/ell.
    for q in (103,109,127):
        for ell in (3,5,7,11,13):
            for k in range(ell,300,ell):
                z = 41
                r = k//ell
                n = k*q
                assert gcd(q,ell)==1 and ell<z<q
                assert [d for d in range(1,z+1) if n%(d*k)==0]==[1]
                assert [d for d in range(1,z+1) if n%(d*r)==0]==[1,ell]
    print("Exact shifted square supports passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions")
    check_constants()
    check_discounts()
    check_shifted_squares()

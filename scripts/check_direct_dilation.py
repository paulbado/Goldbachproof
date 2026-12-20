"""Exact rational arithmetic for the direct pointwise estimates and examples."""
from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def exp_bounds(x):
    # All calls have 0<=x<44 and N=180. Bound by a geometric tail.
    assert F(0) <= x < 44
    total = term = F(1)
    for j in range(1, 181):
        term = term*x/j
        total += term
    ratio = x/181
    return total, total+term*ratio/(1-ratio)


def dilation():
    assert exp_bounds(F("1.94"))[1] < 7
    assert exp_bounds(F(".7"))[0] > 2
    assert F(7)/F("1.94")**12 < F(".015")
    assert exp_bounds(F(40))[1]/40**12 < F(".015")
    for p, l, h in [(3*10**18, F("42.54"), F(".086")),
                    (5*10**18, F("43.05"), F(".124"))]:
        assert exp_bounds(l)[1] < p
        assert F(p)/l**12 < h
    # Sum over k>=1 of (log(2k)/k)^2 by isolating 1,2 then integration.
    assert 2*F(".7")**2 + (F("1.4")**2+2*F("1.4")+2)/2 < 5
    assert F("1.06")**2 > F(10,9)
    for C,H,L,cap1,cap2 in [
        ("1.26",".015","1.9",".097",".153"),
        ("1.04",".086","40",".391",".624"),
        ("1.04",".124","40",".576",".926")
    ]:
        c,h,l = map(F, (C,H,L))
        a = F(3,2)+F("1.06")/l
        unscaled = c*c*(4*h+h*h*a*a)
        normalized = c*c*(F(25,4)*h+F(9,4)*h*h*a*a)
        assert unscaled < F(cap1) and normalized < F(cap2)
        print("H below",H,"upper expressions",float(unscaled),float(normalized))


def finite():
    root = 2000000011
    first = root**2+1
    last = first+2*(2**25-1)
    pmax = 145*10**9
    assert first == 4000000044000000122 and last == 4000000044067108984
    assert last**3 < pmax**5 and last < (root+1)**2
    assert F(first-201326595,307) > exp_bounds(F(37))[1] > pmax
    mass = F(1786578*37,pmax)
    assert mass > F(".0004558854") > F(".0004") > F(".00023")
    print("Uniform mass exceeds",mass)


def prime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))


def cofactor_example():
    p, P, b, j, s = 1000033,1000037,10039,999233,999221
    n = b*p+j
    assert n==10040330520 and n%2==0 and 3<=s<j<=p<P
    assert all(map(prime,[p,P,j,s]))
    assert not any(map(prime,range(p+1,P)))
    assert P**5 <= n**3 and n**1000 <= P**1667
    assert (b+2)*j <= n-3 and (b+8)*s <= n-3 < (b+10)*s
    ms = [b+2*h for h in range(1,5)]
    gs = [gcd(n,m) for m in ms]
    assert gs == [3,11,5,3] and all(map(prime,gs))
    assert [(n-g)%m for g,m in zip(gs,ms)] == [3264,1947,1440,1725]
    assert 0<n-b*P==7**2*23**2*37<P
    for i, a, r in [(3,21,478110977),(13,23,436536109)]:
        assert prime(i) and i<=s and prime(r) and r>P and n-i==a*r
    print("Four cofactors excluded at", n)


if __name__=="__main__":
    dilation()
    finite()
    cofactor_example()

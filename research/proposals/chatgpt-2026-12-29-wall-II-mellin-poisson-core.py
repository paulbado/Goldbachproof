"""Finite checks for the Mellin–Poisson core note. Not an asymptotic proof."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import gcd, log, ceil, pi, sqrt, exp
import cmath
import random


def check_ratio_groups():
    rng = random.Random(29122026)
    trials = 0
    max_energy_ratio = 0.0
    for _ in range(160):
        b, n = rng.randint(1, 50), rng.randint(0, 100)
        B, H = rng.randint(1, 45), rng.randint(1, 40)
        g = gcd(n, b)
        groups = defaultdict(Counter)
        all_ratios = Counter()
        for y in range(B, 2*B+1):
            if gcd(y, b) != 1:
                continue
            for h in range(H, 2*H+1):
                l = n*h*pow(y, -1, b) % b
                ratio = F(y, h)
                groups[l][ratio] += 1
                all_ratios[ratio] += 1
        energy = sum(v*v for g0 in groups.values() for v in g0.values())
        total_energy = sum(v*v for v in all_ratios.values())
        assert energy <= total_energy
        # Explicit energy bound from counting primitive max(a,d)=k:
        # y,h <= 2B,2H, at most 2k pairs, at most 4BH/k^2 multiples.
        ub = 8*B*H*(1+log(2*min(B,H)))
        assert total_energy <= ub
        max_energy_ratio = max(max_energy_ratio,total_energy/ub)
        for group in groups.values():
            ratios = sorted(group)
            for a, d in zip(ratios, ratios[1:]):
                # Reduced denominators need not be the original h.
                # Instead check spacing of the actual rational values.
                assert d-a >= F(b//g, 4*H*H)
                assert log(float(d/a)) >= (b//g)/(4*B*H) - 1e-12
                trials += 1
    return trials, max_energy_ratio


def check_crt():
    rng = random.Random(47381)
    cases = 0
    for _ in range(1600):
        b, c = rng.randint(1,60), rng.randint(1,60)
        if gcd(b,c) != 1:
            continue
        n = rng.randint(0,10000)
        x,y = rng.randint(1,1000),rng.randint(1,1000)
        if gcd(x*y,b) != 1:
            continue
        n0 = n*pow(c,-1,b) % b
        k = n0*pow(x,-1,b)*pow(y,-1,b) % b
        gamma = c*k
        assert gamma % c == 0
        assert (gamma*x*y-n) % b == 0
        for h in [-33,-1,0,1,39]:
            assert F(h*gamma,b*c)-F(h*n0*pow(x,-1,b)*pow(y,-1,b),b) == int(F(h*gamma,b*c)-F(h*n0*pow(x,-1,b)*pow(y,-1,b),b))
        cases += 1
    return cases


def check_levels():
    rows = [
        ("1.68",".155",".104",".107",740),
        ("1.75",".120",".080",".085",1250),
        ("1.79",".100",".067",".070",1783),
        ("1.90",".045",".030",".035",8889),
        ("1.98",".009",".006",".007",222223),
    ]
    for k,l0,l,w,expected in rows:
        k,l0,l,w=map(F,(k,l0,l,w))
        margins=(1-k/2-l0,1-k/2-3*l/2,w-l,1-k/2-w/2-l)
        assert all(m>0 for m in margins)
        assert max(l,l0)<F(1,6)
        cap=ceil(max(2/l0,8/(l*l)))
        assert cap==expected
        print("K max",float(k),"margins",tuple(map(float,margins)),"cap",cap)
    for i in range(1,334):
        E=F(i,1000)
        if E>F(1,3):
            continue
        l0,l,w=E/3,E/4,E/3
        assert max(l,l0)<F(1,6)
        assert (E/2-l0,E/2-3*l/2,w-l,E/2-w/2-l)==(E/6,E/8,E/12,E/12)
        assert max(2/l0,8/l**2)==128/E**2


def check_stationary():
    # Simpson quadrature of the fixed stationary phase log(s)-s.
    # Use a smooth compactly supported bump W(s) with W(1)=1.
    # Normalized integral tends to 1; the leading approximation error
    # is not claimed to be uniform in all data from these tests.
    def W(s):
        a=2*(s-1)
        return exp(1-1/(1-a*a)) if abs(a)<1 else 0.
    vals=[]
    for t in [50,100,200,400,800]:
        steps=20000
        dx=1/steps
        integral=0j
        for i in range(1,steps):
            s=.5+i*dx
            integral+=(4 if i%2 else 2)*W(s)*cmath.exp(1j*t*(log(s)-s))
        integral*=dx/3
        lead=sqrt(2*pi/t)*cmath.exp(-1j*t-1j*pi/4)
        err=abs(integral/lead-1)
        vals.append(err)
        print("t",t,"relative leading phase error",round(err,8))
    assert vals[-1]<.02 and vals[-1]<vals[0]
    return vals


if __name__=="__main__":
    print("ratio adjacent comparisons, max energy/bound:",check_ratio_groups())
    print("exact CRT phase cases:",check_crt())
    check_levels()
    check_stationary()

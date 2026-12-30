"""Exact envelope checks + diagnostic seeded stick-breaking simulation."""
from fractions import Fraction as F
from math import log
import random

assert 1/(2-F(42,25)) == F(25,8)
assert F(25,8)<4 and F(25,8)<F(36,7)
assert F(42,25)/(2-F(42,25)) == F(21,4)<F(10000,799)
assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6 > 2
assert F(25,8)*F(7,10)==F(35,16)<4

# Exact rational grid: high marginals and pair relative bound
for K in [F(5,3),F(167,100),F(42,25)]:
    a,d=K-1,2-K
    for i in range(501,1000):
        t=F(i,1000)
        weighted=1 if t<a else 1/d
        assert weighted<=F(25,8)<2/(1-t)
        assert weighted<12/(5-K-2*t)
        for j in range(501,min(i, int((K-t)*1000)+1),13):
            u=F(j,1000)
            if u+t>=K: continue
            rel=( (u if u>=a else 0)+(t if t>=a else 0) )/d
            assert rel<=F(21,4)
    print("exact grid:", K, "PASS")

# Diagnostic: fixed seeds; finite tail is below 2**(-40) in expectation
for K in [5/3,1.68]:
    rng=random.Random(6062026)
    M=50000
    low=product=pair=conditional=0.
    for _ in range(M):
        T=K-1+(2-K)*rng.random()
        c=K-T
        parts=[T]
        b=c
        for j in range(40):
            x=b*rng.random()
            parts.append(x);b-=x
        assert abs(sum(parts)+b-K)<1e-12
        lo=[x for x in parts if x<=.5]
        hi=[x for x in parts if x>.5]
        assert 1<=len(hi)<=2
        low+=sum(lo)
        # test factorial second moment on x_i in [.1,.2]
        n=sum(.1<x<.2 for x in parts)
        product+=n*(n-1)
        if len(hi)==2:
            pair+=1
            w=K-sum(hi)
            # conditional PD(w) gives mean log of parts below w/2 = w/2
            conditional+=sum(x for x in lo if x<=w/2)/w
    d=2-K
    # Exact pair probability E log(C/.5) = average over C uniform [K-1,1]
    def integral(c): return c*log(2*c)-c
    expected_pair=(integral(1)-integral(K-1))/d
    print(f"K={K:.6f} low={low/M:.6f} (target .5), "
          f"second factorial={product/M:.6f} (target {log(2)**2:.6f}), "
          f"pair={pair/M:.6f} (target {expected_pair:.6f}), "
          f"conditional half-log={conditional/pair:.6f} (target .5)")
    assert abs(low/M-.5)<.005
    assert abs(product/M-log(2)**2)<.02
    assert abs(pair/M-expected_pair)<.01
    assert abs(conditional/pair-.5)<.01

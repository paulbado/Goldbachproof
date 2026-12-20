"""Rational strip charges and a test of the primitive decomposition. Python 3.9+."""
from fractions import Fraction as F
from math import gcd
import two_marks_20261220 as initial
import bridge_two_marks_20261220 as bridge

if not __debug__:
    raise RuntimeError("Enable assertions")


def strip(module, h):
    W, C, S = module.wb, module.cpair, module.SCALE
    assert 0 < h < 1 and min(W[26][:2]) >= 0
    assert min(min(W[i][2:]) for i in range(16,27)) >= 0
    assert all(20 <= i+j <= 26 and c >= 0 for (i,j), c in C.items())
    a, b = W[26][:2]
    single = 20*(b*h+(a-b)*h*h/2)/(27-h)
    mixed = h*sum(F(W[i][2]+W[i][3], 2*i) for i in range(17,27))
    mixed += h*h*max(W[16][2:])/(17-h)
    pairs = sum(c*(h if i+j == 26 else h*h/2)/(1+(i==j))/(i*j)
                for (i,j),c in C.items() if i+j >= 25)
    return tuple(x/S for x in (single, mixed, pairs))


def verify(module, h):
    count, score = module.cover()
    cost = sum(module.projected_cost().values())
    charges = strip(module, h)
    residual = score-cost-sum(charges)
    b = F(9,10)-h/30
    print("vertices", count, "cutoff", b, "exponent", 2*b-1)
    print("strip charges", *(f"{float(x):.12f}" for x in charges))
    print("remaining margin", f"{float(residual):.12f}")
    return residual


def primitive():
    # For squarefree k, the Ramanujan sum at t is the product
    # of p-1 if p | t and -1 otherwise, over p | k.
    primes = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61]
    for p in primes[:6]:
        for r in primes[:6]:
            if p >= r:
                continue
            for n in range(1000,1031):
                d = p*r
                def c(q,x):
                    return q-1 if x % q == 0 else -1
                fp = sum(c(p,n-a) for a in primes)
                fr = sum(c(r,n-a) for a in primes)
                fd = sum(c(p,n-a)*c(r,n-a) for a in primes)
                left = d*sum((n-a) % d == 0 for a in primes)-len(primes)
                assert left == fp+fr+fd
                if gcd(d,n) == 1:
                    assert all(gcd(q,n) == 1 for q in (p,r))
    print("primitive expansions passed")


if __name__ == '__main__':
    initial.check_neighborhood()
    assert verify(initial,F(1,20)) > F(33,10**6)
    assert F(33,10**6)-F(45,100)*30*F(1,500000) >= F(6,10**6)
    assert verify(bridge,F(3,1000)) > F(6,1000)
    # 2 log(1.001) - .0001 < .0019
    for K in [F(67,40), F(2)]:
        assert bridge.high_band(K)+F(19,10000) < -F(50,10**6)
    b = F(539,600)
    assert 2*b-1 == F(239,300)
    assert b-1+F(1,10) < 0 and 2*b-2+F(1,5) < 0
    primitive()

"""Small exact CRT and Newton checks, plus a floating-point folded Fejer test.

Uses integer weights in place of log(q)/P. Python 3.9+, standard library.
The finite identities do not verify the proposed asymptotic bound.
"""
from cmath import exp
from fractions import Fraction as F
from itertools import combinations
from math import ceil, gcd, isqrt, lcm, pi, prod, sin
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def e(t):
    return exp(2j*pi*t)

def folded(D, H, T, n):
    # Fold w((2n-T)/H) over n modulo D via the triangular transform.
    x = F(2*D, H)
    j = int(x)
    t = F(2*n-T, 2*D) % 1
    def kernel(r):
        return r*r if not t else (sin(pi*r*float(t))/sin(pi*float(t)))**2
    return ((j+1-x)*kernel(j) + (x-j)*kernel(j+1)) / float(x)**2

def main():
    assert F(197,1000) < F(16,81) == F(2,3)**4
    assert F(128,81)/F(355,113)**2 > F(16,100)
    # Error powers for H=P^2/L^24, Q in (sqrt(P)L^10,P/L^14].
    assert max(-24,-28)+2 == -22
    assert -20-24+3 <= -22
    assert 6-24+2 == -16
    assert F(5,3)+F(3,10)-2 == -F(1,30)
    I = [i for i in range(3,142,2) if all(i%p for p in range(2,isqrt(i)+1))]
    Q = [5,7,11,13,17]
    m = len(I)
    scale = lcm(*(q-1 for q in Q))
    weight = {q:q.bit_length() for q in Q}
    f = {}
    B = {}
    for q in Q:
        counts = Counter(i%q for i in I)
        f[q] = [0]+[weight[q]*(scale*counts[a]-(m-1)*(scale//(q-1)))
                       for a in range(1,q)]
        assert counts[0] == 1 and sum(f[q]) == 0
        B[q] = {}
        for h in range(1,q):
            v = sum(e(-(h*i%q)/q) for i in I)-1+(m-1)/(q-1)
            B[q][h] = weight[q]*v
            direct = sum(f[q][a]*e(-h*a/q) for a in range(q))/scale
            assert abs(direct-B[q][h]) < 1e-9

    for n in range(prod(Q)):
        values = [f[q][2*n%q] for q in Q]
        a,b,c,d = (sum(x**j for x in values) for j in range(1,5))
        assert 24*sum(prod(v) for v in combinations(values,4)) == (
            a**4-6*a*a*b+3*b*b+8*a*c-6*d)

    for qs in combinations(Q,4):
        D = prod(qs)
        for k in range(1,D):
            if gcd(k,D)>1:
                continue
            h = [k*pow(2*(D//q),-1,q)%q for q in qs]
            assert min(h)>0
            assert sum(2*a*(D//q) for a,q in zip(h,qs))%D == k

        for H,T in ((247,0),(500,71)):
            direct = sum(folded(D,H,T,n)*prod(f[q][2*n%q] for q in qs)
                         for n in range(D))/scale**4
            spectral = 0j
            for k in range(1,ceil(2*D/H)):
                if gcd(k,D)>1:
                    continue
                factors = prod(B[q][k*pow(2*(D//q),-1,q)%q] for q in qs)
                spectral += (1-H*k/(2*D))*e(k*T/(2*D))*factors
            spectral = spectral.real*H/D
            assert abs(direct-spectral) < 1e-7*(1+abs(direct))
    print("Passed CRT, centering, Newton, folded Fejer and margin checks")

if __name__ == "__main__":
    main()

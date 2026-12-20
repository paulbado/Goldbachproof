"""Checks for the smoothing and spectral deletions, Python 3.9 or newer.

The crossing and dyad bounds are asymptotic. This script only checks finite
identities, rational margins and the integer outputs of check_crt_prefix.cpp.
"""
from fractions import Fraction as F
from math import isqrt, gcd, pi, sin
from cmath import exp

if not __debug__:
    raise RuntimeError("Enable assertions")


def primes(limit):
    return [i for i in range(3, limit+1, 2)
            if all(i % d for d in range(2, isqrt(i)+1))]


def phase(z):
    return exp(2j*pi*float(z % 1))


def bounds():
    assert 1-F(539,600) == F(61,600)
    assert 1-F(996,1000)-F(1,1000) == F(3,1000)
    assert F(74076, 10**9) < F(11,25) < F(4,9)
    for p,first,quantity in [(4001,1008358,7499822),
                             (5003,1463472,11783269),
                             (10007,4647006,47746522)]:
        assert (first-2)**3 < p**5 <= first**3
        assert quantity == (p*p-first)//2+1
    for p,top,endpoint in [(5003,550941970564205,8517793012324),
                           (10007,906643593439771,9211040127992)]:
        assert F(top,p*10**12) < F(10**12,endpoint)
    # Tail of the inverse hyperbolic tangent and the recurrence error.
    assert 17*2*(F(9,8)+1) + F(2*10**12*9, 35*8*3**35) < 74
    print("rank totals, interval margins and exponents passed")


def fourier():
    # Use integer weights q instead of log q, and normalizing factor 1.
    I = primes(67)
    qs = [11,13,17,19]
    N = 1214
    H = 4
    alpha = [(q,F(h,q)) for q in qs for h in range(1,q)]
    coeff = {a: sum(phase(-a*i) for i in I) for q,a in alpha}
    def direct(n):
        return sum(q*sum((n-i)%q == 0 for i in I)-len(I) for q in qs)
    for n in range(N-10,N+11):
        value = sum(coeff[a]*phase(a*n) for _,a in alpha)
        assert abs(value-direct(n)) < 1e-9
    norm = lambda a: min(a%1,1-a%1)
    majorant = 0j
    same = 0j
    for q,a in alpha:
        for r,b in alpha:
            s = a+b
            if q != r:
                assert gcd(int(s*(q*r)),q*r) == 1
            z = H*max(0,1-H*norm(s))*coeff[a]*coeff[b]*phase(N*s)
            majorant += z
            if q == r:
                same += z
    assert abs(majorant.imag) < 1e-7 and abs(same.imag) < 1e-7
    assert same.real > 0
    assert abs(same.imag) < 1e-8
    # Finite partial sum of the nonnegative shifted square.
    def diagonal(n):
        return sum((q*sum((n-i)%q == 0 for i in I)-len(I))**2 for q in qs)
    part_diag = diagonal(N)
    partial = direct(N)**2
    for j in range(1,5001):
        w = (sin(pi*j/H)/(pi*j/H))**2
        part_diag += w*(diagonal(N+j)+diagonal(N-j))
        partial += w*(direct(N+j)**2+direct(N-j)**2)
    cap = sum(q*len(I) for q in qs)
    assert -1e-6 <= same.real-part_diag <= 2*H**2*cap**2/(pi**2*5000)
    assert direct(N)**2 <= partial <= majorant.real+1e-6
    assert majorant.real-partial <= 2*H**2*cap**2/(pi**2*5000)
    print("Fourier and triangular majorant checks passed")


def graph():
    primeset = primes(61)
    for Q,R in [(8,16),(8,32),(16,16),(16,32)]:
        for M in (1, 2*67*73):
            for d in (1,2,3,4):
                for sign in (-1,1):
                    for B in (1,4):
                        # Verify the per-vertex degree bound on both sides.
                        for U,V in ((Q,R),(R,Q)):
                            im = sorted(F((d*M*h)%q,q) for q in primeset
                                        if U<q<=2*U for h in range(1,q))
                            jm = sorted(F((d*M*h)%q,q) for q in primeset
                                        if V<q<=2*V for h in range(1,q))
                            assert len(jm) == len(set(jm))
                            assert all(y-x >= F(1,4*V*V) for x,y in zip(jm,jm[1:]))
                            from bisect import bisect_right, bisect_left
                            ext = [x+j for j in (-1,0,1) for x in jm]
                            radius = F(B,U*V)
                            for x in im:
                                a = (-sign*x)%1
                                count = bisect_right(ext,a+radius)-bisect_left(ext,a-radius)
                                assert count <= 1+F(8*B*V,U)
    print("two orientations of the spacing bound passed")


if __name__ == '__main__':
    bounds()
    fourier()
    graph()

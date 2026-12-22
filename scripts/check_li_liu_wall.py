"""Verify the trial profile, norm bracket, and small reflected sums.

Run with Python 3.10+ (standard library). Finite checks are diagnostics.
There is no computation of zeros, GRH, or the Li--Liu operator here.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd, isclose, isqrt, log, sqrt


def inner(f, g):
    """Integral of two sums of monomials on (0,1)."""
    return sum(a*b/(i+j+1) for i, a in f.items() for j, b in g.items())


def constants():
    f = {Q(1,2): 31, Q(1): -36, Q(5,2): 9, Q(3): -4}
    h = {i: (Q(1,2)-i)*a for i, a in f.items()}
    g = {Q(1): sum(a/(i+1) for i, a in f.items())}
    g.update({i+2: -a/((i+1)*(i+2)) for i, a in f.items()})
    gp = {i-1: i*a for i, a in g.items()}
    assert sum(f.values()) == sum(gp.values()) == 0
    assert sum(g.values()) == Q(8,5)
    a, b = inner(h,h), inner(f,g)
    assert (a,b) == (Q(4450,91), Q(617333,139230))
    assert inner(gp,gp) == b
    poly = {Q(1): Q(4,15), Q(5,2): Q(-1,15)}
    fourth = inner(poly,poly)/2
    assert fourth == Q(67,8100)
    sixth = sum(Q(4**(3-i-j-k)*(-1)**(i+j+k),15**3)
                / (3+Q(3,2)*(i+k)) / (5+Q(3,2)*(j+k))
                for i,j,k in product((0,1),repeat=3))
    assert sixth == Q(1571,2106000)
    # Bound exp(8/5) by a Taylor sum with a geometric tail.
    x = Q(8,5)
    elo = sum(x**i/factorial(i) for i in range(24))
    ehi = elo + x**24/factorial(24)/(1-x/25)
    # Machin's formula, alternating series with successive partial sums.
    def atan_bounds(y):
        t = sum((-1)**i*y**(2*i+1)/(2*i+1) for i in range(16))
        return t, t+y**33/33
    u, v = atan_bounds(Q(1,5))
    w, z = atan_bounds(Q(1,239))
    plo, phi = 16*u-4*z, 16*v-4*w
    for e, pi, side in [(elo,phi,-1),(ehi,plo,1)]:
        lo6 = (e/(4*pi))**6/(8*sixth)
        hi2 = (e/(4*pi))**2*a/(2*b)
        if side < 0:
            assert lo6 > Q(9254650,10**7)**6
            assert hi2 > Q(9255764,10**7)**2
        else:
            assert lo6 < Q(9254651,10**7)**6
            assert hi2 < Q(9255765,10**7)**2
    assert 2*Q(9255765,10**7)*Q(540,1000) < 1
    assert 2*Q(926,1000)*Q(540,1000) > 1
    assert sixth*(a/b)**3 < Q(100013,100000)**6
    print("A, B, sixth power bound:", a, b, sixth)


def weights(t):
    s = sqrt(t)
    f = s*(1-s)*(31-5*s-5*s**2-5*s**3+4*s**4)
    g = 89*t/21 - 124*t**2*s/15 + 6*t**3 - 4*t**4*s/7 + t**5/5
    assert f >= 0 and 0 <= g <= 1.60000001
    return f, 0.8+g/2, 0.8-g/2


def tables(limit):
    prime = bytearray([1])*(limit+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    lam = [0.0]*(limit+1)
    for p in range(2,limit+1):
        if prime[p]:
            q = p
            while q <= limit:
                lam[q] = log(p)
                q *= p
    return prime, lam


def finite():
    # Rank and height are integers. Use exact powers to set the lower endpoint.
    ranks = (17, 23, 31, 47, 71, 101, 151, 211, 307)
    prime, lam = tables(max(ranks)**2 + max(ranks))
    cases = projected = minus_empty = both_empty = plus_wins = 0
    for p in ranks:
        left = [(n, *weights(n/p)) for n in range(2,p) if lam[n]]
        low = 2*p
        while low**3 < p**5:
            low += 2
        for N in range(low,p*p+1,2):
            assert N**3 >= p**5 and 5*p < N
            cases += 1
            minus = plus = 0.0
            nminus = nplus = 0
            for n, f, gm, gp in left:
                if gcd(n,N) > 1:
                    continue
                minus += lam[n]*f*lam[N-n]*gm
                plus += lam[n]*f*lam[N+n]*gp
                nminus += prime[n]*prime[N-n]
                nplus += prime[n]*prime[N+n]
            minus_empty += (nminus == 0)
            both_empty += (nminus == nplus == 0)
            plus_wins += (plus > minus)
            if N in (low, low+2, p*p-1):
                # Independently project using equal minus opposite residues.
                # Truncating g outside [N-P,N+P] retains every match.
                direct = 0.0
                for m in range(N-p, N+p+1):
                    if not lam[m] or gcd(m,N)>1:
                        continue
                    _, gm, gp = weights(abs(m-N)/p)
                    for n, f, _, _ in left:
                        if gcd(n,N)>1:
                            continue
                        sign = int((m-n)%N==0) - int((m+n)%N==0)
                        direct += sign*lam[n]*lam[m]*f*(gm if m<N else gp)
                assert isclose(direct, plus-minus, abs_tol=1e-9, rel_tol=1e-12)
                projected += 1
    print("heights, projection checks, no minus pair, neither, plus wins:",
          cases, projected, minus_empty, both_empty, plus_wins)


if __name__ == "__main__":
    constants()
    finite()

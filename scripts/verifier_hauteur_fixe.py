#!/usr/bin/env python3
"""Contrôles finis de Goldbach_hauteur_fixe.tex, sans hypothèse EH.

Python 3.10+ et python-flint (testé avec 0.9.0).
Exécuter sans -O. Pour les seules constantes et identités, option --sans-flint.
Les bornes des intégrales sont rationnelles. Le script ne démontre
aucune estimation asymptotique de nombres premiers.
"""
from fractions import Fraction as F
from math import comb, prod
from itertools import combinations
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import argparse


def log_bounds(x, n=30):
    """Série de 2 atanh((x-1)/(x+1)), reste majoré terme à terme."""
    x = F(x)
    assert x >= 1
    y = (x - 1) / (x + 1)
    main = 2 * sum(y**(2*j+1) / (2*j+1) for j in range(n))
    return main, main + 2*y**(2*n+1)/((2*n+1)*(1-y*y))


def display(label, pair):
    lo, hi = pair
    assert lo <= hi
    vals = []
    for x, rounding in [(lo, ROUND_FLOOR), (hi, ROUND_CEILING)]:
        with localcontext() as ctx:
            ctx.prec = 18
            ctx.rounding = rounding
            vals.append(Decimal(x.numerator) / Decimal(x.denominator))
    print(f'{label} in [{vals[0]}, {vals[1]}]')


def integrals():
    a, n = F(1, 200), 16
    D = a / ((1-a)*(1-2*a))
    ell = log_bounds(2)
    J1 = log_bounds(2*(1-a)/(1-2*a))
    # Integrate s^r, s=u+v, with respect to du dv / (2uv).
    def moments(l):
        m = [l] + [((2*a)**j - a**j)/j for j in range(1, 2*n+1)]
        return [sum(comb(r,j)*m[j]*m[r-j] for j in range(r+1))/2
                for r in range(2*n+1)]
    low, high = (moments(l) for l in ell)
    b, c = 4*a, 6*a
    J2 = (sum(low[:n+1]), sum(high[:n+1])+high[0]*b**(n+1)/(1-b))

    # K2 = log(2) * integral (1-s)^(-2)
    #      - integral (-log(1-3s/2)) * (1-s)^(-2)
    def pos(m):
        return sum((j+1)*m[j] for j in range(n+1))
    def neg(m):
        return sum((i+1)*F(3,2)**j*m[i+j]/j
                   for i in range(n+1) for j in range(1,n+1))
    t_geom = (n+2)*b**(n+1)/(1-b)**2
    t_log = c**(n+1)/((n+1)*(1-c))
    err_neg = high[0]*(t_geom*c/(1-c)+t_log/(1-b)**2)
    K = (ell[0]*pos(low)-neg(high)-err_neg,
         ell[1]*(pos(high)+high[0]*t_geom)-neg(low))
    ratio = (K[0]/D, K[1]/D)
    for name, pair in [('D0',(D,D)), ('J1',J1), ('J2',J2), ('K2',K), ('K2/D0',ratio)]:
        display(name,pair)
    assert F('32.70561') < ratio[0] <= ratio[1] < F('32.70562')
    for C, goal in [(32,'0.00005285'),(31,'0.00013184')]:
        bounds = tuple((K[i]-C*D)/(3*(J2[1-i]+C*J1[1-i])) for i in (0,1))
        display(f'coefficient c={C}', bounds)
        assert bounds[0] > F(goal)


def weights():
    count = 0
    for m in range(1, 7):
        for cuts in combinations(range(1, 15), m-1):
            p = (0,) + cuts + (15,)
            u = [F(b-a, 15) for a,b in zip(p,p[1:])]
            def W(f):
                return sum((-1)**j * f(sum(sub)) for j in range(m+1)
                           for sub in combinations(u,j))
            w1 = int(m == 1) + (2*prod(u) if m == 2 else 0)
            w2 = w1 + (2*prod(u)**2 if m == 2 else 0)
            if m == 4:
                w2 -= 24*prod(u)
            assert W(lambda z: (1-z)**2) == w1
            assert W(lambda z: (1-z)**3*(1+z)) == w2
            count += 1
    print('Deux poids de Möbius, compositions ordonnées contrôlées :', count)


def example():
    from flint import fmpz
    def prime(n):
        return bool(fmpz(n).is_prime())
    p, P = 10**90+667, 10**90+799
    N = 3*p+3
    assert prime(p) and prime(P) and not any(prime(n) for n in range(p+1,P))
    assert P < N <= 4*P and N % 2 == 0
    assert 2**200 < P < 3**200 and 7**100 < P < 11**100
    for k,c,u in [(1,0,26817),(5,121,11479),(7,139,97457),(35,301,209389)]:
        if k == 1:
            i = 4*10**89+u
            assert prime(i)
        else:
            r, s = 10**40+c, 4*10**49-4*c*10**9+u
            assert prime(r) and prime(s) and r < s and r**3 >= P
            factors = [v for v in [5,7] if k % v == 0]
            assert prod(factors) == k and all(prime(v) and v**100 <= P < v**200 for v in factors)
            i = r*s
        j, rem = divmod(N-i,k)
        assert 2*i <= P <= 3*i and rem == 0 and prime(j)
        assert N == i+k*j
        print(f'k={k}, i={i}, j={j} vérifié')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Exécuter sans les options -O ou -OO.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sans-flint', action='store_true')
    opts = parser.parse_args()
    integrals()
    weights()
    if not opts.sans_flint:
        example()

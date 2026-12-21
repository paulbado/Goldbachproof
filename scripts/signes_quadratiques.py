"""Contrôles finis de la note Goldbach_saturation_caracteres.tex.
Python 3 avec sympy et mpmath. Exécuter sans l'option -O.
Aucun calcul de zéro de fonction L. Aucune vérification numérique d'EH.
"""
from fractions import Fraction
from math import gcd, prod
from functools import lru_cache
from sympy import factorint, kronecker_symbol, mobius, totient, divisors
from mpmath import mp


def fondamental(delta):
    if delta in (0, 1):
        return False
    if delta % 4 == 1:
        m = delta
    elif delta % 4 == 0 and (delta // 4) % 4 in (2, 3):
        m = delta // 4
    else:
        return False
    return all(e == 1 for e in factorint(abs(m)).values())


def tester(delta):
    d = abs(delta)
    valeurs = [int(kronecker_symbol(delta, x)) for x in range(d)]

    def chi(x):
        return valeurs[x % d]

    @lru_cache(None)
    def F(n):
        return sum(chi(a) for a in divis(n))

    a = 0
    odd = d
    while odd % 2 == 0:
        a += 1
        odd //= 2
    f = int(totient(2**a))
    assert a in (0, 2, 3)
    if chi(-1) == -1 or d % 2 == 0:
        M = d**3
        b = M - 1 if chi(-1) == -1 else M - 1 - d // 2
        assert gcd(b, M) == 1 and 2*b >= M
        N = 3*b+3
        assert 2*N % d == 0
        assert (chi(-1) if N % d == 0 else -chi(-1)) == -1
    signs = 0
    cases = 0
    for N in range(6, 6*d+1, 6):
        mult = (-1)**(N//f) if N % f == 0 else 0
        main = 1 + chi(-1)*mult*prod(
            Fraction(-1, r-2) for r in factorint(odd) if N % r != 0)
        zero = (chi(-1) == -1 and N % d == 0) or (
            chi(-1) == 1 and d % 2 == 0 and N % d == d//2)
        assert (main == 0) == zero
        assert zero or main >= Fraction(2, 3)
        cases += 1
        if 2*N % d == 0:
            sign = chi(-1) if N % d == 0 else -chi(-1)
            assert main == 1+sign
            for i in range(d):
                if gcd(i, d) == 1:
                    assert chi(N-i) == sign*chi(i)
                    signs += 1
    tests = 0
    for u in range(1, 21):
        for m in range(1, 41):
            assert F(u*m) >= 0
            assert F(u*m) == sum(mu(s)*chi(s)*F(u//s)*F(m//s)
                                  for s in divis(gcd(u, m)))
            tests += 1
    return cases, signs, tests


@lru_cache(None)
def divis(n):
    return tuple(map(int, divisors(n)))


@lru_cache(None)
def mu(n):
    return int(mobius(n))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Exécuter sans -O.")
    results = [tester(D) for D in range(-300, 301) if fondamental(D)]
    cases, signs, tests = map(sum, zip(*results))
    mp.dps = 40
    lo, hi = mp.mpf(7)/10, mp.mpf(4)/5
    A = mp.log(hi/lo)
    E = mp.quad(lambda t: mp.log(3*t-1)/t, [lo, hi])
    c = 4*A/(A+E)
    assert mp.mpf("3.28393") < c < mp.mpf("3.28394")
    print(f"{len(results)} discriminants fondamentaux, {cases} classes de N")
    print(f"{signs} identités de signe et {tests} identités de convolution vérifiées")
    print("4A/W =", mp.nstr(c, 20))
    print("4E/W =", mp.nstr(4-c, 20))


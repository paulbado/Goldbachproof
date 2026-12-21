"""Contrôles finis des pages 12 à 17 de Goldbach_progression_exceptionnelle.

Utiliser Python 3 avec SymPy. Les contrôles portent sur les coefficients
locaux et les inégalités numériques. Ils ne testent ni EH ni les asymptotiques.
"""
from fractions import Fraction as F
from math import gcd

from sympy import factorint, kronecker_symbol, mobius


def bornes_log(x, n=20):
    """Encadrement rationnel de log(x) pour 1 <= x <= 2."""
    assert F(1) <= x <= F(2)
    y = (x - 1) / (x + 1)
    s = sum(2 * y ** (2*i+1) / (2*i+1) for i in range(n))
    return s, s + 2 * y ** (2*n+1) / ((2*n+1) * (1 - y*y))


def verifier_constantes():
    ell_inf, ell_sup = bornes_log(F(2))
    x, y = F(99, 100), F(98, 100)
    inf_1 = ell_inf/3 * (bornes_log(F(197, 100))[0]/(x*x) - F(67, 100)/x)
    sup_2 = ell_sup**2/6 * (1/(y*y) - F(33, 100)/y)
    assert inf_1 > F(347, 100000)
    assert sup_2 < F(5642, 100000)
    assert 17 * inf_1 > sup_2
    assert ell_sup/(2*y) * (F(4, 3)+F(1, 100)) / (F(2, 3)-F(1, 100)) < 1
    assert (2-F(11, 1000)) * ell_inf**2/2 > 31*F(11, 1000)*ell_sup/x
    print("Constantes avant les erreurs asymptotiques")
    print("U1/B, borne inférieure", float(inf_1))
    print("U2/B, borne supérieure", float(sup_2))
    print("U2/U1, borne supérieure", float(sup_2/inf_1))


def discriminant_fondamental(d):
    if abs(d) <= 1:
        return False
    if d % 4 == 1:
        return mobius(abs(d)) != 0
    return d % 4 == 0 and (d//4) % 4 in (2, 3) and mobius(abs(d)//4) != 0


def facteur_local(n, p, e):
    if n % (p**e) == 0:
        return F(1)
    if e == 1:
        return F(-1, p-2)
    if n % (p**(e-1)) == 0:
        return F(-1, p-1)
    return F(0)


def verifier_discriminant(d):
    """Compare la moyenne sur les unités au produit des facteurs locaux."""
    r = abs(d)
    facteurs = factorint(r)
    chi = [int(kronecker_symbol(d, i)) for i in range(r)]
    for n in range(2, 2*r + 1, 2):
        somme = sum(v * chi[(n-i) % r] for i, v in enumerate(chi))
        cardinal = sum(gcd(i * (n-i), r) == 1 for i in range(r))
        moyenne = F(somme, cardinal)
        produit = F(chi[-1])
        for p, e in facteurs.items():
            produit *= facteur_local(n, p, e)
        assert moyenne == produit, (d, n, moyenne, produit)
        if moyenne < F(-1, 3):
            assert 6*n % r == 0 and (chi[-1] < 0 or gcd(r, 6) != 1)
            if n % 3 == 0:
                assert chi[-1] < 0 or r % 2 == 0

    # Classes utilisées pour la réciproque du théorème III.
    if d < 0 or r % 2 == 0:
        b = r-1 if d < 0 else r//2 - 1
        assert chi[b] == -1
        assert sum(v * chi[(3*b+3-i) % r] for i, v in enumerate(chi)) < 0
    return r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Exécuter sans l'option -O, qui désactive les assertions.")
    verifier_constantes()
    total = sum(verifier_discriminant(d) for d in range(-350, 351)
                if discriminant_fondamental(d))
    assert total == 38028
    print("Couples (discriminant, entier pair) vérifiés", total)

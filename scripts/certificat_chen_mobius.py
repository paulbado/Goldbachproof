#!/usr/bin/env python3
"""Certificat rationnel des constantes du crible. Python 3, sans dépendances.
Le contrôle porte sur les intégrales. Il ne prouve aucune majoration signée.
"""
from fractions import Fraction as Q

GRID = 4096
P = 10**14
A, B = Q(9, 100), Q(1, 3)


def log_box(x):
    """Intervalle rationnel pour log(x), 1 <= x <= 3.
    Avec u=(x-1)/(x+1), garder 16 termes de 2*atanh(u).
    Pour u<=1/2, la queue est au plus 2*(1/2)^33 / (33*(1-1/4)).
    Chaque terme est arrondi vers le bas à 1/P près.
    """
    if not 1 <= x <= 3:
        raise ValueError(x)
    u = (x-1)/(x+1)
    m, n = u.numerator, u.denominator
    r, s = 2*P*m, n
    total = 0
    for k in range(1, 32, 2):
        total += r // (k*s)
        r *= m*m
        s *= n*n
    return Q(total, P), Q(total+16, P) + Q(8, 99*2**33)


def integrate(lo, hi, bounds):
    """Les deux bornes sont arrondies vers l'extérieur à chaque pas."""
    step = (hi-lo)/GRID
    low = high = 0
    for i in range(GRID):
        l = lo+i*step
        L, U = bounds(l, l+step)
        if not 0 <= L <= U:
            raise ArithmeticError((L, U))
        low += (P*L)//1
        high -= (-P*U)//1
    return step*Q(low, P), step*Q(high, P)


def j_box(l, r):
    # Les deux facteurs décroissent sur [9/100, 1/3].
    return log_box(2-3*r)[0]/(r*(1-r)), log_box(2-3*l)[1]/(l*(1-l))


def k_box(h, l, r):
    # (v+1)(h-v)/h décroît sur [2,h-1], puisque h<5.
    return (log_box(l-1)[0]*log_box((r+1)*(h-r)/h)[0]/r,
            log_box(r-1)[1]*log_box((l+1)*(h-l)/h)[1]/l)


def show(label, lo, hi):
    p = 10**7
    L, U = (lo*p)//1, -((-hi*p)//1)
    print(f"{label} in [{L//p}.{L%p:07d}, {U//p}.{U%p:07d}]")


def main():
    jl, ju = integrate(A, B, j_box)
    show("J", jl, ju)
    for theta, target in [(Q(1, 2), Q(36, 100)), (Q(12, 25), Q(6, 100))]:
        h = theta/A-1
        if not 4 < h < 5:
            raise ValueError(h)
        kl, ku = integrate(Q(2), h-1, lambda l, r: k_box(h, l, r))
        ll, lu = log_box(h*(3*theta-1))
        left, right = (ll-ku-ju)/theta, (lu-kl-jl)/theta
        show(f"K({theta})", kl, ku)
        show(f"C({theta})", left, right)
        if left <= target:
            raise ArithmeticError(f"Seuil {target} non certifié")
    print("Les deux minorations des constantes sont certifiées.")


if __name__ == "__main__":
    main()

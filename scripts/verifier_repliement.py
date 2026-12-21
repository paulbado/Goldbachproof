#!/usr/bin/env python3
"""Tests finis de la note Goldbach_diviseurs_complementaires.pdf.

Python >= 3.11, bibliothèque standard seule. Le choix de delta dans les
tests est libre pour l'identité algébrique. Il ne teste pas l'asymptotique.
"""
from decimal import Decimal as D, getcontext
from math import gcd, isqrt

getcontext().prec = 60
HALF = D("0.5")
ZERO = D(0)
ONE = D(1)
TOL = D("1e-48")
MAX = 10000
div = [[] for _ in range(MAX + 1)]
for d in range(1, MAX + 1):
    for i in range(d, MAX + 1, d):
        div[i].append(d)
mu = [0] * (MAX + 1)
mu[1] = 1
for i in range(2, MAX + 1):
    mu[i] = -sum(mu[d] for d in div[i][:-1])
primes = {i for i in range(2, MAX + 1) if len(div[i]) == 2}
logs = [ZERO] + [D(i).ln() for i in range(1, MAX + 1)]


def chi(v):
    if v <= 1:
        return ZERO
    if v >= 2:
        return ONE
    a, b = (-ONE / (v-1)).exp(), (-ONE / (2-v)).exp()
    return a / (a+b)


def check(a, b, label):
    if abs(a-b) > TOL:
        raise ArithmeticError((label, a, b, a-b))


def folded(N, delta, all_n=False):
    L = logs[N]
    x = [v / L for v in logs[:N+1]]
    psi = [chi((HALF-v)/delta) for v in x]
    phi = [(HALF-v)*ps for v, ps in zip(x, psi)]
    full = ordinary = signed = central = target = ZERO
    count = 0
    for n in range(2, N-1):
        if not all_n and N-n not in primes:
            continue
        t = x[n] - ONE
        f = sum(mu[d] * phi[d] for d in div[n])
        h = sum(mu[d] * psi[d] for d in div[n])
        g = sum(mu[d] * (HALF+t-x[d]-phi[d]-t*psi[d]+phi[n//d])
                for d in div[n])
        left = x[n] if n in primes else ZERO
        right = (mu[n]**2-mu[n])*f + mu[n]**2*(t*h+g)
        check(left, right, ("identité (2)", N, n, delta))
        count += 1
        if N-n in primes:
            full += left
            ordinary += mu[n]**2*(f+t*h)
            signed += mu[n]*f
            central += mu[n]**2*g
            if gcd(n,N) == 1:
                target += mu[n]*f
    check(full, ordinary-signed+central, ("sommation", N, delta))
    # Sans le retrait des p|N, la somme en d contient aussi les (d,N)>1.
    prog = coprime = ZERO
    for d in range(1, isqrt(N)+1):
        R = sum(mu[n] for n in range(d, N-1, d)
                if n >= 2 and N-n in primes)
        prog += mu[d]*phi[d]*R
        if gcd(d,N) == 1:
            coprime += mu[d]*phi[d]*R
    check(prog, signed, ("progressions", N, delta))
    # Quantifier exactement le retrait des modules non premiers à N.
    correction = sum(mu[n] * sum(mu[d]*phi[d] for d in div[n] if gcd(d,N)==1)
                     for n in range(2,N-1) if N-n in primes and gcd(n,N)>1)
    check(coprime, target+correction, ("restriction des modules", N, delta))
    return count



def chen_check():
    # Table de la page 2. Toutes les comparaisons de puissances sont exactes.
    factors = [[] for _ in range(MAX+1)]
    for n in range(2, MAX+1):
        l = div[n][1]
        factors[n] = [l] + factors[n//l]
    verified = 0
    for N in [*range(4, 1002, 2), 1200, 2310, 5000, 10000]:
        P = [int(n in primes) for n in range(N)]
        T, Y, V2 = ([0]*N for _ in range(3))
        la = [(-1)**len(factors[n]) for n in range(N)]
        for n in range(2,N):
            a = factors[n]
            small = sum(l**3 < N for l in a)
            if a[0]**100 >= N**9:
                T[n] = int(len(a)==3 and small==1)
                if len(a)==2:
                    V2[n] = 2-small
                    Y[n] = int(small==0)
        # W2, E2 et C2 sont les doubles des trois quantités de la note.
        W2 = E2 = C2 = G = 0
        for m in range(2,N-1):
            n = N-m
            left = P[m]*(2*P[n]+V2[n]+T[n])
            right = T[m]*(P[n]+Y[n])
            W2 += left-right
            E2 += la[n]*(left-right)
            C2 += P[m]*V2[n]-T[m]*Y[n]
            G += P[m]*P[n]
        if W2 != 2*G+C2 or E2 != -2*G+C2:
            raise ArithmeticError(("compensation", N))
        verified += 1
    return verified

def main():
    print(f"{chen_check()} vérifications exactes des deux identités de la page 2.")
    tests = sum(folded(N, D(delta), all_n=(N in (240, MAX)))
                for N in [*range(4, 242, 2), 1024, 2310, MAX]
                for delta in ("0.01", "0.075"))
    checks = 0
    rad = [1] * (MAX+1)
    for p in primes:
        for n in range(p, MAX+1, p):
            rad[n] *= p
    for d in range(1, 101):
        for m in range(1, 301):
            lhs = mu[m] if gcd(m, d) == 1 else 0
            rhs = sum(mu[m//k] for k in div[m] if d % rad[k] == 0)
            if lhs != rhs:
                raise ArithmeticError((d,m))
            checks += 1
    print(f"{tests} contrôles du repliement, tolérance {TOL}.")
    print("Sommes par diviseurs et par progressions concordantes.")
    print(f"{checks} contrôles exacts de l'identité de convolution.")
    print("Aucune majoration asymptotique n'est testée.")


if __name__ == "__main__":
    main()

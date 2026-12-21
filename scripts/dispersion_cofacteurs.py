"""Python 3.10+ — Comptages à N=3p+3 et bornes rationnelles du seuil.
Exécuter python3 dispersion_cofacteurs.py, ou fournir des premiers p en arguments.
Mémoire O(3 max p + 10**6). Produit de la série singulière tronqué à 10**6.
Les comptages de solutions et de couples sont exacts.
"""
from bisect import bisect_left
from fractions import Fraction as F
from math import fsum, gcd, isqrt, log, prod
import sys


def sieve(n):
    ok = bytearray([1]) * (n + 1)
    ok[:2] = b'\0\0'
    for r in range(2, isqrt(n) + 1):
        if ok[r]:
            ok[r*r::r] = bytes((n-r*r)//r + 1)
    return ok


def floor_power(x, num, den):
    y = x**num
    a, b = 0, 1 << ((y.bit_length() + den - 1)//den)
    while a + 1 < b:
        mid = (a + b)//2
        if mid**den <= y:
            a = mid
        else:
            b = mid
    return a


def distinct_factors(n):
    r = 2
    while r*r <= n:
        if n % r == 0:
            yield r
            while n % r == 0:
                n //= r
        r += 1
    if n > 1:
        yield n


def log_bounds(x, m=12):
    assert x >= 1
    t = (x-1)/(x+1)
    lo = sum(2*t**(2*j+1)/(2*j+1) for j in range(m))
    return lo, lo+2*t**(2*m+1)/((2*m+1)*(1-t*t))


def constants():
    # u = 3t-2, B = integral_{.1}^{.4} log(1+u)/(2+u) du.
    # Les deux séries alternées sont encadrées par leurs sommes adjacentes.
    al, ah = log_bounds(F(8, 7))
    def integral(m):
        return sum(
            F((-1)**(j+1+k), j*2**(k+1)*(j+k+1))
            * (F(2, 5)**(j+k+1)-F(1, 10)**(j+k+1))
            for j in range(1, m+1) for k in range(m))
    bl, bh = integral(32), integral(33)
    assert F('3.28393') < 4*al/(al+bh) < 4*ah/(ah+bl) < F('3.28394')
    for c, t in [(3, F('0.0888')), (2, F('0.4536'))]:
        assert al*(2-t)**2+bl*t*t > c*(ah+bh)
    print(f"A = {float(al):.10f}   B = {float(bl):.10f}   "
          f"4A/(A+B) = {float(4*al/(al+bh)):.9f}")


def sample(p, ok, c2):
    if p < 5 or not ok[p]:
        raise ValueError("p doit être un nombre premier >= 5")
    x = 3*p+3
    left, right = x//4, x//3
    size = x/12
    ss = 2*c2*prod((r-1)/(r-2) for r in distinct_factors(x) if r > 2)
    g = sum(ok[i] and ok[x-i] for i in range(left+1, right+1))
    lo, hi = floor_power(x, 7, 10), floor_power(x, 4, 5)
    z = floor_power(x, 1, 3)
    rough = bytearray([1])*(hi+1)
    for r in range(2, z+1):
        if ok[r]:
            rough[r::r] = bytes(hi//r)
    primes = [q for q in range(2, (x-left-1)//(lo+1)+1) if ok[q]]
    nk, pairs, cross = 0, 0, 0
    mass, moment, diag, off = [], [], [], []
    for k in range(lo+1, hi+1):
        if not rough[k] or gcd(k, x) != 1:
            continue
        start = bisect_left(primes, (x-right+k-1)//k)
        end = bisect_left(primes, (x-left+k-1)//k)
        terms = [log(q)*log(x-k*q) for q in primes[start:end] if ok[x-k*q]]
        if x < 500000:
            direct = sum(ok[q] and left < x-k*q <= right and ok[x-k*q]
                         for q in range(2, x//k+1))
            assert direct == len(terms)
        nk += 1
        pairs += len(terms)
        cross += len(terms)*(len(terms)-1)
        scale = k/(ss*size)**2
        mass.append(1/k)
        moment.append(scale*fsum(terms)**2)
        diag.append(scale*fsum(t*t for t in terms))
        prefix, total = 0., 0.
        for t in terms:
            total += 2*t*prefix
            prefix += t
        off.append(scale*total)
    assert abs(fsum(moment)-fsum(diag)-fsum(off)) < 1e-9*max(1, fsum(moment))
    print(f"N={x:>10}  G={g:>7}  k={nk:>6}  solutions={pairs:>7}  "
          f"couples ordonnés distincts={cross:>6}  W_X={fsum(mass):.6f}  "
          f"hors diagonale={fsum(off):.6f}  diagonale={fsum(diag):.6f}")


def difference_test(ok):
    """Deux parcours indépendants du terme hors diagonale, avant normalisation."""
    x = 10**6
    j = range(x//4+1, x//3+1)
    lo, hi = floor_power(x, 7, 10)+1, floor_power(x, 4, 5)
    start, end = 1119911, 1120098
    primes = [q for q in range(3, 2*x//lo+1) if ok[q]]
    total = other = 0.
    a = b = 0
    for k in range(lo | 1, hi+1, 2):
        by_n = {}
        for q in primes:
            if k*q >= end-j.start:
                break
            for i in range(max(start-k*q, j.start), min(end-k*q+1, j.stop)):
                if ok[i]:
                    by_n.setdefault(i+k*q, []).append(log(q)*log(i))
        for vals in by_n.values():
            a += len(vals)*(len(vals)-1)
            total += k*(sum(vals)**2-sum(u*u for u in vals))
    for p in primes:
        for q in primes:
            h = q-p
            if not h or abs(h)*lo > len(j):
                continue
            for i in j:
                if not ok[i]:
                    continue
                v, w = max(lo, -((i-start)//p)), min(hi, (end-i)//p)
                if v > w:
                    continue
                bot = max(j.start, min(i-h*v, i-h*w))
                top = min(j.stop, max(i-h*v, i-h*w)+1)
                for t in range(bot+(i-h-bot) % (2*abs(h)), top, 2*abs(h)):
                    if not ok[t]:
                        continue
                    k = (i-t)//h
                    assert lo <= k <= hi and start <= i+k*p <= end
                    other += k*log(i)*log(t)*log(p)*log(q)
                    b += 1
    assert a == b == 5326 and abs(total-other) < 1e-12*total
    print(f"Bloc [{start},{end}] : comptages direct et par congruences = {a}, {b}")


if __name__ == "__main__":
    constants()
    ps = list(map(int, sys.argv[1:])) or [32359, 100151, 1000003, 10000019]
    ok = sieve(max(3*max(ps)+3, 10**6))
    twin = prod(1-1/(r-1)**2 for r in range(3, 10**6+1, 2) if ok[r])
    difference_test(ok)
    for p in ps:
        sample(p, ok, twin)

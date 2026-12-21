"""Seuil de dispersion à hauteur fixée. Python 3.10+, bibliothèque standard.
Exécuter python3 seuil_hauteur_fixe.py sans -O.
Les encadrements sont rationnels. L'échantillon est purement illustratif.
"""
from fractions import Fraction as F
from math import isqrt, log, prod
from random import Random


def log_interval(x, m=32):
    """Série positive de 2 atanh((x-1)/(x+1)), avec reste géométrique."""
    assert x >= 1
    t = (x-1)/(x+1)
    lo = sum(2*t**(2*j+1)/(2*j+1) for j in range(m))
    return lo, lo+2*t**(2*m+1)/((2*m+1)*(1-t*t))


def mass(m):
    """Intégrale de log(1+u)/(2+u) sur [1/10,2/5].
    Troncatures alternées à m termes des deux facteurs positifs.
    m pair minore, m impair majore.
    """
    return sum(F((-1)**(a+1+b), a*2**(b+1)*(a+b+1))
               * (F(2, 5)**(a+b+1)-F(1, 10)**(a+b+1))
               for a in range(1, m+1) for b in range(m))


def constants():
    a, b = F(7, 10), F(4, 5)
    al, au = log_interval(b/a)
    el, eu = mass(32), mass(33)
    cl, cu = 4*al/(al+eu), 4*au/(au+el)
    assert F('3.283930249') < cl < cu < F('3.283930250')
    for t in [F('0.0888'), F('0.08886')]:
        assert t*t+cl*(1-t)>3
    assert F('0.08887')**2+cu*(1-F('0.08887'))<3
    # La borne de la fenêtre m=10 est convexe en lambda.
    for t in [F(1, 10), F(2)]:
        assert t*t+cu*(1-t)+t*(2-t)/10 < F('2.984538')
    print('c* :', float(cl), float(cu))
    for theta in map(F, ['0.9072', '0.923', '0.95', '0.98', '0.99', '0.999', '1']):
        # (1-t)/((theta-t)(theta-1+t)) = A/(theta-t)+B/(theta-1+t).
        first = (1-theta)/(2*theta-1)
        second = theta/(2*theta-1)
        xl, xu = log_interval((theta-a)/(theta-b))
        yl, yu = log_interval((theta-1+b)/(theta-1+a))
        low = 4*(first*xl+second*yl)/(au+eu)
        high = 4*(first*xu+second*yu)/(al+el)
        assert low <= high and high-low < F(1, 10**12)
        print('theta =', float(theta), 'majorant asymptotique =', round(float(high), 10))
        if theta == F('0.99'):
            assert high < F('3.469')


def primes(n):
    flags = bytearray([1])*(n+1)
    flags[:2] = b'\0\0'
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p::p] = bytes((n-p*p)//p+1)
    return flags


def liouville(n):
    sign = 1
    d = 2
    while d*d <= n:
        while n % d == 0:
            sign = -sign
            n //= d
        d += 1
    return sign if n == 1 else -sign


def illustration():
    # Un seul bloc. H et z sont ici fixés à la main pour l'expérience.
    # Aucune assertion asymptotique ne découle de cet exemple.
    p, P = 100151, 100153
    X = 3*p+3
    prime = primes(X)
    assert prime[p] and prime[P] and not any(prime[p+1:P])
    h, z = 3000, 7
    small = [r for r in range(2, z) if prime[r]]
    v0 = prod(1-1/r for r in small)
    assert 2 < v0*log(h)
    def rough(n):
        return all(n % r for r in small)
    sample = prime.copy()
    rng = Random(20261221)
    for i in range(h, X//2):
        n = X-i
        if rough(n):
            sample[i] = rough(i) and rng.random() < (1+liouville(n))/(v0*log(i))
    sample[X//2] = 0
    sample[X-h:] = bytes(h+1)
    sample[X-P] = 0
    sample[p:P+1] = bytes(P-p+1)
    sample[p] = sample[P] = 1
    assert not any(sample[i] and sample[X-i] for i in range(2,X//2+1))
    j = range(X//4+1, X//3+1)
    original = sum(prime[i] and prime[X-i] for i in j)
    assert original == 537
    assert not any(sample[i] and prime[X-i] for i in j)
    added = sum(sample[i] and not prime[i] for i in j)
    removed = sum(prime[i] and not sample[i] for i in j)
    print(f'N={X}, vrais couples sur J={original}, couples artificiels=0')
    print(f'Sur J : {added} composés ajoutés et {removed} premiers retirés.')


if __name__ == '__main__':
    constants()
    illustration()

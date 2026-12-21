"""Python 3.10+. Comptages finis, sans hypothèse de distribution des premiers."""
from math import isqrt
from fractions import Fraction as F


def sieve(n):
    tab = bytearray([1])*(n+1)
    tab[0] = tab[1] = 0
    for p in range(2, isqrt(n)+1):
        if tab[p]:
            tab[p*p::p] = bytes(1+(n-p*p)//p)
    return tab


def logarithm_lower_bound(x, n=30):
    # Série positive de 2 atanh((x-1)/(x+1)).
    assert x >= 1
    y = (x-1)/(x+1)
    return sum(2*y**(2*k+1)/(2*k+1) for k in range(n))


def margins():
    assert F('0.1169') < F(1,8)
    assert (logarithm_lower_bound(F(3))-1)/3 > F('0.03287')
    for theta, beta, low in [(F(1,2), F('0.2499'), F('0.0002666')),
                             (F(1), F('0.499'), F('0.0006666'))]:
        s = theta/beta
        assert 2 < s <= 4
        assert logarithm_lower_bound(s-1)/(6*theta) > low > F(1,4000)
    assert F('0.001260467')/12 > F(1,10000)
    print("Marges rationnelles vérifiées.")


def mask(v):
    return int.from_bytes(v, 'little')


def run():
    X, p, P = 270000, 100151, 100153
    N = 3*p+3
    left, right = X, 5*X//4
    lo, hi = X//4+1, X//3
    S = sieve(right)
    assert S[p] and S[P] and not any(S[p+1:P])
    assert left < N < right and hi <= p and right-lo < N-1
    # A est modifié aux deux positions dans le troisième compteur seulement.
    A = bytearray(S)
    for i in range(3, N-1):
        if S[i] and S[N-i]:
            A[i] = 0
    assert A[3] and A[p] and A[P]
    deleted = sum(S[3:P+1])-sum(A[3:P+1])
    assert deleted == sum(S[i]*S[N-i] for i in range(3,P+1))
    assert all(not S[N-i] for i in range(3,P+1) if A[i])
    print(f"p={p} P={P} N={N} J=[{lo},{hi}]")
    print(f"Indices écartés entre 3 et P : {deleted} sur {sum(S[3:P+1])}")
    # Un octet 0 ou 1 par entier. Après inversion des indices, la
    # position k correspond à i=hi-k et q=M-hi+k.
    u, v = mask(S[lo:hi+1][::-1]), mask(A[lo:hi+1][::-1])
    width = hi-lo+1
    counts = {}
    for M in range(left,right+1,2):
        q0 = M-hi
        b = mask(S[q0:q0+width])
        c = mask(A[q0:q0+width])
        rows = ((u & b).bit_count(), (v & b).bit_count(), (v & c).bit_count())
        assert rows[0] >= rows[1] >= rows[2]
        counts[M] = rows
    print("Nombre de voisins pairs :", len(counts)-1)
    print("Au centre, ordinaire, premier indice restreint, deux restreints :", counts[N])
    assert counts[N][0] > 0 and counts[N][1:] == (0, 0)
    chosen = {N}
    for k in range(3):
        val, m = min((rows[k],M) for M,rows in counts.items() if M != N)
        print(f"Minimum hors centre du compteur {k} : {val} à M={m}")
        assert val > 0
        chosen.add(m)
    # Recalcul terme à terme au centre, à chaque minimum et sur une grille.
    for M in chosen.union(range(left,right+1,500)):
        for k,(a,b) in enumerate([(S,S),(A,S),(A,A)]):
            assert counts[M][k] == sum(a[i]*b[M-i] for i in range(lo,hi+1))
    print("Comptages finis vérifiés. A est un ensemble modifié.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Lancer le programme sans -O.")
    margins()
    run()

"""Exemple fini de la note Goldbach et la propagation des échecs, Python >= 3.10.

Chaque bit représente exactement un entier, sans convolution flottante.
Ce test porte sur un seul bloc. Il ne valide aucune assertion asymptotique.
"""
from math import gcd, isqrt
from random import Random


def primes_upto(limit):
    prime = bytearray([1]) * (limit + 1)
    prime[:2] = bytes(2)
    for r in range(2, isqrt(limit) + 1):
        if prime[r]:
            prime[r*r::r] = bytes((limit - r*r)//r + 1)
    return prime


def bitset(indices, limit):
    data = bytearray(limit//8 + 1)
    for i in indices:
        data[i//8] |= 1 << (i % 8)
    return int.from_bytes(data, "little")


def best_shift(N, rank, prime):
    """Inversion de Möbius sur les diviseurs de chaque décalage."""
    mu = [1]*(rank+1)
    for r in range(2, rank+1):
        if prime[r]:
            for m in range(r, rank+1, r):
                mu[m] *= -1
            for m in range(r*r, rank+1, r*r):
                mu[m] = 0
    uncovered = [0]*(rank+1)
    for d in range(1, rank+1, 2):
        if mu[d]:
            start = 3 + (N-3) % d
            contribution = mu[d]*sum(prime[start:rank+1:d])
            for shift in range(2*d, rank+1, 2*d):
                uncovered[shift] += contribution
    result = min((uncovered[t], t) for t in range(2, rank+1, 2))
    for t in [result[1], 2, 6, 12, rank-1]:
        assert uncovered[t] == sum(gcd(N-i, t) == 1 for i in range(3, rank+1, 2)
                                   if prime[i])
    return result, sum(prime[3:rank+1])


def run():
    isprime = primes_upto(500000)
    p = next(v for v in range(100001, 101001, 5)
             if isprime[v] and not isprime[3*v+3-isprime.index(1, v+1)])
    rank = isprime.index(1, p+1)
    N = 3*p + 3
    hi = 4*rank
    assert hi < len(isprime)
    low_i, high_i = (rank+2)//3, rank//2
    deleted = {i for i in range(2, N-1) if isprime[i] and isprime[N-i]}
    assert all(v not in deleted for v in (3, p, rank))
    assert {N-i for i in deleted} == deleted
    assert sum(i % 5 == 1 for i in deleted) <= 1
    assert N-3 == 3*p and (N-3)//3 < rank
    assert not any(isprime[i] and i not in deleted and isprime[N-i]
                   for i in range(3, rank+1, 2))
    print(f"p = {p}, P = {rank}, N = {N}, indices retirés = {len(deleted)}")
    print(f"Intervalle entier I = [{low_i}, {high_i}]")
    print("Minimum (lignes sans diviseur commun, décalage) et total des lignes =",
          best_shift(N, rank, isprime))
    # Le poids vaut 1 sauf sur les paires disjointes du centre.
    # Le tirage illustre le modèle et ne constitue pas une preuve de (10).
    weight = isprime.copy()
    generator = Random(20261221)
    for i in sorted(deleted):
        if i < N-i:
            weight[i] = 2*generator.getrandbits(1)
            weight[N-i] = 2-weight[i]
    assert all(weight[i]*weight[N-i] == 0 for i in deleted)

    def encode(source, start, end, backwards=False):
        items = range(start, end+1)
        def component(level):
            return bitset(((end-i if backwards else i-start)
                           for i in items if source[i] >= level), end-start)
        return component(1), component(2)

    keep = isprime.copy()
    for i in deleted:
        keep[i] = 0
    first = [encode(seq, low_i, high_i, True) for seq in (isprime, keep, weight)]
    # Le bit de rang high_i-i correspond au second sommant M-i.
    width = high_i-low_i+1
    unit = (1 << width)-1
    lo = 2*rank-high_i
    def rows(source, threshold):
        return bitset((i-lo for i in range(lo,hi-low_i+1)
                       if source[i] >= threshold), hi-low_i+1-lo)
    columns = (rows(isprime, 1), rows(weight, 1), rows(weight, 2))
    minimum = [(hi, 0)]*3
    max_loss = (0,0)
    for M in range(2*rank, hi+1, 2):
        shift = M-2*rank
        q, w1, w2 = ((v >> shift) & unit for v in columns)
        raw = (first[0][0] & q).bit_count()
        restricted = (first[1][0] & q).bit_count()
        weighted = sum((u & v).bit_count() for u in first[2] for v in (w1, w2))
        counts = raw, restricted, weighted
        if M == N or M % 8192 == 0:
            check = tuple(sum(x[i]*y[M-i] for i in range(low_i, high_i+1))
                          for x,y in ((isprime, isprime), (keep, isprime), (weight, weight)))
            assert counts == check
        if M == N:
            assert raw > 0 and restricted == weighted == 0
            print("Au centre, (ordinaire, restreint, pondéré) =", counts)
        else:
            for k,cnt in enumerate(counts):
                minimum[k] = min(minimum[k], (cnt,M))
            max_loss = max(max_loss, (raw-restricted, M))
    print("Autres hauteurs paires vérifiées =", rank)
    print("Minima hors centre (compte, hauteur), dans le même ordre =", minimum)
    print("Perte maximale hors centre (compte, hauteur) =", max_loss)
    assert min(v for v,_ in minimum) > 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Les assertions doivent être activées.")
    run()

"""Exact endpoint checks for higher short-gap moments and common motifs."""
from fractions import Fraction as Q
from math import comb, factorial


def penalty(k, gamma, a, height):
    """Integral of the convex conjugate evaluated at gamma*omega."""
    R = height - a
    total = Q(0)
    j = 0
    while (cost := comb(j, k - 1)) < gamma * R:
        total += (R / 3 - (1 - a)) * max(gamma * R / 3 - cost, 0)
        total += gamma / 2 * (max(R - cost / gamma, 0)**2
                              - max(R / 3 - cost / gamma, 0)**2)
        j += 1
    return total


def admissible(k):
    density = Q(1)
    for p in (3, 5, 7):
        if p <= k:
            all_residues = sum((-1)**j * comb(p - 1, j) * (1 - Q(j, p))**(k - 1)
                               for j in range(p))
            density *= 1 - all_residues
    return density



def margin(k, gamma3, gamma0, K):
    a = Q(94, 100)
    B = Q(20506, 10**5) + Q(97, 100) * (K - Q(5, 3))
    return ((gamma3 + gamma0) * B / 2
            - (penalty(k, gamma3, a, K) + 2 * penalty(k, gamma0, a, K)) / 24)


# k, gamma on multiples of 3, gamma elsewhere (None if same),
# moment bound and disjoint-pattern bound at H <= 4*log(P)^2.
entries = [
    (2, Q(45, 4), None, '1.0448', '.087'),
    (3, Q(25), None, '1.411', '.100'),
    (4, Q(30), None, '1.043', '.117'),
    (5, Q(165, 8), None, '.416', '.113'),
    (6, Q(33, 8), None, '.0665', '.060'),
    (2, Q(69, 4), Q(33, 4), '1.203', '.100'),
    (3, Q(129, 2), Q(99, 8), '2.280', '.162'),
    (4, Q(142), Q(59, 8), '3.036', '.341'),
    (5, Q(747, 4), Q(15, 8), '2.869', '.779'),
    (6, Q(1429, 8), Q(0), '1.853', '1.68'),
    (7, Q(215, 2), Q(0), '.766', '3.02'),
    (8, Q(123, 4), Q(0), '.183', '3.90'),
    (9, Q(31, 8), Q(0), '.0194', '2.695')
]


if __name__ == '__main__':
    for k, gamma3, gamma0, target, pattern in entries:
        if gamma0 is None:
            gamma0 = gamma3
        assert gamma3 >= gamma0 >= 0
        bound = min(margin(k, gamma3, gamma0, K) for K in (Q(5, 3), Q(2)))
        factor = admissible(k) * 2**(k - 1) / factorial(k)
        count = bound / (3 * k**2 * factor)
        print(k, 'lower bounds in millionths', int(10**6 * bound), int(10**6 * count))
        assert bound > Q(target)
        assert count > Q(pattern)

    # Monotone interval enclosures for the pair estimate at C_2=1
    # and its derivative on the whole half-line C_2>=1.
    for cell in range(3000):
        lo = Q(5, 3) + Q(cell, 9000)
        hi = lo + Q(1, 9000)
        B = Q('0.20506') + Q('0.97') * (lo - Q(5, 3))
        R = hi - Q('0.94')
        J = 5 * R**2 / 9 - Q('0.02') * R
        D = 29 * R**3 / 81 - Q('0.06') * R**2 / 9
        assert B > J / 16
        assert 4 * (B - J / 16)**2 / D - (hi - 1) / 64 > Q('1.041')
        assert 4 * (B**2 - J**2 / 256) / D > Q('1.24')

"""Check rational thresholds and short-gap counting in the Williamson band.

Run from the repository root with python3 scripts/short_gaps_20261219.py.
The finite tests use illustrative heights, not the bad-family hypothesis.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import gcd, log, prod
from gcd_window_20261219 import small, min_even, bases, floor_root

if not __debug__:
    raise RuntimeError("Enable assertions")


def certificate():
    # On each cell use the lower endpoint for the affine gain,
    # upper endpoint for both integrals, the subtracted term and the vertex cap.
    K0 = F(5, 3)
    floors = {F(1): F(".095"), F(2): F(".411"), F(4): F("1.041")}
    mins = {c: F(100) for c in floors}
    gap_min = F(100)
    for j in range(3000):
        lo = K0 + F(j, 9000)
        hi = lo + F(1, 9000)
        R = hi-F(".94")
        I = 29*R**3/81-F(".06")*R**2/9
        J = 5*R**2/9-F(".02")*R
        B = F(".20506")+F(".97")*(lo-K0)
        cap = max(R,3*R-F("1.5"))
        gap_min = min(gap_min, (B-J/F("1.5"))/(2*cap))
        for c, floor in floors.items():
            y = B-J/(4*c)
            assert y > 0
            q = c*y*y/I-(hi-1)/(16*c)
            mins[c] = min(mins[c], q)
            assert q > floor, (j, c, float(q))
    assert gap_min > F(".0131")
    assert F(".0131")*F(8,3) > F(".0349")
    print("3000 rational cells. Lower bounds, displayed as decimals")
    print("disjoint short pairs / M", float(gap_min))
    print("triangle scores", {int(c): float(v) for c,v in mins.items()})


def sample(P):
    N = min_even(P)
    L = log(P)
    rho = prod((p-1)/p for p in bases(N))
    I = [p for p in small if 3 <= p <= P]
    # Each nonempty d satisfies d < P at these sample heights.
    # N/P <= P^.96 implies that no such d exceeds P^.999998.
    assert N**25 <= P**49
    upper = floor_root(P**24, 25)
    assert 1 < P < 2**100000
    # P^.00001 is strictly between 1 and 2 for all these examples.
    groups = defaultdict(list)
    for i in I:
        for q, r in combinations([s for s in bases(N-i) if s*s>P and s<=P], 2):
            d = (N-i)//(q*r)
            if 2 <= d <= upper:
                groups[d].append((q*r, i))

    # Count every unordered collision whose two products are coprime.
    # This check is needed at finite sizes, where 4 log^2(P) may exceed sqrt(P).
    hist = Counter()
    for d, group in groups.items():
        for (m, i), (n, j) in combinations(group, 2):
            if gcd(m,n) != 1:
                continue
            assert gcd(N-i,N-j) == d and abs(i-j) == d*abs(m-n)
            assert abs(m-n) % 2 == 0
            hist[abs(m-n)] += 1

    if P <= 10007:
        direct = Counter()
        def valid(m):
            bb = bases(m)
            return (len(bb)==2 and bb[0]*bb[1]==m
                    and bb[0]**2>P and bb[1]<=P)
        for i,j in combinations(I,2):
            d = gcd(N-i,N-j)
            if 2 <= d <= upper and valid((N-i)//d) and valid((N-j)//d):
                direct[(j-i)//d] += 1
        assert direct == hist
    scores = []
    for c in (1,2,4):
        H = 2*c*rho*L*L
        scores.append(sum(z*max(0,1-h/H) for h,z in hist.items())*L/P)
    print(P, N, sum(hist.values()), *(f"{s:.8f}" for s in scores))


if __name__ == "__main__":
    certificate()
    print("P N unordered A1 A2 A4")
    for P in (251, 1009, 5003, 10007, 50021, 100003):
        sample(P)

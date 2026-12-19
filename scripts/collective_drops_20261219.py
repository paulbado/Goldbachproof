"""Exact tests for deep cofactor drops and the finite covering criterion.
No first failure is assumed to exist. The band examples check input arithmetic only.
"""
from itertools import product
from math import gcd, isqrt, prod


def prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % r for r in range(3, isqrt(n)+1, 2))


def previous(x):
    p = x-1 if x % 2 == 0 else x-2
    while not prime(p):
        p -= 2
    return p


def blocked_shifts(N, H, D, m):
    """All h in the progression for which the marked cofactor m is possible,
    dropping the condition that the quotient must be prime."""
    assert m > H > 0 and gcd(D, m) > 1
    g = gcd(D, m)
    return [h for h in range(1 + (N-1) % (2*D), H+1, 2*D)
            if prime(g) and (N-h-g) % m == 0]


def threshold(H, D, y, blocked):
    """Lower bound for the number of distinct eligible translated indices."""
    qs = [p for p in range(3, y+1, 2) if prime(p) and D % p]
    modulus = 2*D*prod(qs)
    # Largest initial cardinality killed by sequential greedy CRT.
    cap = 0
    for q in reversed(qs):
        cap = ((cap+1)*q-1)//(q-1)
    return max(0, min(cap+1, H//modulus - blocked))


def explicit_window():
    H, G, lower = 540000, 1476, 10**18
    assert 100*G <= lower and lower**2 >= 100**3
    assert (20*(H+G))**25 < 19**25*lower**8
    assert lower**2 >= (H+20)**3
    assert 100**25*(4*10**18)**17 < 99**25*17000**75
    assert H//(2*17000)-1 == 14
    assert all(threshold(H,d,3,1) >= 2 for d in range(5,17001,2) if prime(d))
    assert H//6 - 1 == 89999 and threshold(H,3,13,1) == 5
    assert [gcd(9459-2*j,15015) for j in range(10)] == [3,7,5,3,13,11,3,5,7,3]
    assert H//30030 - 10 == 7
    print("explicit window inequalities passed")



def finite_tests():
    for D in (1,3,5,9,15):
        for N in range(12,130,2):
            for H in (2,8,18,40):
                for m in range(H+1,2*H+3,2):
                    if gcd(m,D) == 1:
                        continue
                    actual = []
                    for h in range(1,H+1):
                        if (N-h) % (2*D) != 0:
                            continue
                        if any(prime(i) and (N-h-i) % m == 0 for i in range(3,m+1,2)):
                            actual.append(h)
                    assert actual == blocked_shifts(N,H,D,m)
                    assert len(actual) <= 1
    for D, y in ((1,7),(3,7),(9,7),(15,11)):
        qs = [q for q in range(3,y+1,2) if prime(q) and D%q]
        M = 2*D*prod(qs)
        for N in (42, 88):
            for T in product(range(5,15,2), repeat=3):
                H = 4*M
                if threshold(H,D,y,0) <= len(T):
                    continue
                shifts = range(1+(N-1)%(2*D),H+1,2*D)
                assert any(all(not prime(t-h) for t in T) for h in shifts)
                # Repeat away from the boundary, so the chosen shifts are below T.
                assert any(all(not prime(2*H+t-h) for t in T) for h in shifts)
    assert threshold(1476,1,7,0) == 5
    print("finite checks passed")


def sample(scale, k):
    D = prod(q for q in range(3,2*k+2) if prime(q))
    P = previous(scale)
    p = previous(P)
    for u in (3, previous(p//2)):
        lo, hi = 1, P
        while lo+1 < hi:
            mid = (lo+hi)//2
            if (u+mid*p)**3 < P**5:
                lo = mid
            else:
                hi = mid
        b = hi+(-3-hi)%(2*D)
        N = u+b*p
        assert P**5 <= N**3 and N**25 <= P**42 and b % 2 and N % 2 == 0
        assert (b+3) % D == 0
        s = previous(P-2*D*(k+1)+1)
        H = P-s
        assert (b+2)*s > N-3 and b-2*(k-1) > H >= 2*D*(k+1)
        exc = set()
        for j in range(k):
            m = b-2*j
            assert gcd(m,D) > 1
            exc.update(blocked_shifts(N,H,D,m))
        shifts = list(range(1+(N-1)%(2*D),H+1,2*D))
        assert len(shifts)-len(exc) >= H//(2*D)-k > 0
        print("P",P,"p",p,"u",u,"b",b,"s",s,"D",D,"k",k,
              "shifts",len(shifts),"not blocked",len(shifts)-len(exc))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    explicit_window()
    finite_tests()
    for scale,k in [(10**6,2),(10**9,3),(10**12,5)]:
        sample(scale,k)

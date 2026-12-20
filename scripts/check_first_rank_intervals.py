#!/usr/bin/env python3
"""Finite checks of the arithmetic implications in the interval and fixed-index notes.

Run with python3, without -O. No floating point tests or third-party packages.
"""
from bisect import bisect_right
from math import isqrt, prod
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("The checks require assertions (omit -O).")

limit = 1_100_000
prime = bytearray(b"\x01") * (limit + 1)
prime[0:2] = b"\x00\x00"
for d in range(2, isqrt(limit) + 1):
    if prime[d]:
        prime[d*d::d] = bytes((limit - d*d)//d + 1)
pr = [a for a in range(3, limit + 1) if prime[a]]


def division_test(a):
    assert 0 <= a <= limit**2
    if a <= limit:
        return bool(prime[a])
    if a % 2 == 0:
        return False
    for r in pr:
        if r*r > a:
            break
        if a % r == 0:
            return False
    return True


def possible(N, s, end):
    """Enumerate all r in [s,end) by dividing N, independent of b and j."""
    a = bisect_right(pr, s-1)
    for r in pr[a:bisect_right(pr, end-1)]:
        i = N % r or r
        if 3 <= i <= s and prime[i]:
            assert (N-i) % (2*r) == r
            yield i, r


def block(t, b, k, check_witness=False):
    p, P, top = pr[t-1], pr[t], pr[t+k]
    a = bisect_right(pr, (b*p+p-3)//(b+2))-1
    s0, sk, after = pr[a], pr[a-k], pr[a+1]
    assert 0 <= a-k and sk >= 3 and after <= p
    js = set(pr[a-k+1:a+2])
    js.update(j for j in range(s0-2*k+2, s0+2*k, 2) if sk < j <= p)
    rs = pr[a-k:a+1] + pr[t:t+k]
    assert p not in rs and len(rs) == 2*k+1
    for j in js:
        for r in rs:
            residue = (b*(p-r)+j-1) % r + 1
            assert residue == ((b*p+j) % r or r)
            if prime[residue]:
                return None
    for j in range(sk+2, p+1, 2):
        N = b*p+j
        if j in js:
            s, end = sk, top
        elif j > after:
            s, end = after, P
        else:
            assert not prime[j]
            s, end = p, P
        assert not list(possible(N, s, end))
        if P < 500:
            # Independent direct check via all prime indices.
            for i in pr[:bisect_right(pr, s)]:
                for r in pr[bisect_right(pr, s-1):bisect_right(pr, end-1)]:
                    assert (N-i) % r != 0
        if check_witness:
            # For the example demand an actual prime complement.
            assert any(division_test(N-i) for i in pr[:bisect_right(pr, s)])
    for j in pr[a-k+1:a+1]:
        prev = pr[bisect_right(pr, j)-2]
        if p-j <= 2*(b+2):
            assert (b+2)*prev <= b*p+j-3
        elif check_witness:
            raise AssertionError("example outside the single-jump comparison")
    return sk, s0, after, top, len(js)


def strips(t, b, groups):
    """Check every candidate (i,r) in the wider strip, including i=a."""
    p, P = pr[t-1:t+1]
    H = len(groups)
    assert b > 4*H*(H+1) and b*b > 2*H*p
    assert all((b+2*h) % prod(group) == 0
               for h, group in enumerate(groups, 1))
    lo = p-2*H*p//b
    count = forced = 0
    first = bisect_right(pr, lo-1)
    specials = set()
    for index in range(first+1, t):
        j, s = pr[index], pr[index-1]
        N = b*p+j
        for i, r in possible(N, s, P):
            h = ((N-i)//r-b)//2
            count += 1
            assert 1 <= h <= H and N == (b+2*h)*r+i
            for a in groups[h-1]:
                assert (j-2*h*p-i) % a == 0
                if (j-2*h*p) % a == 0:
                    assert i == a and (j-2*h*p-a) % (b+2*h) == 0
                    assert a not in specials
                    specials.add(a)
                    forced += 1
    return count, forced


def squares(t):
    p, P = pr[t-1:t+1]
    s = pr[bisect_right(pr, p-isqrt(p)//2-1)]
    if not (4*(p-s)**2 <= p <= 64*(p-s)**2//9):
        return 0, 0, 0
    counts = [0, 0, 0]
    for d, u in ((1, 1), (3, pow(p, -1, 3))):
        for c in range(-isqrt(isqrt(p)), isqrt(p)//2+1):
            b, rem = divmod(u*p+c, d)
            if rem or b % 2 == 0:
                continue
            end = P
            if c**4 <= p:
                end = p+isqrt(p)//2+1
            if 16*(P-p)**2 <= p and c >= 0 and (8*c*(P-p))**2 <= p:
                end = max(end, P+1)
            for j in range(p-isqrt(p)//16, p+1):
                if j % 2 == 0:
                    continue
                N = b*p+j
                assert not list(possible(N, s, end))
                counts[d//3] += 1
    for A in range(p-isqrt(isqrt(p))//4, p+1):
        if A % 2 == 0:
            continue
        for C in range(p+3, p+isqrt(p)//8+1):
            if C % 4 or (4*(p-A)*(C-A))**2 > p:
                continue
            if not prime[A-2] or not prime[C-A+2]:
                assert not list(possible(A*C//2, s, P))
                counts[2] += 1
    return counts


def fixed_index():
    # Lower bounds for logarithms by truncating 2 atanh((x-1)/(x+1)).
    kappa, c = F(5, 3), F(1, 2500)
    for gamma, per_mille in [(F(2, 5), 12), (F(1, 2), 287), (F(2, 3), 348)]:
        assert 3*gamma > kappa-F(1, 2)
        u = 1 if 3*gamma > kappa-F(1, 4) else kappa-gamma
        v = (kappa+gamma+F(1, 2))/2
        z = (v-u)/(v+u)
        lower = 2*sum(z**n/n for n in range(1, 30, 2))
        assert (lower-c)/(1-c) > F(per_mille, 1000)
        print("gamma, lower q exponent, upper, proportion >", gamma, u, v,
              F(per_mille, 1000))

    # Check the map from triples to (b,i) in complete boxes with a small p.
    # The chosen finite box widths illustrate the identity only.
    p, P = 1009, 1013
    assert pr[bisect_right(pr, p)] == P
    B, D = 103, 32
    assert (B*p)**3 >= P**5
    indices = pr[:bisect_right(pr, p)]
    for j in (1, 3, 101, p):
        pairs = set()
        for Q in range(P, P+9000, 100):
            R = 100
            first = (B+1)*p//Q+1
            last = (B+D-1)*p//(Q+R)
            for q in pr[bisect_right(pr, Q):bisect_right(pr, Q+R)]:
                for k in range(first, last+1):
                    if not k % 2:
                        continue
                    i = (j-q*k) % p or p
                    if i < 3 or not prime[i]:
                        continue
                    assert i != j
                    b, rem = divmod(q*k+i-j, p)
                    assert rem == 0 and b % 2 and B <= b < B+D
                    assert (b, i) not in pairs
                    pairs.add((b, i))
        direct = {(b, i) for b in range(B, B+D, 2) for i in indices
                  if i != j and any((b*p+j-i) % q == 0
                                    for q in pr[bisect_right(pr, P):bisect_right(pr, P+9000)])}
        assert pairs and pairs <= direct
        print("j, boxed pairs, all pairs in q range:", j, len(pairs), len(direct))


def main():
    fixed_index()
    blocks = heights = 0
    for t in range(bisect_right(pr, 50), bisect_right(pr, 499)):
        p, P = pr[t-1:t+1]
        for b in range(3, p, 2):
            if (b*p)**3 < P**5:
                continue
            for k in (1, 2, 3):
                result = block(t, b, k)
                if result:
                    blocks += 1
                    heights += (p-result[0])//2
    print("small passing blocks, even heights with multiplicity:", blocks, heights)
    t = pr.index(1_034_867)
    p, P = pr[t-1:t+1]
    for b in range(10001, 10257, 2):
        if (b*p)**3 < P**5:
            continue
        result = block(t, b, 3, True)
        if result:
            sk, s0, after, top, size = result
            assert (b*p+p)**1000 <= P**1667
            print("example P,p,b,k,sk,s0,after,top,|J|:", P,p,b,3,*result)
            print("first, last, count:", b*p+sk+2, b*p+p, (p-sk)//2)
            print("prime indices passing single jump:",
                  pr[bisect_right(pr, sk):bisect_right(pr, s0)])
            break
    else:
        raise AssertionError("no example")
    count = forced = 0
    for t in range(bisect_right(pr, 2000), bisect_right(pr, 30000), 3):
        p, P = pr[t-1:t+1]
        for b in range(3, p, 70):
            if b*b > 4*p and (b*p)**3 >= P**5:
                n, f = strips(t, b, [[5], [7]])
                count += n
                forced += f
    print("strip witnesses, cases i=a:", count, forced)
    cases = [squares(t) for t in range(bisect_right(pr, 10000),
                                        bisect_right(pr, 50000), 11)]
    print("square, third, half:", *map(sum, zip(*cases)))


if __name__ == "__main__":
    main()

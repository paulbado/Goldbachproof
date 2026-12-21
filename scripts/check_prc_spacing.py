#!/usr/bin/env python3
"""Exact constant and finite spacing checks for Sections 6 and 11.

Python 3.10+, standard library. Run without -O.
The computations check finite identities, not the analytic estimates.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, log


def log_bounds(x, terms=48):
    """Positive atanh series for log(x), x >= 1, with a geometric tail."""
    x = F(x)
    assert x >= 1
    v = (x-1)/(x+1)
    lo = 2*sum(v**(2*n+1)/(2*n+1) for n in range(terms))
    return lo, lo+2*v**(2*terms+1)/((2*terms+1)*(1-v*v))


def check_constants():
    u0, loss, sigma, xi = F('0.8282'), F('0.031'), F('0.01'), F(1,30000)
    def delta(u):
        return (7-4*u-loss)/8
    # Every expression in the following loop is affine in u.
    for u in [u0, F(1)]:
        d = delta(u)
        assert 2*(1-u) < d < u
        assert (d+1-u)/3 < 1
        assert u-F(2,3)-d < 0
        assert 3*xi + sigma + (8*d-7+4*u)/3 == -F(7,30000)
        assert 2*xi + sigma + 2*d-1 < -F(1,100)
    assert u0-(1+F(2,3)-sigma)/2 == -F(1,7500)
    assert F(2,3)-sigma == F(197,300)
    u, v = (4*a for a in log_bounds(delta(u0)/delta(1)))
    assert F('0.83279664') < u < v < F('0.83279665')
    margin = F('0.997')*F(5,3)-u0-F('0.83280')
    assert margin == F(1,1500)
    print("Tail integral in (0.83279664, 0.83279665), rounded margin", margin)
    # Fixed-height variance bounds.
    assert (31-38*F('0.7285'))**2 > 11 and 31-38*F('0.7285') > 0
    x = F(3,8)
    z = 3*x/4-F('0.195')
    assert z > 0 and z**2 > x*(1-x)/32
    # Pair term for a=3/8. Integrate the series for -log(1-t).
    a, b, n = F(3,8), F(5,8), 50
    l0, l1 = log_bounds(1/a)
    r0, r1 = log_bounds(b/a)
    g = sum((b**k-a**k)/(k*k) for k in range(1,n+1))
    tail = b**(n+1)/((n+1)**2*(1-b))
    problo = l0-(l1*r1-g)/2
    probhi = l1-(l0*r0-g-tail)/2
    assert F('0.9046278063') < problo < probhi < F('0.9046278064')
    print("Fixed-height constants > 0.7285 and in (0.9046278063, 0.9046278064)")


def primes(n):
    table = bytearray([1])*(n+1)
    table[:2] = bytes(2)
    for p in range(2, isqrt(n)+1):
        if table[p]:
            table[p*p::p] = bytes(1+(n-p*p)//p)
    return [a for a in range(3, n+1) if table[a]]


def integer_root(n, k):
    a, b = 0, n+1
    while b-a > 1:
        m = (a+b)//2
        if m**k <= n:
            a = m
        else:
            b = m
    return a


def block(n):
    return 1 << (n.bit_length()-1)


def spacing_instance(P, Q):
    """Test the encoding on the actual prime and modulus samples in a segment.

    Include every modulus admitting the required split. Bucket by exact
    rational torus coordinates. We also test translated grids to vary
    boundary cases. The analytic bound applies to arbitrary box centres.
    """
    ps = primes(2*P)
    p = max(a for a in ps if a < P)
    assert P in ps
    qs = [q for q in ps if Q < q <= 2*Q and q != p]
    # D^8000 Q^4000 = P^6969, S^3 = D/W^2, R^3 = (D W)^2.
    # Floating point selects initial guesses only; check integer cutoffs below.
    D0 = (P**0.871125)/Q**0.5
    while True:
        D = int(D0)
        left, target = D**8000*Q**4000, P**6969
        if left > target:
            D0 -= 1
        elif (D+1)**8000*Q**4000 <= target:
            D0 += 1
        else:
            break
    B = integer_root(P*P, 3)
    # Use S' <= actual S, R' <= actual R to get an admissible sample.
    Scap = integer_root((D*Q**2)//P**2,3)
    Rcap = integer_root((D*P)**2//Q**2,3)
    split = {}
    for r in range(1,Rcap+1):
        for s in range(1,Scap+1):
            if r*s <= D:
                split.setdefault(r*s,(r,s))
    count = repeated = encoded = 0
    for j in sorted({1,3,5, p//4 | 1, p//2 | 1,p-2}):
        for shift in [0,1]:
            refs, seen, codes, slopes = {}, set(), {}, defaultdict(list)
            for d,(r,s) in split.items():
                low = block(d)
                T = max(1,(low*Q+P-1)//P)
                for q in qs:
                    assert q > d
                    a = pow(d,-1,q)
                    m = (d*a-1)//q
                    assert d*a-1 == m*q and (m*q+1)%d == 0
                    # Coordinates lifted to the cells [k+shift/2,k+1+shift/2).
                    lifts = []
                    for multiplier,scale in [(p,B*T),(j,T)]:
                        whole, residue = divmod(multiplier*a,q)
                        cell = (2*residue*scale-shift*q)//(2*q)
                        lifts.append((cell,multiplier*m-whole*d))
                    (cell1,x),(cell2,y) = lifts
                    assert (j*x-p*y)%d == 0 and gcd(x,d)==1
                    assert d*(2*cell1+shift)*q <= 2*B*T*(q*x+p) < d*(2*cell1+shift+2)*q
                    key = (low,cell1,cell2,block(s))
                    slopes[(low,cell1,d,x)].append(q)
                    count += 1
                    if (key,d,x,y) in seen:
                        repeated += 1
                        continue
                    seen.add((key,d,x,y))
                    if (key,r) not in refs:
                        refs[(key,r)] = s,x,y
                        continue
                    s0,x0,y0 = refs[(key,r)]
                    u,v = s0*x-s*x0, s0*y-s*y0
                    k = j*u-p*v
                    assert (u,v)!=(0,0)
                    assert k and k%r==0 and abs(u)<p
                    assert max(abs(u),abs(v))*Q <= 8*Scap*P
                    assert (s*x0+u)%s0==0 and gcd(x0,s0)==1
                    assert (key,r,u,v) not in codes
                    codes[key,r,u,v]=(s,x,y)
                    encoded += 1
            for (low,cell1,d,x),qq in slopes.items():
                T = max(1,(low*Q+P-1)//P)
                assert all((q-qq[0])%d==0 for q in qq)
                assert (max(qq)-min(qq))*p*B*T <= 4*d*Q*Q
    print(f"P={P}, Q={Q}: {count} samples, {encoded} nonzero vectors, "
          f"{repeated} repeated triples")
    return count, encoded, repeated



def direct_counts(P):
    """Enumerate the witnesses in several progressions and at 3p+3."""
    indices = primes(P)
    p = indices[-2]
    assert indices[-1] == P
    B = 1+integer_root(P*P,3)
    top = (2*B+1)*P
    largest = [0]*(top+1)
    for q in [2]+primes(top):
        for n in range(q,top+1,q):
            largest[n] = q
    rows = []
    for j in (1,3,5,9,p-2,p):
        for b in range(B | 1, 2*B+1, 2):
            N = b*p+j
            if N**3 < P**5 or N > P**2:
                continue
            big = [largest[N-i] for i in indices if i != j and i <= p
                   and largest[N-i] > P]
            assert len(big) == len(set(big))
            rows.append(len(big))
    assert min(rows) > 0.003*P/log(P)
    N = 3*p+3
    assert largest[N-3] == p
    for i in indices[1:]:
        n = N-i
        assert gcd(n,6) == 1
        assert largest[n] == n or 5*largest[n] <= n
        assert (largest[n] > P) == (largest[n] == n)
    print(f"P={P}, p={p}: {len(rows)} heights, minimum H_j(b)={min(rows)}, "
          "3p+3 equivalence checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_constants()
    samples = [(1009,512), (5003,2502), (10009,3200),
               (20011,5003), (20011,19000), (65537,16385)]
    results = [spacing_instance(P,Q) for P,Q in samples]
    assert sum(r[1] for r in results) > 0
    assert sum(r[2] for r in results) > 0
    for P in (503,1009,2003):
        direct_counts(P)
    print("All finite checks passed.")

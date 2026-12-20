"""Exact checks of the exponents, Selberg square and finite CRT identities.

Python 3.11+, standard library. The finite model rounds logarithms and
uses a fixed crossing threshold for illustration. It proves no asymptotic bound.
"""
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations
from math import prod, isqrt, gcd, lcm

if not __debug__:
    raise RuntimeError("Enable assertions")


def primes(n):
    return [p for p in range(2, n+1) if all(p % d for d in range(2, isqrt(p)+1))]


def powers():
    v, z, j = F(996,1000), F(11,100), F(23,100)
    d = 2*z
    errors = [1+d-j, (j+2-v+3*d)/2, F(3,2)-F(5,6)+3*d/2, 1-v+d]
    assert max(errors) == F(299,300) < 1
    assert 2*(1-v)/z**2 == F(80,121) < F(2,3)
    assert v-1+F(3,1000) < 0 and 2*v-2+F(7,1000) < 0
    assert F(11,25) < (F(2,3)-F(33,10000))**2
    print("error exponents", *errors, "terminal cost", 2*(1-v)/z**2)


def selberg(Z=25):
    ps = primes(Z)
    f = lambda d: [p for p in ps if not d % p]
    ds = [d for d in range(1,Z+1) if prod(f(d)) == d]
    mu = lambda d: (-1)**len(f(d))
    g = lambda d: prod((F(2*p-1,p*p) for p in f(d)), start=F(1))
    h = lambda d: prod((F(2*p-1,(p-1)**2) for p in f(d)), start=F(1))
    G = sum(h(d) for d in ds)
    lam = {d: mu(d)*sum(h(k) for k in ds if k % d == 0)/(G*g(d)) for d in ds}
    assert lam[1] == 1 and all(abs(x) <= 1 for x in lam.values())
    assert sum(lam[a]*lam[b]*g(lcm(a,b)) for a in ds for b in ds) == 1/G
    assert G >= sum(F(1, i*j) for i in range(1,Z+1) for j in range(1,Z//i+1))
    for N in (30, 1024, 5002):
        for d in ds:
            hits = sum(a*(N-a*c) % d == 0 for a in range(d) for c in range(d))
            assert hits == d*d*g(d)
    print("Selberg identities and local densities passed")


def model(P):
    I = primes(P)[1:]
    qs = [q for q in I if q*q > P]
    scale = 10**6
    w = {q: int(Decimal(q).ln()*scale) for q in qs}
    D = prod(qs)
    unit = D*P*scale
    # y(q,ell) scaled by unit has exactly two integral values.
    y0 = {q: -w[q]*(D//q) for q in qs}
    y1 = {q: y0[q]+w[q]*D for q in qs}
    values = {}
    for q in qs:
        c = [0]*q
        for i in I:
            c[i % q] += 1
        values[q] = [len(I)*y0[q] + count*w[q]*D for count in c]
    # Choose a small deterministic set for testing the finite identities.
    starts = [n for n in range(P*P, 0, -1) if n % 2 == 0 and n**3 >= P**5][:96]
    hits = {}
    for n in starts:
        s = 0
        for q in qs:
            if q**250 > P**249:
                break
            s += values[q][n%q]
            if s*50 >= unit:
                hits[n] = q
                break
    # A later crossing must check earlier crossings, including ties.
    keep = {n: [q for q in qs if q > t and
                all((n-k) % q for k,u in hits.items() if k != n and u <= t)]
            for n,t in hits.items()}
    columns = {q: {} for q in qs}
    square = diag = pairs = expanded = same_index = cross = 0
    for n, retained in keep.items():
        rows = {}
        for q in retained:
            a = n % q
            assert a not in columns[q]
            columns[q][a] = n
            rows[q] = [y1[q] if (n-i) % q == 0 else y0[q] for i in I]
            assert sum(rows[q]) == values[q][a]
        square += sum(values[q][n%q] for q in retained)**2
        diag += sum(values[q][n%q]**2 for q in retained)
        for q,r in combinations(retained,2):
            pairs += 2*values[q][n%q]*values[r][n%r]
            # First remove the terms q | n-j or r | n-i, then i=j.
            x, y = rows[q], rows[r]
            xx = [a if (n-i) % r else 0 for a,i in zip(x,I)]
            yy = [a if (n-i) % q else 0 for a,i in zip(y,I)]
            cross += 2*(sum(x)*sum(y)-sum(xx)*sum(yy))
            eq = sum(a*b for a,b in zip(xx,yy))
            same_index += 2*eq
            expanded += 2*(sum(xx)*sum(yy)-eq)
    crt = 0
    for q,r in combinations(qs,2):
        left, right = columns[q], columns[r]
        assert q*r > P
        matches = [(a,n % r,n) for a,n in left.items() if right.get(n % r) == n]
        assert len(matches) == len({b for a,b,n in matches})
        for a,b,n in matches:
            z = a + q*((b-a)*pow(q,-1,r) % r)
            assert z == n % (q*r)
            crt += 2*values[q][a]*values[r][b]
    assert pairs == crt == square-diag == expanded+same_index+cross
    assert hits and pairs and diag and expanded
    tested = sum(sum(q > u for q in qs) for u in hits.values())
    deleted = tested - sum(map(len,keep.values()))
    assert deleted > 0
    print("P",P,"crossings",len(hits),"colliding entries deleted",deleted,
          "ordered sum",round(pairs/(unit*unit),8))


if __name__ == "__main__":
    powers()
    selberg()
    for p in (127,257,509):
        model(p)

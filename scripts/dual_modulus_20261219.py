"""Affine margins and finite period/gcd checks for dual-modulus.md.

Everything except printing uses integers or rational arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def solve(rows):
    # Solve an affine system whose initial column is the constant term.
    a = [[*r[1:], -r[0]] for r in rows]
    n = len(a)
    for j in range(n):
        i = next((i for i in range(j, n) if a[i][j]), None)
        if i is None:
            return None
        a[i], a[j] = a[j], a[i]
        a[j] = [y / a[j][j] for y in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return tuple(r[-1] for r in a)


def vertices(dim, slacks):
    # A bounded polytope. Every vertex has dim independent tight constraints.
    origin = [F(0)]*dim
    zero = slacks(*origin)
    columns = [zero]
    for i in range(dim):
        v = origin.copy()
        v[i] = F(1)
        columns.append([y-x for x, y in zip(zero, slacks(*v))])
    result = set()
    for rows in combinations(list(zip(*columns)), dim):
        point = solve(rows)
        if point is not None and min(slacks(*point)) >= 0:
            result.add(point)
    assert result
    return result


def limits(K, t, s):
    return [(K+1-3*t-s)/18, (2*K+2-5*t-2*s)/66,
            (K-1)/24, (5*K-1-8*t+s)/66]


def region(K, t, s, delta):
    return [K-F(5, 3), 2-K, t-F(1, 2), 1-t, s, 1-t-s,
            delta, *(v-delta for v in limits(K, t, s))]


V = vertices(4, region)
for K, t, s, delta in V:
    d = (5-K-2*t+s)/6+delta
    h, r, x = d+t-1, d-s, 3*delta
    j = K-2*t+h+r
    assert j == (2*K+2-5*t-2*s)/3+2*delta
    assert d <= (57-9*K-27*t+9*s)/66 <= (22-3*K-12*t)/22 <= t
    assert K-t-2*d+s == (4*K-t-5)/3+2*s/3-2*delta >= F(5, 36)
    assert j-r >= 4*x
    assert 2*j-2*r-s-6*x == (5*K-1-8*t-2*s)/3-16*delta
    assert 2*j-2*r-s-(j-t+8*x) == K-1-24*delta >= 0
    assert 3*j-t >= 14*x
    assert j >= 8*x
    assert 2*h+(j-t)/2 == x
print('interpolated region vertices:', len(V))

# Endpoints are included when checking the closures.
for cap in [F(1), F(78, 100)]:
    W = vertices(2, lambda K,t: [K-F(5,3), 2-K, t-3*K/10, K/2-t, cap-t])
    for K, t in W:
        s = 1-t
        a,b,c,e = limits(K,t,s)
        assert (a,b,c) == ((K-2*t)/18, (2*K-3*t)/66, (K-1)/24)
        assert e-a == (4*K-5*t)/198 > 0
        for delta,bound in zip([a,b,c], [(7*t-2*K)/18, (10*t-3*K)/22,
                                        (12*t-3*K-1)/24]):
            assert (6-K-3*t)/6+delta+t-1 == bound >= 0
        assert (5*K-1-8*t-2*s)/3-16*a == (7*K-9-2*t)/9 >= F(1,9)
        if cap == F(78,100):
            assert (7*K-9-2*t)/9 >= F(122,1000)
    print('full split vertices, cap', cap, ':',len(W))

for K,t in vertices(2, lambda K,t: [K-F(5,3), 2-K, t-F(1,2), (K+1)/3-t]):
    assert min(limits(K,t,F(0))) >= 0
for t in (F(3,5), F(78,100), F(4,5)):
    K = F(5,3)
    print('K=5/3, t=', t)
    for s in (F(0),1-t):
        delta = min(limits(K,t,s))
        base = (5-K-2*t+s)/6
        print(' split',s, 'combined level', max(1-t,base+delta), 'gain over old', float(max(1-t,base+delta)-max(1-t,base)))

count = 0
for n,g,u,v,b in product(range(1,9), repeat=5):
    if gcd(u,v)!=1:
        continue
    for h1,h2 in [(1,2),(-3,5),(4,-6)]:
        k = h1*v-h2*u
        if not k:
            continue
        m = g*u*v*b
        assert gcd(k,u)==gcd(h1,u) and gcd(k,v)==gcd(h2,v)
        assert gcd(n*k,m) <= g*gcd(n,u)*gcd(n,v)*gcd(h1,u)*gcd(h2,v)*gcd(n*k,b)
        count+=1
print('gcd checks:',count)

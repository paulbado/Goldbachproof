"""Finite exact diagnostics for compatible K_{d,k} and local-root budgets.
No assertion of an actual high-pair realization or asymptotic proof from tests.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod, comb, floor, log
from random import Random

rng = Random(202612311004)

# Bound (4), using integer powers, and edge-disjoint greedy packing.
def grids(E, left, right, conflict, d):
    for S in combinations(left, d):
        if any(conflict(i, j) for i, j in combinations(S, 2)):
            continue
        cols = tuple(v for v in right if all((u, v) in E for u in S))
        yield S, cols

graph_checks = 0
packed_rects = 0
for _ in range(1200):
    L, M = rng.randint(1, 12), rng.randint(1, 10)
    left, right = tuple(range(L)), tuple(range(M))
    d, k = rng.randint(2, 5), rng.randint(2, 5)
    C = {frozenset((a, b)) for a, b in combinations(left, 2) if rng.random() < rng.random() * .6}
    conflict = lambda a, b: frozenset((a, b)) in C
    B = max(sum(conflict(a, b) for b in left if a != b) + 1 for a in left)
    E = {(u, v) for u in left for v in right if rng.random() < .65}
    E0 = E.copy(); removed = set()
    while True:
        possible = next(((S, U[:k]) for S, U in grids(E, left, right, conflict, d) if len(U) >= k), None)
        if possible is None:
            break
        S, U = possible
        rect = {(u, v) for u in S for v in U}
        assert len(rect) == d*k and rect <= E and not removed & rect
        assert not any(conflict(a, b) for a, b in combinations(S, 2))
        E -= rect; removed |= rect
        packed_rects += 1
    assert E0 == removed | E and not removed & E
    # Rearranged (4): no real-root rounding.
    assert max(0, len(E) - (d-1)*B*M)**d <= (k-1)*L**d*M**(d-1)
    # Exact ordered tuple lower bound for every remaining column.
    for v in right:
        S = [u for u in left if (u,v) in E]
        actual = sum(not any(conflict(a,b) for a,b in combinations(U,2)) for U in combinations(S,d))
        assert actual*prod(range(1,d+1)) >= max(0,len(S)-(d-1)*B)**d
    graph_checks += 1

# Width-2H conflict counting: every B != A yields a nonzero difference.
def divisors(n):
    low = [g for g in range(1,isqrt(n)+1) if n % g == 0]
    return set(low + [n//g for g in low])
def primes_upto(n):
    ps=[]
    for a in range(2,n+1):
        if all(a%p for p in ps if p*p<=a):
            ps.append(a)
    return ps

conf_checks = 0
ps = primes_upto(10000)
for _ in range(1200):
    a = rng.randint(1,30000)
    H = rng.randint(1,90)
    lo = max(1, a-rng.randint(0,2*H))
    hi = lo+2*H
    if not lo <= a <= hi:
        continue
    D, Z = rng.randint(2,50), rng.randint(2,50)
    PP = [p for p in ps if p>Z and a%p==0]
    DD = [g for g in divisors(a) if g>=D]
    badp = sum(any(b%p==0 for p in PP) for b in range(lo,hi+1) if b!=a)
    badg = sum(gcd(a,b)>=D for b in range(lo,hi+1) if b!=a)
    assert badp <= 4*H*sum((F(1,p) for p in PP), F(0))
    assert badg <= 4*H*sum((F(1,g) for g in DD), F(0))
    conf_checks += 1

# Exact root-count and missing-root budget for prime moduli.
root_checks = 0
for _ in range(250):
    N = rng.randrange(2,1000,2)
    d = rng.randint(2,12)
    A = tuple(rng.sample([a for a in range(1,400) if gcd(a,N)==1],d))
    for p in ps[:80]:
        roots = sum((r*prod(N-a*r for a in A))%p==0 for r in range(p))
        if N%p == 0:
            assert roots == 1
        else:
            assert roots == 1+len({a%p for a in A if a%p})
            missing = d+1-roots
            collision_bound = sum(a%p==0 for a in A)+sum((a-b)%p==0 for a,b in combinations(A,2))
            assert 0 <= missing <= collision_bound
        root_checks+=1

# Abstract clustered coefficients: coprimality, admissibility, root collapse.
cluster_checks=0
for y in range(7,121):
    PP = [p for p in ps if p<=y]
    M0 = prod(PP)
    assert M0 <= 4**(2*y)
    d = min(25,y//2)
    A0=(rng.randint(1,10000)*M0)+1
    A = [A0+i*M0 for i in range(d)]
    N = 2**rng.randint(5,100)
    assert all(gcd(a,b)==1 for a,b in combinations(A,2))
    assert all(gcd(a,N)==1 for a in A)
    for p in ps[:80]:
        nu = 1 if N%p==0 else 1+len({a%p for a in A if a%p})
        assert nu<p
        if p<=y: assert nu <= 2
        cluster_checks+=1

# Rational exponents, and explicit finite-threshold inequality monotonicity
# (the latter verified analytically in note). For T test only diagnostic logs.
assert F(14925,20000)-F(1,1000)>F(745,1000)
assert F(168,100)-F(745,1000)==F(935,1000)
assert 1+F(745,1000)-F(168,100)==F(65,1000)
assert F(168,100)-F(14925,10000)==F(1875,10000)
for T in [10000,20000,10**5,10**6,10**12,10**100]:
    L=log(T)
    d=floor(T/(100*L))
    assert d>=10 and log(T)<=.005*T
    assert 3*d+d*(d-1)/2 <= d*d
    assert ((-.035*T+L)/d) <= -3*L
    assert (4/3)+8*(L/T**34 if T < 10**8 else 0) <=2
print(f"graph and packing cases: {graph_checks}, compatible rectangles removed: {packed_rects}")
print(f"arithmetic conflict cases: {conf_checks}, exact root cases: {root_checks}, abstract cluster cases: {cluster_checks}")
print("PASS: no finite counterexamples to tested identities/bounds; these are diagnostics, not proof")

# Uniform large-sieve divisor-sum bound (6): the elementary inequalities
# used for x=2(d+1), sigma=1/log T, on a range of T.
for T in [10000,20000,10**5,10**6,10**12,10**100]:
    lam=log(T); d=floor(T/(100*lam)); u=log(2*(d+1))
    assert u/lam >= .25
    assert 3/u + 12/log(2)<20
    assert 46*(d+1)<=T/lam
    assert 2*(d+1)+1 <= 2*T/lam
print("PASS: explicit uniform divisor-sum constant checks")

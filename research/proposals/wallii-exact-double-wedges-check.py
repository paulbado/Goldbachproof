"""Exact certificate and finite diagnostics; not a proof of an infinite claim.
Requires sympy for finite factorization checks. Standard library for certificate.
"""
from fractions import Fraction
from collections import Counter, defaultdict
from math import log, comb, prod, isqrt, ceil
from random import Random
from sympy import primerange, factorint

s = sum(10**12 // (i*j) for i in range(301,601)
        for j in range(301,601) if i+j <= 1000)
assert s == 407848111127
bound = Fraction(s, 2*10**12) - Fraction(2,972)
assert bound > Fraction(1,5)
exact_bound = Fraction(s,2*10**12)-Fraction(3,972)
assert exact_bound > Fraction(1,5)
print('exact double lower certificate:', exact_bound, float(exact_bound))
print("C2-2C3 lower certificate:", bound, float(bound))

rng = Random(20270101)
for P in [509,1009,2003,5003]:
    ps = list(primerange(3,P+1))
    U = int(P/log(P))
    X = ceil(P**(5/3))
    stats = [0,0,0,0]
    for _ in range(35):
        N = 2*rng.randrange((X+1)//2,X)
        fac = {i:factorint(N-i) for i in ps}
        C = Counter(p**a for f in fac.values() for p,e in f.items()
                    for a in range(1,e+1))
        D = {i for i,f in fac.items() if all(C[p**e]>=2 for p,e in f.items())}
        band = {i:[p for p in f if 2*p*p>P and p<=U] for i,f in fac.items()}
        G = {i for i,f in fac.items() if len(band[i])==2
             and all(f[p]==1 for p in band[i])}
        if 4*X<=P*U:
            assert all(max(p**fac[i][p] for p in fac[i])<=U for i in G)
        Gd = G&D
        owners = defaultdict(list)
        for i in Gd:
            for q in band[i]:
                owners[q].append(i)
        good = [i for i in Gd if all(len(owners[q])>=2 for q in band[i])]
        assert len(Gd)-len(good)<=len(owners)
        wedges = []
        for i in good:
            q,r = band[i][:2]
            j = owners[q][(owners[q].index(i)+1)%len(owners[q])]
            k = owners[r][(owners[r].index(i)+1)%len(owners[r])]
            assert len({i,j,k})==3 and all(v in D for v in [i,j,k])
            wedges.append((i,j,k))
        used = set()
        disj = 0
        for w in wedges:
            if not used.intersection(w):
                used.update(w)
                disj += 1
        assert 7*disj>=len(good)
        assert sum(comb(len(qs),2)-3*comb(len(qs),3) for qs in band.values()) == sum(len(qs)==2 for qs in band.values())
        assert sum(comb(len(qs),2)-2*comb(len(qs),3) for qs in band.values()) == sum(len(qs)>=2 for qs in band.values())
        stats = [x+y for x,y in zip(stats,[len(G),len(Gd),len(good),disj])]
    print(P,len(ps),U,stats,"fraction internal",stats[2]/(35*len(ps)))

rng = Random(20270101)
rowtests = cuttests = 0
for P in (101,251,509,1009,2003):
    I = list(primerange(3,P+1))
    y = isqrt((P-3)//2)
    for _ in range(40):
        N = 2*rng.randrange(P,int(P**1.8)//2)
        F = {i:factorint(N-i) for i in I}
        power = Counter(p**a for f in F.values() for p,e in f.items()
                        for a in range(1,e+1))
        for i,f in F.items():
            if any(p>=P for p in f) or not all(power[p**e]>=2 for p,e in f.items()):
                continue
            rowtests += 1
            lo = prod(p**e for p,e in f.items() if p<=y)
            if lo*max(2,i-3,P-i)>=2*(N-i):
                continue
            cuttests += 1
            Q = [p for p in f if p>y]
            assert len(Q)>=2 and all(f[p]==1 for p in Q)
            q,r = Q[:2]
            j = next(j for j in I if j!=i and (N-j)%q==0)
            k = next(j for j in I if j!=i and (N-j)%r==0)
            assert j!=k
print("local row and cut tests:",rowtests,cuttests)

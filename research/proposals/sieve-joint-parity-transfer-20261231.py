#!/usr/bin/env python3
"""Exact arithmetic certificate and finite tests for high-group joint parity sieve."""
from fractions import Fraction as F
from math import gcd, lcm
from random import Random
from bisect import bisect_right


def area_upper(D=2400, scale=10**15):
    # u > 9/16; u < t <= 1; 597/400 < u+t <= 5039/3000.
    # Every intersecting mesh cell is counted, even along the diagonal.
    total = cells = 0
    for i in range((9*D)//16, D):
        if 16*(i+1) <= 9*D:
            continue
        for j in range(i, D):
            if 400*(i+j+2) <= 597*D:
                continue
            if 3000*(i+j) > 5039*D:
                continue
            total += (scale+i*j-1)//(i*j)
            cells += 1
    assert F(total, scale) < F(3, 50)
    return cells, F(total, scale)


def iroot(n, e):
    lo, hi = 0, 1 << ((n.bit_length()+e-1)//e)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**e <= n:
            lo = mid
        else:
            hi = mid
    if hi**e <= n:
        lo = hi
    return lo


def smallest_factors(P):
    spf = list(range(P+1))
    for p in range(2, P+1):
        if spf[p] == p:
            for n in range(p*p, P+1, p):
                if spf[n] == n:
                    spf[n] = p
    return spf


def mobphi(n, spf):
    mu, phi, om = 1, n, 0
    while n > 1:
        p = spf[n]
        n //= p
        mu = -mu
        om += 1
        phi = phi//p*(p-1)
        if n % p == 0:
            mu = 0
            while n % p == 0:
                n //= p
    return mu, phi, om


def selberg(P, spf):
    z = iroot(P**9, 40)
    g = [F(0)] + [F(mobphi(n, spf)[0]**2, mobphi(n, spf)[1])
                   for n in range(1, z+1)]
    G = sum(g)
    coeff = {}
    for d in range(1, z+1):
        mu, phi, om = mobphi(d, spf)
        if mu:
            coeff[d] = F(mu*d, phi)*sum(g[n] for n in range(1, z//d+1)
                                        if gcd(n, d) == 1)/G
    assert coeff[1] == 1
    assert all(abs(a) <= 1 for a in coeff.values())
    c = {}
    for d, a in coeff.items():
        for e, b in coeff.items():
            k = lcm(d,e)
            c[k] = c.get(k, F(0)) + a*b
    assert all(abs(w) <= 3**mobphi(k, spf)[2] for k, w in c.items())
    assert sum((w/k for k,w in c.items()), F(0)) == 1/G
    return z,G,coeff,c


def tests(P, repeats=22):
    rng = Random(P)
    spf = smallest_factors(P)
    pp = [p for p in range(2, P+1) if spf[p] == p]
    qmin = iroot(P**9, 16)+1
    mmin = iroot(P**597,400)+1
    nlo = iroot(P**5,3)
    if nlo**3 < P**5:
        nlo += 1
    nlo += nlo % 2
    nhi = iroot(P**42,25)
    nhi -= nhi%2
    maxprod = iroot((nhi**3000)//P,3000)
    prods = sorted(q*r for i,q in enumerate(pp) if q>=qmin
                   for r in pp[i+1:] if mmin<=q*r<=maxprod)
    assert len(set(prods)) == len(prods)
    z,G,coeff,c = selberg(P, spf)
    pref = [F(0)]
    for n in prods:
        pref.append(pref[-1]+F(1,n))
    li = [0,1]
    for n in range(2,P+1):
        li.append(-li[n//spf[n]])
    W = [F(0)] + [sum((a for d,a in coeff.items() if n%d==0),F(0))**2
                   for n in range(1,P+1)]
    assert all(W[p]==1 and li[p]==-1 for p in pp if p>z)
    outcomes=[]
    for N in [nlo,nhi] + [rng.randrange(nlo//2,nhi//2+1)*2 for _ in range(repeats)]:
        k = bisect_right(prods, iroot((N**3000)//P,3000))
        labels = [N%a for a in prods[:k] if 1<=N%a<=P]
        assert len(set(labels)) == len(labels)
        M = pref[k]
        A={d:sum(l%d==0 for l in labels) for d in c}
        B={d:sum(li[l] for l in labels if l%d==0) for d in c}
        E=sum(c[d]*(A[d]-F(P,d)*M) for d in c)
        S=sum(c[d]*B[d] for d in c)
        T=sum(W[l] for l in labels)
        assert T==P*M/G+E
        assert S==sum(li[l]*W[l] for l in labels)
        J=sum(l>=3 and spf[l]==l for l in labels)
        assert J<=z+(P*M/G+E-S)/2
        outcomes.append((N,len(labels),J))
    # Prefix decomposition within a binary tree: exact index partition.
    for k in range(len(prods)+1):
        blocks=[]
        start=0
        for bit in range(k.bit_length()-1,-1,-1):
            if k>>bit & 1:
                blocks.extend(range(start,start+(1<<bit)))
                start+=1<<bit
        assert blocks==list(range(k))
    return len(prods),z,len(outcomes),max(x[2] for x in outcomes)


if __name__ == "__main__":
    cells, bound = area_upper()
    print("cells",cells,"rational upper area",bound,"decimal",float(bound))
    limit = F(3,50)/F(9,20)+F(3,200)
    assert limit==F(89,600)<F(149,1000)
    print("conditional limsup",limit,float(limit),"slack",F(149,1000)-limit)
    for P in (101,503,1009,2003):
        print("P, products, z, heights, max J",P,*tests(P))
    print("all finite identities passed")

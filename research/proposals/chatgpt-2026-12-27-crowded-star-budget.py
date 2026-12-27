"""Exact scalar certificate and finite arithmetic checks; no analytic input tested."""
from fractions import Fraction as F
from math import isqrt, log
from collections import Counter
from random import Random

# Monotone upper Riemann certificate for the SINGLE-row inverse-budget cost.
h=F(37,40); K=F(1672,1000); n=1000
for name, A, B, r, R, c, threshold in [
 ("H++",5-K,2,F(3165,10000),F(321,1000),F(12,1000),F(2733,10000)),
 ("F",6-K,3,F(3176,10000),F(322,1000),F(1215,100000),F(2763,10000))]:
    assert F(5,3)+(R-r)/F(97,100)<K
    M=F(5,3)*(1-R)-F(1,2)
    width=(1-h)/n
    integ=sum(width*(1/h-1/(h+i*width))*12/(A-B*(h+i*width)) for i in range(1,n+1))
    certified=((1/h-1)*M-integ)/2
    assert certified>c
    # Exact bound log 2 < .693148 by positive atanh series + tail.
    assert 4*F(2645,10000)**3/F(693148,10**6)**2>F(1540,10000)
    z=F(1,3)
    lg=2*sum(z**(2*i+1)/F(2*i+1) for i in range(15))+2*z**31/(31*(1-z*z))
    assert lg<F(693148,10**6)
    assert 4*r**3/(F(693148,10**6)-c)**2>threshold
    assert 4*R**3/F(693148,10**6)**2>threshold
    print(name,"single inverse-cost lower",float(certified),"star lower",float(4*r**3/(F(693148,10**6)-c)**2))

def spf(n):
    a=list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if a[p]==p:
            for j in range(p*p,n+1,p):
                if a[j]==j:a[j]=p
    return a
def factor(x, a):
    f={}
    while x>1:
        p=a[x]; f[p]=f.get(p,0)+1; x//=p
    return f

rng=Random(7211)
checked=0
for P in (101,503,1009,2003):
    lo=int(P**(5/3))+2; hi=int(P**(12/7))-2
    a=spf(hi)
    labels=[p for p in range(3,P+1,2) if a[p]==p]; m=len(labels)
    maximum=0.; maxdata=None
    for N in rng.sample(range(lo+(lo%2),hi,2),min(160,len(range(lo+(lo%2),hi,2)))):
        rows=[factor(N-p,a) for p in labels]
        counts=Counter(q for row in rows for q in row)
        powers=Counter((q,j) for row in rows for q,v in row.items() for j in range(1,v+1))
        ds=[all(powers[q,v]>=2 for q,v in row.items()) for row in rows]
        pairs=[]; num=0; full=0
        for d,row in zip(ds,rows):
            qs=sorted(q for q in row if q*q>P and q<=P)
            for i,q in enumerate(qs):
                for r in qs[i+1:]:
                    val=q*r*(counts[q]-1)*(counts[r]-1)
                    full+=val
                    if d:num+=val
            if d and len(qs)>=2:
                assert all(row[q]==1 for q in qs)
                pairs.append(tuple(qs[:2]))
        if pairs:
            nsel=Counter(q for pair in pairs for q in pair)
            B0=sum(F(nq,q*(counts[q]-1)) for q,nq in nsel.items())
            assert F(num,m**3)*B0**2 >= 4*F(len(pairs),m)**3
            assert all(q*r>P for q,r in pairs)
        if full/m**3>maximum:
            maximum=full/m**3;maxdata=(N,len(pairs),sum(any(q>P for q in row) for row in rows))
        if P==101 and checked<20:
            # Independently enumerate the difference/CRT triplets, without factoring N-label.
            lc=0
            for ell in labels:
                for ell1 in labels:
                    if ell1==ell:continue
                    qs=[q for q in factor(abs(ell1-ell),a) if q*q>P]
                    for ell2 in labels:
                        if ell2 in (ell,ell1):continue
                        rs=[q for q in factor(abs(ell2-ell),a) if q*q>P]
                        for q in qs:
                            for r in rs:
                                if q<r and (N-ell)%(q*r)==0:lc+=q*r
            assert lc==full
        checked+=1
    print(P,"max all-row score",maximum,"(N, D23, witnesses)",maxdata)
print("finite heights checked",checked)

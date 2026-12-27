from math import gcd, comb, log
from fractions import Fraction
from collections import Counter
LIM=600_000
spf=list(range(LIM+1))
for p in range(2,int(LIM**.5)+1):
    if spf[p]==p:
        for v in range(p*p,LIM+1,p):
            if spf[v]==v: spf[v]=p
pr=[i for i in range(2,LIM+1) if spf[i]==i]
def factors(n):
    f=[]
    while n>1:
        p=spf[n]; f.append(p); n//=p
    return f
def g(N,m,p):
    if p==m: return Fraction(2,m)
    return Fraction(0 if N%p==0 else 1 if (m-1)%p==0 else 2,p-1)
nr=0
for N in range(10,300,2):
    for m in (3,5,7,11,13):
        if N%m==0 or (N%3 and m%3==2): continue
        for p in (2,3,5,7,11,13,17,19,23,29,31):
            mod=m*p
            allowed=[l for l in range(mod) if l%m==N%m and gcd(l,mod)==1]
            bad=[l for l in allowed if ((N-l)//m)%p==0 or (N-(N-l)//m)%p==0]
            assert Fraction(len(bad),len(allowed))==g(N,m,p),(N,m,p)
            nr+=1
hist=Counter(); row_count=0; Ns=0
for N in range(50_000,600_001,20):
    m=3
    if N%m==0: continue
    H=int(N/log(N)**3)
    vals=[]
    for ell in pr:
        if ell>H: break
        if 2*ell<=H or ell%m!=N%m: continue
        q=(N-ell)//m; r=N-q
        fq,fr=factors(q),factors(r)
        fs=[ell]+fq+fr
        if len(set(fs))!=len(fs): continue
        if any(p**17<q for p in fq) or any(p**17<r for p in fr):continue
        h=sum(p*p<=q for p in fq)+sum(p*p<=r for p in fr)
        assert h<=34 and (h==0)==(len(fq)==len(fr)==1)
        vals.append(h);hist[h]+=1
    G=sum(h==0 for h in vals)
    G2=sum(1-h+comb(h,2) for h in vals)
    G3=G2-sum(comb(h,3) for h in vals)
    assert G2-G==sum(comb(h-1,2) for h in vals if h>=3)
    assert G-G3==sum(comb(h-1,3) for h in vals if h>=4)
    row_count+=len(vals);Ns+=1
print("local_checks",nr,"N_count",Ns,"rows",row_count,"h_hist",sorted(hist.items()))
print("exponent_budget",sum([.0592,.0595,.0598,.0601])+.258,"s",17*.258)

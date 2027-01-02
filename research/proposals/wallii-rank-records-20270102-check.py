"""Finite tests of exact high-record definitions; NOT a first-failure search."""
import sympy as sp
from random import Random
rng=Random(70807)
nh=nr=nc=0
covered=0
for P in (7, 11, 13, 17, 19, 23, 31, 41, 101, 503, 1009, 5003):
    labels=list(sp.primerange(3,P+1))
    lo=int(P**(5/3))+2; hi=max(lo+1,int(P**1.68))
    for _ in range(36):
        N=2*rng.randrange((lo+1)//2,hi//2+1)
        factors={i:max(sp.factorint(N-i)) for i in labels}
        # Actual maximal prime divisor; include primes > P (do not truncate).
        prefix=0; records=[]
        for i in labels:
            r=factors[i]
            if r>prefix:
                prefix=r
                if i<=r<P and P-3<2*r:
                    records.append((i,r,(N-i)//r))
        for i,r,b in records:
            assert all(factors[j]<=r for j in labels if j<=i)
            assert b%2==1 and N==i+r*b
            assert N-P <= (P-1)*b
            for q in labels:
                if q>=i: break
                if any(k<=q and q<=s<P for k,s in factors.items()):
                    assert q*(b+2)+3<=N
                    nc+=1
        for k,(i,r,b) in enumerate(records):
            for j,s,c in records[k+1:]:
                assert i<j and r<s and c+2<=b
        assert len({b for i,r,b in records})==len(records)
        for q in labels:
            if P-3<2*q and q<P and max(factors[i] for i in labels if i<=q)<P:
                if any(q<=factors[i] for i in labels if i<=q):
                    assert any(i<=q<=r for i,r,b in records)
                    covered+=1
        nr+=len(records); nh+=1
print('heights',nh,'actual high records',nr,'conditional rank-gap checks',nc,'covered ranks',covered)
checks=0; pairs=0; example=None
for P in (7,11,13,17,19,23,29,31):
    I=list(sp.primerange(3,P+1))
    for N in range(P+1+(P+1)%2,4*P*P,2):
        if N<=P: continue
        f={i:max(sp.factorint(N-i)) for i in I if N-i>1}
        if len(f)!=len(I): continue
        mx=0; records=[]
        for i,r in f.items():
            if r>mx:
                mx=r
                if i<=r<P and P-3<2*r: records.append((i,r,(N-i)//r))
        for k,(i,r,b) in enumerate(records):
            for j,t,c in records[k+1:]:
                assert i<j and r<t and c+2<=b
                assert 2*r<=c*(t-r)+(j-i)
                pairs+=1
                if example is None: example=(P,N,(i,r,b),(j,t,c))
        for q in I:
            if P-3<2*q and q<P and q<=max(f[i] for i in I if i<=q)<P:
                assert any(i<=q<=r for i,r,b in records)
                checks+=1
print('targeted exact prefix-cover antecedents',checks,'record pairs',pairs,'example',example)

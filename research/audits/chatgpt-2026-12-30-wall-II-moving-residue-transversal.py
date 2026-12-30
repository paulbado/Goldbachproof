"""Finite checks for an abstract moving-residue transfer obstruction."""
from math import log, isqrt
from collections import Counter
from random import Random

def primes(n):
    s=bytearray(b'\1')*(n+1); s[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if s[p]: s[p*p::p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if s[p]]

def target(m,q): # K=5/3, lambda=35/9 exactly
    return (35*(m-1))//(9*(q-1))

def cap(P,q,a):
    r=(a-q*(a%2==0))%(2*q) # odd representative; 0 maps to q
    assert r%2==1
    return max(0,(P-r)//(2*q)-(2-r)//(2*q))

def synthetic(P,N,ps):
    m=len(ps)-1
    qs=[q for q in ps if q**5>P**3 and q**10<=P**9]
    hist=[]
    for q in qs:
        a=N%q
        if not a: continue
        b=target(m,q)
        # test target and off-target counts fit all odd slots
        g,r=divmod(m-1-b,q-2)
        assert b>=0 and g>=0 and 0<=r<q-2
        assert 1+b+g*(q-2)+r==m
        assert b<=cap(P,q,a), (P,q,b,a,cap(P,q,a))
        assert g+bool(r)<=(P-2)//(2*q), (P,q,g,r)
        hist.append((q,b))
    E=sum(b for q,b in hist)
    mass=sum(log(q)*b for q,b in hist)
    k=E-m
    packed=False
    if k>=0:
        low=[q for q,b in hist if q**50<=P**41 for _ in range(b)]
        if len(low)>=2*k and all(b<=k for q,b in hist) and k>0:
            paired=low[:2*k]
            assert all(paired[i]!=paired[i+k] for i in range(k))
            assert all(paired[i]*paired[i+k]<N-P for i in range(k))
            assert E-2*k==m-k
            packed=True
    print('synthetic',P,'moduli',len(hist),'target count/m',round(E/m,6),'mass/P',round(mass/P,6),'packed',packed)
    return hist

def perturb(P,N,ps,qs):
    m=len(ps)-1
    rng=Random(7)
    samples=qs if P<=27000 else rng.sample(qs,min(24,len(qs)))
    maxchange=0
    for q in samples:
        if N%q==0: continue
        a=N%q; b=target(m,q)
        c=Counter(p%q for p in ps if p!=2)
        assert c[0]==1
        d=b-c[a]
        if d>0:
            avail=[x for x in range(1,q) if x!=a and c[x]>0]
            assert len(avail)>=d
            sign=-1
        else:
            avail=[x for x in range(1,q) if x!=a and c[x]<cap(P,q,x)]
            assert len(avail)>=-d
            sign=1
        c2=c.copy(); c2[a]=b
        for x in avail[:abs(d)]: c2[x]+=sign
        assert sum(c2.values())==m and c2[0]==1
        assert all(0<=c2[x]<=cap(P,q,x) for x in range(q))
        assert all(abs(c2[x]-c[x])<=1 for x in range(q) if x!=a)
        maxchange=max(maxchange,abs(d))
    print('actual array perturbation:',P,len(samples),'moduli checked; max diagonal change',maxchange)

def transversal(P,N,hist):
    rng=Random(8)
    qs=[q for q,b in hist]
    for a in [0,1,-1,2,N-1,N+1,N+2, N+10, N-qs[0],N+qs[0],N-qs[0]*qs[-1]] + [rng.randrange(-P**3,P**3) for _ in range(40)]:
        assert a!=N
        matches=[q for q in qs if (N-a)%q==0]
        prod=1
        for q in matches: prod*=q
        assert (N-a)%prod==0
        assert len(matches)<=5 # |a-N|<2 P^3, q>P^(3/5), sufficient P, strict
    print('transversal fixed-a collision tests passed',P)

if __name__=='__main__':
    for r in [30,50,100,160]:
        P=r**3; N=r**5 # all r even
        ps=primes(P)
        h=synthetic(P,N,ps)
        perturb(P,N,ps,[q for q,b in h])
        transversal(P,N,h)

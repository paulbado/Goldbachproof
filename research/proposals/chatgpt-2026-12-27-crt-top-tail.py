"""Finite checks for fixed-height high-fibre switch; no primality asymptotics tested."""
from fractions import Fraction as F
from math import gcd, log, isqrt
from collections import Counter
from random import Random
def primes(n):
    a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(n+1) if a[i]]
checks=0
for p in primes(41):
    if p<5:continue
    for N in range(p):
        for b in range(p):
            for b1 in range(p):
                if N==0 and (b==0 or b1==0):continue
                roots={x for x in range(p) if x*(N-b*x)*(N-b1*x)%p==0}
                r=len(roots)
                assert 1<=r<=3
                if N==0:assert r==1
                if N*b*b1*(b-b1)%p:assert r==3
                delta=F(3,p-3)-F(r,p-r)
                assert 0<=delta<=F(7,p)
                if N==0:
                    assert (1+delta)*(1-F(1,p))**2<=1+F(11,p*p)
                checks+=1
print("local-root checks",checks)
for N0 in [5,7,35,55,385,5005]:
    ps=[p for p in primes(N0) if p>=5 and N0%p==0]
    rad=1
    for p in ps:rad*=p
    for k in range(1,61):
        actual=sum(gcd(b*(b+2*k),rad)==1 for b in range(rad))
        density=F(1);penalty=F(1);rhs=F(1)
        for p in ps:
            density*=1-F(1 if k%p==0 else 2,p)
            penalty/=(1-F(1,p))**2
            if k%p==0:rhs/=1-F(1,p)
        assert actual==rad*density
        assert density*penalty<=rhs
print("CRT density and singular cancellation checks",6*60)

rng=Random(334)
for P in [101,503,1009,2003]:
    labels=primes(P)[1:];m=len(labels)
    Q=P**.9/2;qs=[q for q in labels if q>Q]
    h=.9;QT=P**h
    n=0;max_score=0.
    lo=int(P**(5/3))+2;hi=int(P**(12/7))-2
    for N in rng.sample(range(lo+lo%2,hi,2),60):
        byq={q:[i for i in labels if (N-i)%q==0] for q in qs}
        labelset=set(labels)
        for q,ii in byq.items():
            b_start=(N-P+q-1)//q;b_end=(N-3)//q
            bset=[b for b in range(b_start,b_end+1) if N-b*q in labelset]
            assert sorted(N-b*q for b in bset)==ii
            sw=sum(1 for b in bset for k in range(1,P//(2*q)+1) if N-(b+2*k)*q in labelset)
            assert 2*sw==len(ii)*(len(ii)-1)
        # direct top score and the elementary upper using exact other-arm degrees
        ns=Counter()
        for q in labels:
            if q*q>P:
                ns[q]=sum((N-i)%q==0 for i in labels)
        top=0;B=0
        amax=max([q*(nq-1)/m for q,nq in ns.items() if q<=N/QT and nq>=2] or [0])
        for q in labels:
            if q<=QT:continue
            nq=ns[q];B+=q*nq*max(0,nq-1)/m**2
            for i in byq[q]:
                rr=[r for r in ns if r<q and (N-i)%r==0]
                assert len(rr)<=1 # .9 + .5 + .5 > 12/7
                for r in rr:
                    assert r<=N/QT
                    top+=q*r*(nq-1)*(ns[r]-1)/m**3
        assert top<=amax*B+1e-12
        max_score=max(max_score,top);n+=1
    print("P",P,"heights",n,"max top contribution",max_score)

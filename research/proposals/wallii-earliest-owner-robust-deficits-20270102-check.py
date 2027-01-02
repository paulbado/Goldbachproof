"""Exact integer diagnostics for earliest-owner smooth/robust row transfer.
The common J may lie above the asymptotic balanced K-sector at small Y.
No claim that these diagnostics prove the asymptotic statement.
"""
import math
from fractions import Fraction
from collections import defaultdict
import numpy as np

def rootfloor(n, k):
    lo, hi = 0, 1
    while hi**k <= n: hi *= 2
    while hi-lo > 1:
        m=(lo+hi)//2
        if m**k<=n: lo=m
        else: hi=m
    return lo

def xceil_ratio(a, b, n, k):
    # min integer z with (b z)^k >= a^k n
    z=rootfloor(a**k*n,k)//b
    while (b*z)**k<a**k*n:z+=1
    return z

def xfloor_ratio(a,b,n,k):return rootfloor(a**k*n,k)//b

def largest_prime_sieve(n):
    prime=np.ones(n+1,dtype=bool)
    prime[:2]=False
    for d in range(2,math.isqrt(n)+1):
        if prime[d]:prime[d*d::d]=False
    ps=np.flatnonzero(prime)
    lpf=np.ones(n+1,dtype=np.int32)
    for p in ps:lpf[p::p]=p
    return ps,lpf

def power_factorization(n,lpf):
    entries=[]
    while n>1:
        q=int(lpf[n]); power=1; powers=[]
        while n%q==0:
            n//=q; power*=q; powers.append(power)
        entries.append((q,powers))
    return entries

robust_spacing_checks=0
robust_double_checks=0
wedge_pairs_checked=0

def nested_test(N,I,T,Rs,lpf,numsmall):
    global robust_spacing_checks,robust_double_checks,wedge_pairs_checked
    qgroups=defaultdict(dict)
    rows={}
    for i0 in I:
        i=int(i0); f=power_factorization(N-i,lpf)
        rows[i]=f
        for q,ps in f:
            for u in ps:
                qgroups[q].setdefault(u,set()).add(i)
    smooth=[i for i,f in rows.items() if all(q<=T for q,_ in f)]
    vals={}
    for R in Rs:
        bad=[]
        all_bad_union=set()
        for q in qgroups:
            if q>T:continue
            sets=qgroups[q]
            ordered=[sets[u] for u in sorted(sets)]
            for x,y in zip(ordered,ordered[1:]):assert y <= x
            low=set().union(*(s for s in ordered if len(s)<=R))
            assert len(low)<=R
            all_bad_union.update(low)
        robust=[]
        for i in smooth:
            cert=[qgroups[q][u] - {i} for q,pows in rows[i] for u in pows]
            if any(len(s)<R for s in cert):
                bad.append(i)
                # deleting the entire witness set really leaves a private power.
                s=next(s for s in cert if len(s)<R)
                assert not (s-s)
            else:
                robust.append(i)
                for q,pows in rows[i]:
                    for u in pows:
                        assert 2*R*u<=int(I[-1])-3
                        robust_spacing_checks+=1
                highs=[q for q,_ in rows[i] if 2*q*q>int(I[-1])]
                if len(highs)>=2:
                    q,r=sorted(highs)[:2]
                    J=qgroups[q][q]-{i}; K=qgroups[r][r]-{i}
                    assert len(J)>=R and len(K)>=R and not (J&K)
                    assert len(J)*len(K)>=R*R
                    robust_double_checks+=1
                    wedge_pairs_checked+=len(J)*len(K)
                # test a deletion chosen adversarially *for each* witness set
                for s in cert:
                    deletion=set(sorted(s)[:R-1])
                    assert len(s-deletion)>=1
        assert len(bad)<=R*numsmall
        assert set(bad)==set(smooth)&all_bad_union
        assert len(robust)+len(bad)==len(smooth)
        vals[R]=(len(robust),len(bad))
    return len(smooth),vals, sum(len(pows) for f in rows.values() for q,pows in f)

# Exact rational atanh upper bounds used in proof.
for t,want in ((Fraction(1,4),Fraction(23,45)),(Fraction(9,31),Fraction(8163,13640))):
    upper=2*(t+t**3/(3*(1-t*t)))
    assert upper<=want
assert 1-Fraction(3,2)*Fraction(23,45)==Fraction(7,30)
assert 1-Fraction(3,2)*Fraction(8163,13640)==Fraction(2791,27280)
assert 1-Fraction(24000,100489)-Fraction(1500,2009)>Fraction(14,1000)
assert 1-Fraction(8000,101761)>Fraction(921,1000)
assert 1-Fraction(80000,10233601)>Fraction(992,1000)

total_p=total_heights=total_convolution=total_rows=total_nested=0
witness=None
for Y in (1000,3000,10000):
    lo=xceil_ratio(5,4,Y**5,3)
    hi=xfloor_ratio(3,2,Y**5,3)
    hiA=hi-(21*Y+19)//20
    T=rootfloor(Y**11,12)
    assert T*T>hi
    ps,lpf=largest_prime_sieve(hi)
    A0=np.arange(lo+(1-lo%2),hiA+1,2,dtype=np.int64)
    A=A0[lpf[A0]<=T]
    # Count nonsmooth odds independently by disjoint prime divisor classes.
    nonsmooth=0
    for q0 in ps[np.searchsorted(ps,T,side='right'):]:
        q=int(q0); k=(lo+q-1)//q
        if k%2==0:k+=1
        nonsmooth+=max(0,1+(hiA-q*k)//(2*q))
    assert nonsmooth+len(A)==len(A0)
    pvals=ps[(ps>=Y)&(20*ps<=21*Y)]
    sumE=Fraction(0)
    # Check each p and several c residue choices by exact integer arithmetic
    for p0 in pvals:
        p=int(p0); P=int(ps[np.searchsorted(ps,p)+1])
        I=ps[1:np.searchsorted(ps,p,side='right')]; Iall=np.append(I,P)
        m=len(I); assert len(Iall)==m+1
        a_counts=np.bincount(A%p,minlength=p)
        a_n=len(A); e_num=p*sum(int(r)**2 for r in a_counts)-a_n*a_n
        assert e_num>=0; sumE+=Fraction(e_num,p)
        for c in (0,1,3,7,p-1):
            C=int(a_counts[(c-I)%p].sum())
            assert (p*C-a_n*m)**2<=m*p*e_num
        C3=int(a_counts[(3-I)%p].sum())
        hlo=(lo-3+p-1)//p
        if hlo%2==0:hlo+=1
        hvals=np.arange(hlo,(hi-3)//p+1,2)
        assert len(hvals)>0
        allNs=3+p*hvals
        assert np.all(allNs%2==0)
        assert np.all((hvals>1)&(hvals<P))
        assert np.all((allNs>=lo)&(allNs<=hi))
        assert (np.abs(3-Iall)%p==0).sum()==1
        # Every q rank 3≤q<p+1 is covered by row 3 and modulus p.
        assert np.all((I>=3)&(I<=p))
        row_pairs=0
        for k,N0 in enumerate(allNs):
            N=int(N0); n=N-I
            row_pairs+=int(((n>=lo)&(n<=hiA)&(lpf[n]<=T)).sum())
            if k in (0,len(allNs)//2,len(allNs)-1):
                s,vals,powers=nested_test(N,Iall,T,(1,2,3),lpf,int(np.searchsorted(ps,T,side='right')))
                total_rows+=len(Iall);total_nested+=powers
        assert row_pairs==C3
        # additionally try a genuine balanced-sector finite ordinary witness
        if witness is None:
            blo=xceil_ratio(1,1,P**5,3);bhi=xfloor_ratio(1,1,P**42,25)
            hh=(blo-3+p-1)//p
            if hh%2==0:hh+=1
            for h in range(hh,min(P,(bhi-3)//p+1),2):
                N=3+p*h
                if N>hi:break
                assert N**3>=P**5 and N**25<=P**42
                assert h>1 and h<P
                bads=Iall[lpf[N-Iall]>=P]
                if len(bads)==0:continue
                ss,vv,pp=nested_test(N,Iall,T,(1,2,3),lpf,int(np.searchsorted(ps,T,side='right')))
                if vv[2][0]>=3:
                    i=int(bads[0]); witness=(p,P,N,h,len(Iall),ss,vv,i,int(lpf[N-i]),T)
                    break
        total_p+=1
        total_heights+=len(allNs)
        total_convolution+=row_pairs
    # MV bound in actual enclosing length ≤hiA-lo+2, all coefficients 0/1.
    mv_bound=Fraction(hiA-lo+2)+Fraction((21*Y)**2,400)
    assert sumE<=mv_bound*len(A)/Y
    print('Y',Y,'p count',len(pvals),'A odd smooth',len(A),'of',len(A0),'E sum',float(sumE),'T',T)
print('TOTAL p',total_p,'heights',total_heights,'smooth convolution pairs',total_convolution,
      'factorized nested-check rows',total_rows,'power incidences',total_nested)
print('Actual balanced ordinary witness (p,P,N,h,labels,smooth,R->(robust,nonrobust),badrow,bigq,T):',witness)

print("robust spacing checks",robust_spacing_checks,"robust double centers",robust_double_checks,"ordered witness pairs",wedge_pairs_checked)

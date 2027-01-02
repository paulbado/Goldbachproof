"""Exact arithmetic diagnostics, not a check of the very large asymptotic thresholds.
Use enlarged R=floor(P^(17/25)/4) and Q=floor(P/6), so actual finite balanced
heights exist and the auxiliary modulus is <Q. The theorem uses /8 and P/log²P.
"""
from math import gcd,isqrt
from bisect import bisect_left,bisect_right
from collections import defaultdict,Counter
from random import Random

def nthroot(n,k):
    lo,hi=0,1
    while hi**k<=n: hi*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if m**k<=n: lo=m
        else: hi=m
    return lo
def spf(n):
    s=list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if s[p]==p:
            for k in range(p*p,n+1,p):
                if s[k]==k:s[k]=p
    return s
def fac_small(n,s):
    f=Counter()
    while n>1:
        p=s[n]; f[p]+=1; n//=p
    return f
def fac_trial(n,ps):
    f=Counter()
    for p in ps:
        if p*p>n:break
        while n%p==0:f[p]+=1;n//=p
    if n>1:f[n]+=1
    return f

def is_private(i,t,P,PS):
    return not any(j in PS for j in range(i-2*t,2,-2*t)) and not any(j in PS for j in range(i+2*t,P+1,2*t))
def maximal_powers(r,b,s): 
    f=fac_small(b,s);f[r]+=1
    return {p:p**k for p,k in f.items()}

def lattice_check(P,p,r,d):
    U=(2*P+d-1)//d
    D=isqrt(U)
    if D*D<U:D+=1
    assert D<p
    bins={}
    for t in range(D+1):
        a=(-r*d*t)%p
        k=(a*D)//p
        if k in bins:
            t0,a0=bins[k]
            u,v=t-t0,a-a0 
            break
        bins[k]=(t,a)
    assert 1<=u<=D and 0<abs(v)*D<=p and (v+r*d*u)%p==0
    g=gcd(u,abs(v));u//=g;v//=g
    classes=defaultdict(list)
    for q in range(1,2*P//d+1):
        i=(3-r*d*q)%p
        if i<=3:continue
        K=u*i-v*q
        assert K%p==3*u%p and K!=0
        assert abs(u*v*K)<=P**5
        classes[K].append((q,i))
    assert len(classes)<=1+D+U//D+1
    # mathematically 1+D+U/D, checked by exact rational arithmetic
    assert (len(classes)-1-D)*D<=U
    for a in classes.values():
        assert all(q1-q0==u and i1-i0==v for (q0,i0),(q1,i1) in zip(a,a[1:]))
    return len(classes),sum(map(len,classes.values()))

s=spf(400010); ps=[k for k in range(2,len(s)) if s[k]==k]
rng=Random(207); grand=Counter(); chosen=None
for P in [10007,50021,100003,200003]:
    p=ps[bisect_left(ps,P)-1]; PS=set(ps[:bisect_right(ps,P)])
    assert P in PS and P//2<p<P
    I=[i for i in ps[:bisect_left(ps,p)] if i>3]
    R=nthroot(P**17,25)//4; Q=P//6
    rs=[r for r in ps if R<r<=2*R]
    rows=defaultdict(dict); counts=Counter(); cuts=0
    for r in rs:
        inv=pow(p,-1,r)
        for i in I:
            h=((i-3)*inv)%r
            if h%2==0:h+=r
            assert 0<h<2*r and h%2==1
            N=3+p*h
            assert (N-i)%r==0
            if N**3<P**5 or N**25>P**42:continue
            b=(N-i)//r
            assert 1<b<2*p and b%2==1
            counts[(h,i)]+=1
            if r>=Q or max(fac_small(b,s),default=1)>=Q:continue
            rows[h].setdefault(i,(r,b))
            grand['retained_witness_triples']+=1
    assert max(counts.values(),default=0)<=2 # for these actual instances
    # private base injection for all retained rows at selected largest fibers
    sample=sorted(rows, key=lambda h: -len(rows[h]))[:20]
    checked_deficits=checked_private=0
    for h in sample:
        N=3+p*h; cert={}
        assert 1<h<P and N%2==0 and N**3>=P**5 and N**25<=P**42
        assert max(fac_small(h,s))<P
        assert all(q<=p for q in ps if 3<=q<P) # index 3 covers each rank
        for i,(r,b) in rows[h].items():
            powers=maximal_powers(r,b,s)
            assert max(powers)<Q and N-i==r*b
            private=[q for q,t in powers.items() if is_private(i,t,P,PS)]
            if private:
                q=private[0]; assert q not in cert; cert[q]=i;checked_private+=1
            else:
                checked_deficits+=1
                if chosen is None or (P,N,h,len(rows[h]))>(chosen[0],chosen[1],chosen[2],chosen[3]):
                    # Produce an explicit genuinely deficient row at a non-BadFamily height.
                    bad=None
                    for j in I[:100]:
                        f=fac_trial(N-j,ps)
                        if max(f)>=P:bad=(j,dict(f));break
                    if bad: chosen=(P,N,h,len(rows[h]),i,dict(powers),bad,p)
        assert len(cert)<=bisect_left(ps,Q)
    for r in rng.sample(rs,min(3,len(rs))):
        for d in [1,3,7,11]:
            cc,ll=lattice_check(P,p,r,d)
            grand['lattice_chains']+=cc;grand['lattice_points']+=ll
    grand['heights']+=len(rows)
    grand['distinct_rows']+=sum(map(len,rows.values()))
    grand['scanned_sector_witnesses']+=sum(counts.values());grand['checked_deficient_rows']+=checked_deficits;grand['checked_private_rows']+=checked_private
    print('P',P,'R',R,'Q',Q,'heights',len(rows),'distinct retained rows',sum(map(len,rows.values())),'max fiber',max(map(len,rows.values()),default=0),'sampled true deficits',checked_deficits,'sampled private',checked_private)
print('totals',dict(grand));print('non-BadFamily witness with actual deficient unused row',chosen)

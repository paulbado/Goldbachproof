"""Finite checks: true double-high smooth cohort, earliest owner, internal peeling.
All constants in asymptotic note are eventual, not finite thresholds.
"""
import math
from fractions import Fraction
import numpy as np

def rootfloor(n,k):
    lo,hi=0,1
    while hi**k<=n: hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**k<=n:lo=mid
        else:hi=mid
    return lo

def sieve(n):
    spf=np.zeros(n+1,dtype=np.int32)
    for q in range(2,math.isqrt(n)+1):
        if spf[q]==0:
            sub=spf[q*q::q]
            sub[sub==0]=q
    return np.flatnonzero(spf[2:]==0)+2,spf

def fact(n,spf):
    out=[]
    while n>1:
        q=int(spf[n]) or n
        t=1
        while n%q==0:n//=q;t*=q
        out.append((q,t))
    return out

def count_odds_div(a,b,d):
    l=(a+d-1)//d;h=b//d
    return max(0,(h+1)//2-l//2)

def owner_heights(lo,hi,p):
    h=(lo-3+p-1)//p
    if h%2==0:h+=1
    return range(3+p*h,hi+1,2*p)

def robust(N,i,ff,I,cache,R):
    for q,t in ff:
        if t not in cache:cache[t]=np.bincount(I%t,minlength=t)
        if cache[t][i%t]<=R:return False
    return True

def peel(N,rows,R,Qmax):
    """rows mapping i to maximal powers [(q,q^a)].
    Enforcing maximal powers of every row on all corresponding moduli
    (plus smaller powers) exactly tests full robustness.
    """
    from collections import defaultdict
    own=defaultdict(set)
    mods={}
    for i,ff in rows.items():
        tt=[]
        for q,t in ff:
            u=q
            while u<=t:
                own[u].add(i);tt.append(u);u*=q
        mods[i]=tt
    U=set(rows);retired=set();deleted=0
    while True:
        t=next((u for u,s in own.items() if 0<len(s)<=R),None)
        if t is None:break
        assert t not in retired
        retired.add(t)
        remove=set(own[t]);U-=remove;deleted+=len(remove)
        for i in remove:
            for u in mods[i]:own[u].remove(i)
    assert deleted<=R*len(retired)<=R*Qmax
    assert len(U)==len(rows)-deleted
    for i in U:
        assert all(i in own[t] and len(own[t])>R for t in mods[i])
    return U,own

total={k:0 for k in ['p','heights','candidates','pair_floor_checks','triple_floor_checks','row_pairs','robust1','wedges1','robustR','wedgesR','internal1','internal_wedges1','internalR','internal_wedgesR']}
for Y in [1000,3000,10000]:
    lo=rootfloor(125*Y**5,3)//4
    while (4*lo)**3<125*Y**5:lo+=1
    hi=rootfloor(27*Y**5,3)//2
    a=lo+(lo%2==0)
    b=hi-(21*Y+19)//20
    b-=b%2==0
    V=np.arange(a,b+1,2,dtype=np.int64)
    M=len(V);Qmax=rootfloor(Y**3,4)
    primes,spf=sieve(hi+1)
    Q=primes[(primes>rootfloor(Y,2))&(primes<=Qmax)]
    Qset=set(map(int,Q))
    K=np.zeros(M,dtype=np.int8);sq=np.zeros(M,dtype=bool)
    for q0 in Q:
        q=int(q0)
        K[((-a)*pow(2,-1,q))%q::q]+=1
        sq[((-a)*pow(2,-1,q*q))%(q*q)::q*q]=True
    assert K.max()<=3
    assert np.array_equal((K>=2).astype(np.int64),K*(K-1)//2-2*(K*(K-1)*(K-2)//6))
    good=(K>=2)&~sq
    A=V[good]
    PP=0;TT=0
    counts={k:0 for k in total}
    for ia,q0 in enumerate(Q):
        q=int(q0)
        for ib,r0 in enumerate(Q[ia+1:],ia+1):
            r=int(r0);d=q*r
            v=count_odds_div(a,b,d); assert abs(v*d-M)<=d
            PP+=v;counts['pair_floor_checks']+=1
            for s0 in Q[ib+1:]:
                s=int(s0)
                if d*s>b:break
                t=count_odds_div(a,b,d*s)
                assert abs(t*d*s-M)<=d*s
                TT+=t;counts['triple_floor_checks']+=1
    assert PP-2*TT==int(np.sum(K>=2))
    for n0 in A:
        n=int(n0);ff=fact(n,spf)
        assert max(t for q,t in ff)<=Qmax
        assert sum(q in Qset and t==q for q,t in ff)>=2
    counts['candidates']=len(A)
    R=rootfloor(Y**6,25)
    for ip,p0 in enumerate(primes):
        p=int(p0)
        if p<Y:continue
        if 20*p>21*Y:break
        P=int(primes[ip+1])
        Ip=primes[1:ip+1]
        I=primes[1:ip+2]
        assert len(I)==len(Ip)+1 and P<2*p
        assert len(np.unique(Ip%p))==len(Ip)
        A_mod=np.bincount(A%p,minlength=p)
        C=int(A_mod[(3-Ip)%p].sum())
        cache={}
        cc=0
        for N in owner_heights(lo,hi,p):
            counts['heights']+=1
            h=(N-3)//p
            assert 1<h<p and h%2
            assert max(q for q,t in fact(N-3,spf))==p
            assert all(s<=p for s in Ip)
            nvec=N-Ip
            mask=(nvec>=a)&(nvec<=b)
            nvec=nvec[mask];ii=Ip[mask]
            mask=good[(nvec-a)//2]
            nvec=nvec[mask];ii=ii[mask]
            cc+=len(ii)
            bad=0;rows={}
            for n0,i0 in zip(nvec,ii):
                n=int(n0);i=int(i0);ff=fact(n,spf);rows[i]=ff
                q,r=sorted(q for q,t in ff if q in Qset)[:2]
                assert 2*q*r>P and 2*q*q>P
                rr=robust(N,i,ff,I,cache,1)
                rR=robust(N,i,ff,I,cache,R)
                if rR:assert rr
                if not rR:bad+=1
                if rr:
                    jq=I[(I%q==i%q)&(I!=i)]
                    jr=I[(I%r==i%r)&(I!=i)]
                    assert len(jq)>0 and len(jr)>0
                    assert not np.intersect1d(jq,jr).size
                    assert all((N-int(j))%q==0 for j in jq)
                    assert all((N-int(k))%r==0 for k in jr)
                    W=len(jq)*len(jr)
                    counts['robust1']+=1;counts['wedges1']+=W
                    if rR:
                        assert len(jq)>=R and len(jr)>=R
                        counts['robustR']+=1;counts['wedgesR']+=W
            assert bad<=R*int(np.sum(primes<=Qmax))
            for key,R0 in [('1',1),('R',R)]:
                U,own=peel(N,rows,R0,Qmax)
                counts['internal'+key]+=len(U)
                for i in U:
                    q,r=sorted(q for q,t in rows[i] if q in Qset)[:2]
                    jq=own[q]-{i};jr=own[r]-{i}
                    assert len(jq)>=R0 and len(jr)>=R0 and not jq&jr
                    assert jq<=U and jr<=U
                    assert all((N-j)%q==0 for j in jq)
                    assert all((N-k)%r==0 for k in jr)
                    counts['internal_wedges'+key]+=len(jq)*len(jr)
        assert C==cc
        counts['p']+=1;counts['row_pairs']+=cc
    print(dict(Y=Y,Q=len(Q),M=M,candidate_density=round(len(A)/M,6),R=R,**counts),flush=True)
    for k,v in counts.items():total[k]+=v
print(total,flush=True)
assert Fraction(947,12150)>Fraction(59,800)
assert Fraction(1,20)*Fraction(19,20)**2>Fraction(1,25)

# One genuinely balanced-sector finite check (not the common J, which
# can sit above the balanced band at feasible Y).
Y=10000
ids=np.flatnonzero((primes>=Y)&(20*primes<=21*Y))
amax=rootfloor(int(primes[ids[0]])**5,3)-int(primes[ids[-1]+1])
amin=amax+(amax%2==0)
bmax=rootfloor(int(primes[ids[-1]+1])**42,25)
bmax-=bmax%2==0
M=(bmax-amin)//2+1
kk=np.zeros(M,dtype=np.int8);sq=np.zeros(M,dtype=bool)
for q in Qset:
    kk[((-amin)*pow(2,-1,q))%q::q]+=1
    sq[((-amin)*pow(2,-1,q*q))%(q*q)::q*q]=True
good=(kk>=2)&~sq
witness=None;tested=0;maxR1=0;maxR2=0
for ip0 in ids:
    ip=int(ip0);p=int(primes[ip]);P=int(primes[ip+1]);I=primes[1:ip+2]
    lo=rootfloor(P**5,3)
    if lo**3<P**5:lo+=1
    hi=rootfloor(P**42,25)
    for N in owner_heights(lo,hi,p):
        tested+=1
        assert N**3>=P**5 and N**25<=P**42
        nvec=N-I
        mask=good[(nvec-amin)//2]
        rows={int(i):fact(int(n),spf) for i,n in zip(I[mask],nvec[mask])}
        for i,ff in rows.items():assert max(t for q,t in ff)<=Qmax
        U,own=peel(N,rows,1,Qmax)
        U2,_=peel(N,rows,2,Qmax)
        maxR1=max(maxR1,len(U));maxR2=max(maxR2,len(U2))
        if U and witness is None:
            W=0
            for i in U:
                q,r=sorted(q for q,t in rows[i] if q in Qset)[:2]
                jq=own[q]-{i};jr=own[r]-{i}
                assert jq and jr and not jq&jr and jq<=U and jr<=U
                W+=len(jq)*len(jr)
            nonbad=next(((int(i),q) for i in I for q,t in fact(N-int(i),spf) if q>=P),None)
            if nonbad:
                witness=dict(p=p,P=P,N=N,R=1,U=sorted(U),W=W,nonbad_label_factor=nonbad)
    if witness is not None:break
print(dict(balanced_tested=tested,internal1_max=maxR1,internal2_max=maxR2,witness=witness))

# Parametric §7, concrete eta=1/20, xi=1/100 (upper exponent 11/20).
triple_total=0
for Y in [1000,3000,10000]:
    lo=rootfloor(125*Y**5,3)//4
    while (4*lo)**3<125*Y**5:lo+=1
    hi=rootfloor(27*Y**5,3)//2
    a=lo+(lo%2==0)
    b=hi-(21*Y+19)//20
    b-=b%2==0
    Q3=primes[(primes>rootfloor(Y,2))&(primes<=rootfloor(Y**11,20))]
    M=(b-a)//2+1
    k3=np.zeros(M,dtype=np.int8)
    for q0 in Q3:
        q=int(q0);k3[((-a)*pow(2,-1,q))%q::q]+=1
    assert k3.max()<=3
    nn=a+2*np.flatnonzero(k3==3)
    T=0
    from itertools import combinations
    for q,r,s in combinations(map(int,Q3),3):
        d=q*r*s
        T+=count_odds_div(a,b,d)
    assert T==len(nn)
    for n0 in nn:
        f=fact(int(n0),spf)
        assert max(t for q,t in f)<=rootfloor(Y**11,20)
        assert sum(q in Q3 and q==t for q,t in f)==3
    triple_total+=T
    print(dict(Y=Y,triple_selected_primes=len(Q3),triple_candidates=T),flush=True)
assert Fraction(4,27783)>Fraction(1,20000)+Fraction(1,20000)
assert Fraction(19,20)**3/Fraction(20000)>Fraction(1,25000)
print(dict(triple_candidate_total=triple_total))

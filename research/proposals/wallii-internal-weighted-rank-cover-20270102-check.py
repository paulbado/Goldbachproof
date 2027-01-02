"""Exact finite checks of weighted deletion; RELAXED cutoff U=Y//2, R=1,2.
No claim about the asymptotic density or an effective threshold."""
from fractions import Fraction as F
from math import isqrt, comb
from collections import Counter, defaultdict

GRID=sum(10**12//(i*j) for i in range(301,601)
         for j in range(301,601) if i+j<=1000)
assert GRID==407848111127
C2=F(GRID,2*10**12)
assert C2-F(3,972)==F(32535697001287,162000000000000)>F(20081,100000)
coef=F(989,1000)**2*F(2008,10000)-F(1012,1000)**2/36
assert coef==F(1889530339,11250000000)>F(1679,10000)
assert F(1679,10000)/F(1002,1000)**3>F(166,1000)
assert (F(166,1000)-F(16,100))/(F(1027,1000)-F(16,100))>F(1,200)
print("rational grid, constants:", GRID, float(C2-F(3,972)), float(coef))

def spf_sieve(n):
    a=list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if a[p]==p:
            for j in range(p*p,n+1,p):
                if a[j]==j:a[j]=p
    return a

def powers(x,a):
    out=[]
    while x>1:
        p=a[x]; t=1; k=[]
        while x%p==0:
            x//=p;t*=p;k.append(t)
        out.append((p,k))
    return out

for Y in (1000,3000,10000):
    U=Y//2
    lo=int(1.25*Y**(5/3))+1; hi=int(1.5*Y**(5/3))
    a=spf_sieve(hi+100)
    I=[i for i in range(3,Y+1) if a[i]==i]
    p=next(i for i in range(Y,Y+100) if a[i]==i)
    P=next(i for i in range(p+1,p+100) if a[i]==i)
    Q=set(q for q in range(isqrt(Y)+1,U+1) if a[q]==q)
    m=len(I)
    B=[N for N in range(lo+(lo%2),hi+1,2) if N%p==3]
    # A deterministic evenly spaced sample of actual owner-3 heights.
    B=B[::max(1,len(B)//40)]
    checks=centers=losses=0
    for N in B:
        fac={i:powers(N-i,a) for i in I}
        sel={i:tuple(q for q,k in fac[i] if q in Q) for i in I}
        smooth={i for i in I if all(k[-1]<=U for q,k in fac[i])}
        full=Counter(q for i in I for q in sel[i])
        for i in I:
            k=len(sel[i]); assert k<=3
            assert (k==2)==comb(k,2)-3*comb(k,3)
            if k==2 and all(len(ks)==1 for q,ks in fac[i] if q in Q):
                # Only test this implication when the actual finite cofactor
                # meets its explicit sufficient cutoff.
                q,r=sel[i]
                if (N-i)//(q*r)<=U:assert i in smooth
        f=sum(len(sel[i]) for i in I if i not in smooth)
        # Distinct-rank/private-owner and factor constraints in tested sector.
        assert (N-3)%p==0 and 1<(N-3)//p<p
        assert all((N-i)%p for i in I if i!=3)
        for R in (1,2):
            C=set(smooth); retired=set()
            while True:
                fibers=defaultdict(set)
                for i in C:
                    for q,ks in fac[i]:
                        for t in ks:fibers[t].add(i)
                small=next((t for t,J in fibers.items() if len(J)<=R),None)
                if small is None:break
                assert small not in retired
                retired.add(small); C-=fibers[small]
            assert len(smooth-C)<=R*U
            assert all(len(J)>=R+1 for J in fibers.values())
            inside=Counter(q for i in C for q in sel[i])
            b=full-inside
            assert sum(b.values())==sum(len(sel[i]) for i in I if i not in C)
            assert sum(b.values())<=f+3*R*U
            # Exact finite inequality uses min A and max B of the actual
            # integer-scaled full weights, not the asymptotic .989/.1.012.
            G=[i for i in C if len(sel[i])==2]
            if not G:continue
            A=min(q*(full[q]-1) for i in G for q in sel[i])
            D=max(q*full[q] for i in G for q in sel[i])
            v=0; old=0; linear=0
            for i in G:
                q,r=sel[i]
                X=q*(full[q]-1); Z=r*(full[r]-1)
                d=q*b[q]; e=r*b[r]
                assert X-d>=0 and Z-e>=0
                v+=(X-d)*(Z-e); old+=X*Z
                linear+=X*e+Z*d
                assert not ((fibers[q]-{i}) & (fibers[r]-{i}))
                assert (X-d)*(Z-e)>=X*Z-X*e-Z*d
            assert linear<=D*D*sum(b.values())
            assert v>=old-linear>=A*A*len(G)-D*D*sum(b.values())
            assert 0<=v<=D*D*m
            checks+=1; centers+=len(G); losses+=(old>v)
    print("Y",Y,"heights",len(B),"nonempty checks",checks,
          "centers",centers,"actual weight loss cases",losses)

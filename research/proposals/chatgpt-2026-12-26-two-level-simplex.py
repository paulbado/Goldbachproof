#!/usr/bin/env python3
"""Integer/rational certificate for different sieve levels and simplex convolution.
NumPy convolution uses int64 only, with checked no-overflow bounds.
"""
from fractions import Fraction as F
from math import factorial
import numpy as np

R=10**12
W=10**6
M=300
NMAX=36

def up(x, den=R):
    return F(-((-x.numerator*den)//x.denominator),den)

def ceildiv(a,b): return (a+b-1)//b

def log2_series(x):
    z=(x-1)/(x+1)
    assert 0<=z<=F(1,3)
    return 2*sum((z**(2*k+1)/(2*k+1) for k in range(20)),F(0))+2*z**41/(41*(1-z*z))
LOG2=log2_series(F(2))
def log_upper(x):
    assert x>=1
    k=0
    while x>2:
        x/=2;k+=1
    return up(k*LOG2+log2_series(x))

def sieve_bounds(n=20000):
    # g=sF(s)/(2e^gamma), h=sf(s)/(2e^gamma).
    # upper g and lower h; both upper/lower auxiliary arrays used.
    gU=[R]*(20*n+1);gL=gU.copy()
    hU=[0]*(20*n+1);hL=hU.copy()
    for m in range(2*n+1,20*n+1):
        hU[m]=hU[m-1]+ceildiv(gU[m-n],m-n-1)
        hL[m]=hL[m-1]+gL[m-n-1]//(m-n)
        if m>3*n:
            gU[m]=gU[m-1]+ceildiv(hU[m-n],m-n-1)
            gL[m]=gL[m-1]+hL[m-n-1]//(m-n)
    G={F(i,2):F(2*gU[i*n//2],R) for i in range(4,19)}
    H={i:F(2*hL[i*n],i*R) for i in range(2,21)}
    return G,H

def weight_upper(u,k):
    # log((u+(k+1)/M)/(u+k/M)), up to integer multiple of 1/W.
    a=u.numerator; b=u.denominator
    if k==0:
        return ceildiv((v:=log_upper(1+F(b,M*a))).numerator*W,v.denominator)
    # z=b/(2*M*a+(2*k+1)*b) <=1/3.
    c=2*M*a+(2*k+1)*b
    return (ceildiv(2*W*b,c)+ceildiv(2*W*b**3,3*c**3)
          +ceildiv(2*W*b**5,5*c**3*(c*c-b*b)))

def tail_bounds(u):
    # n=j-1 variables, floor coordinates, sum <=1-(n+1)u
    w=np.array([weight_upper(u,k) for k in range(M)],dtype=np.int64)
    p=np.array([W],dtype=np.int64)
    a=[F(0)]*(NMAX+1)
    for n in range(1,NMAX+1):
        cap=(M*(1-(n+1)*u)).__floor__()
        if cap<0: break
        cap=min(cap,M-1)
        wk=w[:cap+1]
        assert int(p.sum())*int(wk.sum())<2**62
        conv=np.convolve(p,wk)[:cap+1]
        assert conv.min()>=0
        den=n*W
        p=(conv+den-1)//den
        a[n]=F(int(p.sum()),W)
    if (NMAX+2)*u>=1: rest=F(0)
    else:
        A=F(int(w.sum()),W)
        assert A < NMAX+2
        rest=up(A**(NMAX+1)/factorial(NMAX+1)/(1-A/(NMAX+2)))
    T={}
    for n in range(NMAX,0,-1):
        rest+=a[n]
        if n<=20: T[n]=rest
    return T

def case(tau,Js,G,H,penalties=()):
    # finite partition; all s chosen by exact minimum at left endpoint.
    x=tau-F(1,10**6);end=F(499899,10**6)
    totals={J:F(0) for J in Js}
    cells=0
    adapt={p:F(0) for p in penalties}; expo={p:F(0) for p in penalties}; maxJ={p:0 for p in penalties}
    regions={J:[] for J in Js}
    while x<end:
        y=min(end,F((x*R*102//100),R))
        assert y>x
        best={J:None for J in Js}
        for s in G:
            u=x/s
            ss=min(20,(F(999,1000)*s/y).__floor__())
            assert ss>=2
            error=max(F(0), (G[s]-s*H[ss])/x)
            T=tail_bounds(u)
            for J in Js:
                z=(up(error+T[J]),s,ss)
                if best[J] is None or z<best[J]: best[J]=z
        for J in Js:
            z,s,ss=best[J]
            totals[J]+=up((y-x)*z)
            if not regions[J] or regions[J][-1][1:]!=(s,ss):
                regions[J].append((x,s,ss))
        for penalty in penalties:
            c,J,s,ss=min((best[J][0]+penalty*(J-1),J,best[J][1],best[J][2]) for J in Js)
            adapt[penalty]+=up((y-x)*c)
            expo[penalty]+=(y-x)*(J-1)
            maxJ[penalty]=max(maxJ[penalty],J)
        x=y;cells+=1
    bottom=2*log_upper(F(5000,4999))
    top=8*tau/(F(333,1000)*(F(333,1000)-tau))
    reference=F(1,2)-F(1,10000)-tau
    ans={J:F(7,6)-reference-bottom-top-totals[J] for J in Js}
    print('tau',float(tau),'cells',cells,'results',[(J,float(totals[J]),float(ans[J])) for J in Js],flush=True)
    for penalty in penalties:
        margin=F(7,6)-reference-bottom-top-adapt[penalty]
        print('adaptive:',float(penalty),'margin',float(margin),'exposure',float(expo[penalty]),'maxJ',maxJ[penalty],flush=True)
        assert margin>F(1,100) and expo[penalty]<3
    return ans

def finite_checks():
    # Exhaustively test floor-grid containment and convolution multiplicity
    # with small rational lattice coordinates, independent of asymptotics.
    from itertools import product
    c=0
    for u in (F(1,11),F(1,17),F(1,23)):
        for n in range(1,5):
            for bins in product(range(5),repeat=n):
                for off in (F(0),F(1,7),F(6,7)):
                    vs=[u+(k+off)/10 for k in bins]
                    if sum(vs)<=1-u:
                        assert sum(bins)<= (10*(1-(n+1)*u)).__floor__()
                    c+=1
    print('exact floor-containment checks',c,flush=True)

if __name__=='__main__':
    G,H=sieve_bounds()
    print('G upper:',{str(s):float(v) for s,v in G.items()},flush=True)
    print('H lower:',{s:float(v) for s,v in H.items()},flush=True)
    tests=[(F(35,10000),{10:F(17,100),11:F(28,100)}),
           (F(2,1000),{12:F(40,100)}),
           (F(1,1000),{13:F(47,100),14:F(53,100)}),
           (F(5,10000),{15:F(56,100),16:F(59,100)}),
           (F(2,10000),{20:F(63,100)})]
    for tau,targets in tests:
        ans=case(tau,list(targets),G,H)
        for J,target in targets.items(): assert ans[J]>target,(J,ans[J],target)
    case(F(2,10000),list(range(2,21)),G,H,penalties=[F(1,5)])
    finite_checks()

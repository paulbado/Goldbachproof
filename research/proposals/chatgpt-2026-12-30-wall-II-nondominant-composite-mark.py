"""Rational lower certificate for the gain on canonical two-prime cofactors with residual up to p2^2.
Only the finite arithmetic inequalities and constants are checked here.
"""
from fractions import Fraction as F
from math import factorial
from random import Random
from sympy import nextprime, primerange, factorint
K0,K1=F(5,3),F(42,25)
c=F(5,24); eps=F(1,50); s0=F('1.295');s1=F('1.414');half=F(1,2)
step=F(1,1000); scale=10**12
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def down(x):return F(floor(scale*x),scale)
def up(x):return F(ceil(scale*x),scale)
def rawlog(x,n=14):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    l=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return l,l+2*z**(2*n+1)/((2*n+1)*(1-z*z))
ln2=rawlog(F(2))
def logbounds(x):
    assert x>=1
    k=0
    while x>2:
        x/=2;k+=1
    l,h=rawlog(x)
    return down(l+k*ln2[0]),up(h+k*ln2[1])
def expminus_lower(x):
    assert 0<=x<=F(1,2)
    return down(sum(((-x)**j/F(factorial(j)) for j in range(14)),F(0)))
def cells(a,b,mesh=step):
    while a<b:
        e=min(a+mesh,b);yield a,e;a=e
def smooth_old(K):
    a,b=K-s1,K-s0
    lo=hi=0
    for l,h in cells(a,b,F(1,20000)):
        fL=2*(K-h)/(half-l)*(1-logbounds(h/c)[1])
        fH=2*(K-l)/(half-h)*(1-logbounds(l/c)[0])
        lo+=floor(scale*(h-l)*fL);hi+=ceil(scale*(h-l)*fH)
    return F(lo,scale),F(hi,scale)

def gain(K, Kmax=None):
    if Kmax is None: Kmax=K
    a,b=K-s1,K-s0
    amax,bmax=Kmax-s1,Kmax-s0
    out=outold=0;used=0
    for l1,h1 in cells(c/2,c):
        for l2,h2 in cells(eps,h1):
            if h2>l1: continue
            tl,th=l1+l2,h1+h2
            if tl<=c or th>=b: continue
            xl,xh=max(a,tl),max(amax,th)
            B0l,B0h=min(b,tl+l2),min(bmax,th+h2)
            Bl,Bh=min(b,tl+2*l2),min(bmax,th+2*h2)
            if xh>=Bl: continue
            H0L=F(0)
            if xh<B0l:
                H0L=(K-half)*2*logbounds((half-xh)/(half-B0l))[0]+2*(B0l-xh)
            H1L=F(0)
            hstart=max(xh,B0h)
            if hstart<Bl:
                for j in range(4):
                    l=hstart+(Bl-hstart)*j/4;h=hstart+(Bl-hstart)*(j+1)/4
                    ratio=((l+h)/2-tl)/l2
                    assert 1<=ratio<=2
                    rhoL=max(F(0),1-logbounds(ratio)[1])
                    H1L+=(h-l)*2*(K-l)/(half-l)*rhoL
            alphaU=min(bmax-tl,h2);betaL=(half-th)/2
            if betaL<=alphaU:Fupper=F(1)
            else:Fupper=min(F(1),up(1/(1+logbounds(betaL/alphaU)[0])))
            def debit_upper(Bupper):
                if xl>=Bupper:return F(0)
                Aupper=2*logbounds((half-xl)/(half-Bupper))[1]
                u=min(Aupper,Fupper)
                return min(Kmax-half,(Kmax-half)*u+2*(half-xl)*(1-expminus_lower(u/2)))
            d0U=debit_upper(B0h);dU=debit_upper(Bh)
            oldGain=max(F(0),H0L-d0U)
            newGain=max(oldGain,H0L+H1L-dU)
            mass=(h1-l1)*(h2-l2)/(h1*h2)
            out+=floor(scale*mass*newGain);outold+=floor(scale*mass*oldGain)
            used+=1
    return F(out,scale),F(outold,scale),used

smoothmax=F(0)
for K in (K0,K1):
    g,gl,n=gain(K);sm=smooth_old(K)
    print("K",float(K),"gain >",float(g),"old-only >",float(gl),"cells",n,"old smooth",tuple(map(float,sm)),"new smooth upper",float(sm[1]-g),flush=True)
    smoothmax=max(smoothmax,sm[1])
gmin=F(10)
for j in range(4):
    ka=K0+(K1-K0)*j/4;kb=K0+(K1-K0)*(j+1)/4
    g,_,n=gain(ka,kb);gmin=min(gmin,g)
    print("uniform cell",float(ka),float(kb),"gain >",float(g), "cells",n,flush=True)
print("uniform gain >",float(gmin),flush=True)
wmax=K1-s0
convex_num=F(1,4)/wmax**2-2/wmax+5-2*logbounds(wmax/c)[1]
assert convex_num>0
print("uniform new smooth cap",float(smoothmax-gmin),"convexity numerator lower",float(convex_num),flush=True)
assert gmin>=F(".144677834224")
assert smoothmax-gmin<=F(".890710657369")

# Exact finite construction, deliberately non-dominant residuals.
rng=Random(2026123003);P=int(nextprime(10**8))
hits=nonempty=mult=0
for i in range(20000):
    t1=rng.uniform(.11,float(c)-.001);t2=rng.uniform(.025,t1)
    if t1+t2<=float(c):continue
    p1=int(nextprime(int(P**t1)));p2=int(nextprime(int(P**t2)))
    if p1<=p2 or p1**24>P**5 or p2**50<P:continue
    e=2*rng.randrange((p2-1)//2,(p2*p2+1)//2)+1
    if not(p2<=e<=p2*p2) or max(factorint(e))>p2:continue
    d=p1*p2;v=d*e
    s=rng.uniform(1.296,1.413)
    q=int(nextprime(int(P**(s/2)*rng.uniform(.85,.99))))
    r=int(nextprime(int(P**s/q)))
    ell=int(nextprime(rng.randrange(100,1000000)));N=ell+v*q*r
    if not (N%2==0 and N**3>=P**5 and N**25<=P**42 and q*q>P and r*r>P and q!=r and max(q,r)<=P and ell<=P):continue
    if not ((q*r)**200>=P**259 and (q*r)**500<=P**707 and d**24>P**5):continue
    n=N-ell
    assert n%(d*q*r)==0
    R=[int(j) for j in primerange(3,300) if j not in (p1,p2) and N%j!=0 and (d*int(j)**2)**2<=P and (j>p2 or (d*int(j))**200*P**259>N**200)]
    assert all(n%j for j in R)
    hits+=1;nonempty+=bool(R);mult+=e%p2==0
print("finite nondominant rows",hits,"nonempty forbidden gaps",nonempty,"repeated p2",mult,flush=True)
assert hits>100 and nonempty>0

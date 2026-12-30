"""Rational lower certificate for the gain on dominant two-prime cofactors.
Only the finite arithmetic inequalities and constants are checked here.
"""
from fractions import Fraction as F
from math import factorial
from random import Random
from sympy import nextprime, primerange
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
    if Kmax is None:Kmax=K
    a,b=K-s1,K-s0
    amax,bmax=Kmax-s1,Kmax-s0
    out=outlog=0;used=0
    # Domain: c>=t1>t2>=eps, t1+t2>c, max(a,t)<min(b,t+t2).
    for l1,h1 in cells(c/2,c):
        for l2,h2 in cells(eps,h1):
            if h2>l1:continue
            tl,th=l1+l2,h1+h2
            if tl<=c or th>=b:continue
            xl,xh=max(a,tl),max(amax,th)
            Bl,Bh=min(b,tl+l2),min(bmax,th+h2)
            if xh>=Bl:continue
            HL=(K-half)*2*logbounds((half-xh)/(half-Bl))[0]+2*(Bl-xh)
            Aupper=2*logbounds((half-xl)/(half-Bh))[1]
            alphaU=min(bmax-tl,h2);betaL=(half-th)/2
            if betaL<=alphaU:Fupper=F(1)
            else:Fupper=min(F(1),up(1/(1+logbounds(betaL/alphaU)[0])))
            u=min(Aupper,Fupper)
            Bupper=(Kmax-half)*u+2*(half-xl)*(1-expminus_lower(u/2))
            dU=min(Kmax-half,Bupper)
            gainL=max(F(0),HL-dU)
            logL=max(F(0),HL-(Kmax-half))
            mass=(h1-l1)*(h2-l2)/(h1*h2)
            out+=floor(scale*mass*gainL);outlog+=floor(scale*mass*logL)
            used+=1
    return F(out,scale),F(outlog,scale),used

smoothmax=F(0)
for K,goal in [(K0,F('.045')),(K1,F('.06'))]:
    g,gl,n=gain(K);sm=smooth_old(K)
    print("K",float(K),"gain >",float(g),"log only >",float(gl),"cells",n,"old smooth",tuple(map(float,sm)),"new smooth upper",float(sm[1]-g),flush=True)
    assert g>goal
    smoothmax=max(smoothmax,sm[1])

gmin=F(10)
for j in range(4):
    ka=K0+(K1-K0)*j/4;kb=K0+(K1-K0)*(j+1)/4
    g,_,n=gain(ka,kb);gmin=min(gmin,g)
    print("uniform cell",float(ka),float(kb),"gain >",float(g), "cells",n,flush=True)
print("uniform gain >",float(gmin),flush=True)
assert gmin>F(".045")
wmax=K1-s0
convex_num=F(1,4)/wmax**2-2/wmax+5-2*logbounds(wmax/c)[1]
assert convex_num>0
print("uniform new smooth cap",float(smoothmax-gmin),"convexity numerator lower",float(convex_num),flush=True)
assert smoothmax-gmin<F(".988")

# Exact finite construction of rows with a dominant canonical two-prime part.
# P~1e8 gives distinct mark primes comfortably below sqrt(P).
rng=Random(2026123002);P=int(nextprime(10**8))
hits=nonempty=0
for i in range(4000):
    # Both marks <=P^c. Choose cofactor d times a smaller odd residual.
    t1=rng.uniform(.115,float(c)-.001);t2=rng.uniform(.025,t1)
    if t1+t2<=float(c):continue
    p1=int(nextprime(int(P**t1)));p2=int(nextprime(int(P**t2)))
    if p1<=p2 or p1**24>P**5:continue
    u=2*rng.randrange(0,max(1,(p2-1)//2))+1
    if u>=p2:continue
    v=p1*p2*u;d=p1*p2
    s=rng.uniform(1.296,1.413)
    q=int(nextprime(int(P**(s/2)*rng.uniform(.85,.99))))
    r=int(nextprime(int(P**s/q)))
    ell=int(nextprime(rng.randrange(100,1000000)));N=ell+v*q*r
    if not (N%2==0 and N**3>=P**5 and N**25<=P**42 and q*q>P and r*r>P and q!=r and max(q,r)<=P and ell<=P):continue
    if not ((q*r)**200>=P**259 and (q*r)**500<=P**707 and d**24>P**5):continue
    n=N-ell;assert n%(d*q*r)==0 and v//d<p2
    # alpha exponent is min(log_P(p2), b-log_P(d));
    # r0 above smaller threshold via either exact inequality.
    R=[int(j) for j in primerange(3,300) if j not in (p1,p2) and N%j!=0 and (d*int(j)**2)**2<=P and (j>p2 or (d*int(j))**200*P**259>N**200)]
    assert all(n%j for j in R)
    hits+=1;nonempty+=bool(R)
print("finite dominant-pair rows",hits,"nonempty forbidden gaps",nonempty,flush=True)
assert hits>100

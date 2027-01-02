"""Exact arithmetic certificate for marked-gap square and bathtub cap.
No experiment certifies BV, a prime-distribution asymptotic, or Goldbach.
"""
from fractions import Fraction as F
from random import Random
from itertools import product
from math import factorial
from sympy import nextprime, primerange

K0,K1=F(5,3),F(42,25)
c=F(5,24); s0,s1=F('1.295'),F('1.414')
half=F(1,2); scale=10**12; step=F(1,20000)
def floor(q):return q.numerator//q.denominator
def ceil(q):return -floor(-q)
def down(q):return F(floor(scale*q),scale)
def up(q):return F(ceil(scale*q),scale)
def rawlog(r,n=16):
    assert 1<=r<=2
    z=(r-1)/(r+1)
    lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
ln2=rawlog(F(2))
def log_bounds(r):
    assert r>=1
    k=0
    while r>2:
        r/=2;k+=1
    l,h=rawlog(r)
    return down(l+k*ln2[0]),up(h+k*ln2[1])
def expminus_bounds(x):
    assert 0<=x<=1
    # alternating series; odd partial sum below, even above
    p=sum(((-x)**j/F(factorial(j)) for j in range(13)),F(0))
    return down(p-x**13/factorial(13)),up(p)
def cells(a,b):
    while a<b:
        e=min(a+step,b);yield a,e;a=e
def values(K,t):
    a,b=K-s1,K-s0
    x=max(a,t)
    if x>=b:return (F(0),F(0)),(F(0),F(0))
    lo,hi=log_bounds((half-x)/(half-b))
    Hlo,Hhi=2*(b-x)+2*(K-half)*lo,2*(b-x)+2*(K-half)*hi
    alpha,beta=b-t,(half-t)/2
    if alpha>=beta: fl=fh=F(1)
    else:
        l,h=log_bounds(beta/alpha)
        fl,fh=down(1/(1+h)),up(1/(1+l))
    ul,uh=max(F(0),min(fl,2*lo)),min(F(1),fh,2*hi)
    assert 0<=ul<=uh<=1
    el=expminus_bounds(ul/2)[1];eh=expminus_bounds(uh/2)[0]
    Bl=(K-half)*ul+2*(half-x)*(1-el)
    Bh=(K-half)*uh+2*(half-x)*(1-eh)
    old=(min(K-half,Hlo),min(K-half,Hhi))
    new=(max(F(0),min(K-half,Bl,Hlo)),min(K-half,Bh,Hhi))
    assert new[0]<=new[1] and old[0]<=old[1]
    return old,new
def integrate(K,which):
    lo=hi=0
    for a,b in cells(c,K-s0):
        lo+=floor(scale*(b-a)*values(K,b)[which][0]/b)
        hi+=ceil(scale*(b-a)*values(K,a)[which][1]/a)
    return F(lo,scale),F(hi,scale)
def smooth(K,theta):
    lo=hi=0
    for a,b in cells(K-s1,K-s0):
        l=2*(K-b)/(theta-a)*(1-log_bounds(b/c)[1])
        h=2*(K-a)/(theta-b)*(1-log_bounds(a/c)[0])
        assert 0<l<=h
        lo+=floor(scale*(b-a)*l);hi+=ceil(scale*(b-a)*h)
    return F(lo,scale),F(hi,scale)

for K in (K0,K1):
    old,new=integrate(K,0),integrate(K,1)
    print("K",float(K),"old",tuple(map(float,old)),"new",tuple(map(float,new)),"saving >",float(old[0]-new[1]),flush=True)
    assert old[0]-new[1]>F('.0125')
    if K==K0:assert new[1]<F('.550')
    else:assert new[1]<F('.614')
theta=F('.662')
assert 2-theta/(K1-s0)-log_bounds((K1-s0)/c)[0]<0
uniform=integrate(K1,1)[1]+smooth(K0,theta)[1]
print("smooth theta",float(theta),"uniform conditional leading cap",float(uniform),"gap",float(F(7,6)-uniform),flush=True)
assert uniform<F('1.165') and uniform<F(7,6)

# Exact check of the quadratic majorant and its product-law expectation;
# the product law is only a finite algebraic model for the BV main terms.
for R in ([3],[3,5],[5,7,11],[3,7,11,19],[5,11,13,17,23]):
    aa=[1/F(r-1) for r in R];G=1+sum((a/(1-a) for a in aa),F(0))
    lam=[1/((1-a)*G) for a in aa]
    mean=0
    for z in product((0,1),repeat=len(R)):
        prob=F(1)
        for j,a in zip(z,aa):prob*=a if j else 1-a
        value=(1-sum((j*l for j,l in zip(z,lam)),F(0)))**2
        assert value>=int(not any(z))
        mean+=prob*value
    assert mean==1/G
print("exact square expectations checked",5)

# Finite prime-labelled n=N-ell constructed at P approximately 10^8.
# Check actual pair rows cannot contain a prime of the forbidden gap.
# Enforce band boundaries by exact integer powers, not floating comparisons.
rng=Random(2026123001);P=int(nextprime(10**8))
hits=gap_hits=0
for i in range(1200):
    ss=rng.uniform(1.298,1.411);K=rng.uniform(1.668,1.678)
    tt=rng.uniform(max(float(c)+.005,K-ss-.11),K-ss)
    q=int(nextprime(int(P**(ss/2)*rng.uniform(.8,.99))))
    r=int(nextprime(int(P**ss/q)))
    p=int(nextprime(int(P**tt)))
    u=max(1,2*int(P**(K-ss-tt)/2)+1)
    ell=int(nextprime(rng.randrange(100,1000000)))
    N=ell+p*u*q*r
    if not (N%2==0 and N**3>=P**5 and N**25<=P**42 and q*q>P and r*r>P and q!=r and max(q,r)<=P and ell<=P):continue
    if not ((q*r)**200>=P**259 and (q*r)**500<=P**707 and p**24>P**5):continue
    n=N-ell;v=n//(q*r);assert v%p==0 and p**2>v
    R=[int(d) for d in primerange(3,200) if (p*int(d)**2)**2<=P and (p*int(d))**200*P**259>N**200 and N%int(d)!=0]
    assert all(n%d for d in R)
    hits+=1;gap_hits+=bool(R)
print("finite marked pair rows",hits,"nonempty forbidden gaps",gap_hits,flush=True)
assert hits>200 and gap_hits>10

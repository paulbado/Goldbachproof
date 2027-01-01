#!/usr/bin/env python3
"""Exact rational constants and graph checks; finite arithmetic diagnostics only."""
from fractions import Fraction as Q
from itertools import combinations
from math import log, isqrt
from random import Random

K0,K1,z,b1,u,h=Q(5,3),Q('1.6687'),Q('.92'),Q('.31'),Q('.072'),Q('.5')
a0=K0-z
Dhi=Q('.00133214')
W0=Q('.749')
def logb(x,n=20):
    assert x>=1
    y=(x-1)/(x+1)
    s=2*sum(y**(2*j+1)/Q(2*j+1) for j in range(n))
    return s,s+2*y**(2*n+1)/(Q(2*n+1)*(1-y*y))
def lmul(c,x):
    a,b=logb(x,50)
    return min(c*a,c*b),max(c*a,c*b)
A=6-K0
# G = integral_z^1 (t-z) 12/[t(A-3t)] dt.
m0,m1=lmul(-2*(h-u),h/(h-u))
g0,g1=lmul(-12*z/A,1/z)
r0,r1=lmul(12*(Q(1,3)-z/A),(A-3*z)/(A-3))
const=z*(1-b1)+(K0-u)*b1-(K0-h)+2*u
Del=(const+m0+g0+r0,const+m1+g1+r1)
assert Del[0]>0 and Del[1]<Dhi
assert 12*(1-z)**2/(2*z*(3-K1)**2)<Q('.025')
assert W0>K1-z and Q('.665')*(W0-a0)>Dhi
assert 2*a0>K1-h and K1-h<2*a0
assert K1-1<a0 and 3*(1-a0)<z
print('Delta0 exact interval rounded:',tuple(map(float,Del)))

# Reciprocal-prime density of unordered low-low pair exponents v in (.5,1):
# psi(v)=log(.5/(v-.5))/v, decreasing.
# Integer-rounded piecewise upper/lower integral bounds for both count and hinge.
S=10**18
def floorq(q): return q.numerator//q.denominator
def ceilq(q):return -floorq(-q)
def psi(v):
    l,r=logb(h/(v-h),16)
    return l/v,r/v
def integ(W,B,n=2500):
    dx=(B-W)/n
    countlo=counthi=hingelo=hingehi=0
    x=W;lo,hi=psi(x)
    for j in range(n):
        y=x+dx
        l2,h2=psi(y)
        countlo+=floorq(S*dx*l2);counthi+=ceilq(S*dx*hi)
        hingelo+=floorq(S*dx*(x-a0)*l2)
        hingehi+=ceilq(S*dx*(y-a0)*hi)
        x,lo,hi=y,l2,h2
    return ((Q(countlo,S),Q(counthi,S)),(Q(hingelo,S),Q(hingehi,S)))

for W,B,lowloss in [('.8234','1','.572'),('.791','.85','.065'),('.809','.9','.424')]:
    W,B=Q(W),Q(B); c,ex=integ(W,B)
    cap=Dhi/(W-a0)
    assert cap<c[0] and 1-cap/c[0]>Q(lowloss)
    print('count slab',float(W),float(B),'mean bracket',tuple(map(float,c)),'cap',float(cap),'loss>',float(1-cap/c[0]))
for W,B,lowmean,lowdeficit in [('.749','.809','.001360','.020'),('.749','.81','.001397','.046'),
                             ('.749','.82','.001784','.253'),('.749','1','.00726','.816'),
                             ('.818','.851','.001385','.037')]:
    W,B=Q(W),Q(B);c,ex=integ(W,B)
    assert ex[0]>Q(lowmean) and ex[0]>Dhi
    assert 1-Dhi/ex[0]>Q(lowdeficit)
    print('hinge slab',float(W),float(B),'mean bracket',tuple(map(float,ex)),'cap',float(Dhi),'loss>',float(1-Dhi/ex[0]))
assert max(K1-Q('.818'),Q('.851'))==Q('.851')

# Check graph charge on arbitrary feasible rational rows, independent of saturation/F.
rng=Random(12125); tests=active=stars=triangles=0
for _ in range(25000):
    K=K0+(K1-K0)*Q(rng.randrange(101),100); a=K-z
    j=rng.randrange(4)
    t=sum([Q(rng.randrange(5001,10001),10000) for _ in range(j)],Q(0))
    if t>K:continue
    w=K-t
    # Bias toward large low primes while respecting residual capacity.
    x=[];left=w
    for k in range(rng.randrange(1,10)):
        if left<=0:break
        xx=min(left,Q(rng.randrange(1,5001),10000))
        x.append(xx);left-=xx
    if rng.randrange(4)==0 and left>0:x.append(min(left,Q('.5')))
    edges=[(i,k) for i,k in combinations(range(len(x)),2) if x[i]+x[k]>a]
    H=sum((x[i]+x[k]-a for i,k in edges),Q(0))
    if j>=2: assert not edges
    elif j==1:
        assert H<=max(Q(0),z-t)
        assert all(set(e)&set(f) for e,f in combinations(edges,2))
        if edges:
            c=set(edges[0])
            for e in edges[1:]:c.intersection_update(e)
            if c:stars+=1
            else:
                assert len(edges)==3 and len(set(i for e in edges for i in e))==3
                triangles+=1
    else:
        assert H<=3*(1-a)<=z
    if edges:active+=1
    for W in [W0,Q('.818'),Q('.8234')]:
        hs=sum((x[i]+x[k]-a0 for i,k in combinations(range(len(x)),2) if x[i]+x[k]>W),Q(0))
        assert hs <= (W-a0)/(W-a)*H
    tests+=1
print('synthetic tests / active / stars / triangles',tests,active,stars,triangles)

# Actual prime-label rows finite diagnostics; all divisibility factors distinct.
def primes(n):
    p=bytearray(b'\x01')*(n+1);p[:2]=b'\0\0'
    for k in range(2,isqrt(n)+1):
        if p[k]:p[k*k::k]=b'\0'*((n-k*k)//k+1)
    return [k for k in range(n+1) if p[k]]
def fac(n,ps):
    f=[]
    for p in ps:
        if p*p>n:break
        if n%p==0:
            f.append(p)
            while n%p==0:n//=p
    if n>1:f.append(n)
    return f
rows=active=0
for P in [1009,3001,10007]:
    Nmin=int(P**float(K0));Nmax=int(P**float(K1))
    heights=sorted(set(2*(n//2) for n in range(Nmin+2,Nmax, max(2,(Nmax-Nmin)//12))))
    ps=primes(P); lp=log(P)
    for N in heights:
        K=log(N)/lp; a=K-float(z)
        if not float(K0)<=K<=float(K1):continue
        for ell in ps[1:]:
            f=fac(N-ell,ps)
            x=[log(p)/lp for p in f if p*p<=P]
            t=[log(p)/lp for p in f if p*p>P and p<=P]
            H=sum(max(0,xx+yy-a) for xx,yy in combinations(x,2))
            if len(t)>=2:assert H<1e-10
            elif len(t)==1:assert H<=max(0,float(z)-t[0])+1e-10
            else:assert H<=float(z)+1e-10
            active+=H>1e-10;rows+=1
print('actual rows / active',rows,active)

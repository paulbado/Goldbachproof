#!/usr/bin/env python3
"""Exact checks of CRT interaction obstruction; not a prime distribution proof."""
from fractions import Fraction as F
from math import prod, log, sqrt, isqrt
from itertools import combinations
from random import Random
import numpy as np

c=F(53,1000); K=F(16687,10000)
mu = c*c/2
sigma = c**3/6-c**4/8
gain = mu+8*sigma
assert mu==F(2809,2000000)
assert gain>F(159,100000)
assert 1-8*c*K>F(28,100)
assert 1+8*(K*K/4+mu)<F(66,10)
density=(F(159,100000)-F(155,100000))/(F(7,10)-F(155,100000))
assert density>F(57,1000000)>F(5,100000)
u0=F(1,40)
covered=u0*u0/2 +(c-u0)/30 -(c*c-u0*u0)/6
outside=mu-covered
assert outside>F(52,100000)
bt_floor=mu+3*outside
cap=1+(F(145,100000)-mu)/outside
assert bt_floor>F(29,10000)
assert cap<F(109,100)
print('Constants:',float(mu),float(sigma),float(gain),float(density),
      'Maynard ideal covered/outside=',float(covered),float(outside),
      'perfect+BT floor=',float(bt_floor),'required complement cap=',float(cap))

# Exact CRT check: all 15,015 residues of a five-prime period, use common
# integer denominator to avoid roundoff. Choose distinct bipartite prime
# endpoints; signs and Fourier Ramanujan product are checked directly.
primes=[3,5,7,11,13]
pairs=[(p,r) for p in [3,5] for r in [7,11,13]]
period=prod(primes)
weighted=[(p,r,F(p*r+1,1000)) for p,r in pairs]
den=period*1000
num_mu=0; num_G=0; num_GV=0; num_G2=0
for n in range(period):
    V=0; G=0
    for p,r,w in weighted:
        i=int(n%p==0); j=int(n%r==0)
        vd = w*i*j
        gd=w*(F(i)-F(1,p))*(F(j)-F(1,r))
        # Ramanujan formula, equal to Fourier primitive sum divided by pr.
        assert gd==w*F((p*i-1)*(r*j-1),p*r)
        assert (vd*den).denominator==1 and (gd*den).denominator==1
        V+=int(vd*den); G+=int(gd*den)
    num_mu+=V; num_G+=G; num_GV+=G*V; num_G2+=G*G
mu0=sum(w/(p*r) for p,r,w in weighted)
sig0=sum(w*w*F(p-1,p*p)*F(r-1,r*r) for p,r,w in weighted)
assert F(num_mu,den*period)==mu0
assert num_G==0
assert F(num_GV,den*den*period)==sig0
assert F(num_G2,den*den*period)==sig0
print('Exact CRT period:',period,'mean and mixed second moment PASS')

# General finite CRT rounding, even N block, actual N−ell shifts.
rng=Random(20270101)
for _ in range(200):
    ell=rng.randrange(3,1000,2)
    start=rng.randrange(2000,5000,2)
    H=rng.randrange(20,500)
    p,r,w=rng.choice(weighted)
    s,t,w2=rng.choice(weighted)
    observed=F(0)
    for N in range(start,start+2*H,2):
        n=N-ell
        observed+=(F(int(n%p==0))-F(1,p))*(F(int(n%r==0))-F(1,r))\
                  *int(n%s==0)*int(n%t==0)*w*w2/H
    expected=w*w2*F(p-1,p*p)*F(r-1,r*r) if (p,r)==(s,t) else F(0)
    assert abs(observed-expected)<=4*w*w2/H
print('Finite even-height rounding: 200 trials PASS')

# Diagnostics at executable scales, c=.25 (not the main c=.053 theorem).
# At small P the exact target c=.053 would leave no eligible odd prime p.
P=10007
a=np.ones(P+1,dtype=bool)
a[:2]=False
for i in range(2,isqrt(P)+1):
    if a[i]: a[i*i::i]=False
ells=np.flatnonzero(a)[1:] # delete 2
ll=np.flatnonzero(a[:isqrt(P)+1])[1:]
cf=.25
small=[int(p) for p in ll if p<=P**cf]
dps=[(p,int(r)) for p in small for r in ll if r>p and p*r>sqrt(P)]
weights=np.array([log(p)*log(r)/log(P)**2 for p,r in dps])
muF=sum(w/(p*r) for (p,r),w in zip(dps,weights))
sigF=sum(w*w*(1/p-1/p**2)*(1/r-1/r**2) for (p,r),w in zip(dps,weights))
alpha=1.5
Kmax=log(2*P**(5/3))/log(P)
recipsmall={p:sum(log(int(r))/log(P)/int(r) for pp,r in dps if pp==p) for p in small}
reciplarge={int(r):sum(log(p)/log(P)/p for p,rr in dps if rr==r) for r in ll}
capF=max(max(recipsmall.values()),max(reciplarge.values()))
assert 1-alpha*capF*Kmax>0
Nlo=int(np.ceil(P**(5/3)/2))*2
Nhi=int(np.floor(2*P**(5/3)/2))*2
stats=[]; masses=[]; raw=[]
for _ in range(500):
    N=rng.randrange(Nlo,Nhi+1,2)
    n=N-ells
    v=np.zeros(len(ells)); g=np.zeros(len(ells)); other=np.zeros(len(ells))
    for (p,r),w in zip(dps,weights):
        Ip=(n%p==0).astype(float)
        Ir=(n%r==0).astype(float)
        v+=w*Ip*Ir
        g+=w*(Ip-1/p)*(Ir-1/r)
        other+=w*(Ip/r+Ir/p)
    assert np.max(abs(g-v+other-muF))<1e-12
    f=1+alpha*g
    assert np.min(f)>=1-alpha*capF*Kmax-1e-12
    assert np.max(v)<=Kmax*Kmax/4+1e-12
    h=f/f.mean()
    assert abs(h.sum()-len(ells))<1e-9 and np.min(h)>0
    stats.append((h*v).mean()); raw.append((f*v).mean()); masses.append(f.mean())
print('Actual-prime-label finite diagnostic: P=',P,'c=',cf,'pair count=',len(dps),
      'heights=',len(stats),'mean raw=',np.mean(raw),'CRT expectation=',muF+alpha*sigF,
      'normalized mean=',np.mean(stats),'base=',muF,'mass mean=',np.mean(masses))
print('ALL CHECKS PASS; finite diagnostics not a proof of asymptotics.')

#!/usr/bin/env python3
"""Exact certificates plus non-probative numerical diagnostics for Ω note."""
from fractions import Fraction as F
import math, random

K0, K1 = F(5,3), F(42,25)
lam = F(1,68)
anchors = [(F(23,30), F(10000,799)), (F(1533,2000), F(20000,1599))]

def F_single(k,a,t):
    b=k-a; d=k-2*a
    if t<a: return F(1)
    if t>b: return F(0)
    x=(t-a)/d
    return b/d+lam*(a/d*(2*x-1)+3*x*x-2*x)

def h(k,a,t):
    d=k-2*a
    if t<a or t>k-a: return F(0)
    return t/d*(1+lam*(2*(t-a)/d-1))

for a,cap in anchors:
    d=K0-2*a; b=K0-a
    hpp=12/(5-K0-2*a)
    f0=1+(1-lam)*a/d
    print('anchor',a,'H++ min margin',float(hpp-f0),'relative pair cap',K0/d+lam, float(K0/d+lam))
    assert K0/d+lam<cap
    assert f0<hpp
    assert F(2,15)<=d and K1-2*a<=F(3,20)
    assert K1-a<1
    assert a+F(1,2)>K1-F(1,2)
    assert lam*(2*a/d+4)<F(1,4)
    assert 24*F(2,15)/F(11,6)**2>F(9,10)
    assert b/d*(1+lam)<7<2/(1-a)
    assert 2*F(707,500)*(F(707,500)-F(1291,1000))<F(348,1000)
    assert 2 < 2/(F(1,2)-(K0-F(341,250)))-F(19683,10000)
    count=0
    for j in range(51):
        k=K0+(K1-K0)*j/50
        for i in range(201):
            t=F(1,2)+F(i,400)
            s=F_single(k,a,t)
            assert s<=12/(5-k-2*t)
            if t<1: assert s<=2/(1-t)
            count+=1
    # Independently seek counterexample on pair cap across exact rational points,
    # including the anchor boundaries and near the upper u+t=K line.
    rng=random.Random(3112)
    for j in range(20000):
        k=K0+(K1-K0)*F(rng.randrange(10001),10000)
        u=F(rng.randrange(5000,10001),10000)
        t=F(rng.randrange(5000,10001),10000)
        if F(1,2)<u<t<1 and u+t<k:
            assert h(k,a,u)+h(k,a,t)<cap
            count+=1
    print('exact sampled single/pair cap checks',count)

# exact rational tail sufficient margin
T=F(911,1000); x=(5-K0-2*T)/(3-K0)-1
assert x==F(267,2000)
gap=K0-T-6*(x-x*x/2+x*x*x/3)
assert gap==F(40498511,12000000000)
assert gap-F(1,1000)>F(1,500)
assert 12*(1-T)<3-2*T
T0=F(91,100); x0=(5-K0-2*T0)/(3-K0)-1
# even four-term lower alternating log polynomial suffices for negativity.
assert K0-T0-6*sum((-1)**(j+1)*x0**j/j for j in range(1,5)) < -F(3,1000)
print('R911 exact lower gap',gap,float(gap),'after .001 slack',float(gap-F(1,1000)))

# Model diagnostics: Monte Carlo of low weighted mass and truncated pair count
# (not a proof, all analytic constants certified above).
rng=random.Random(20261231)
for a,_ in anchors:
    af=float(a); k=float(K0); d=k-2*af
    nrows=60000; low=0.; high=0.; test_1=0.; test_2=0.
    for _ in range(nrows):
        while True:
            x=rng.random()
            if rng.random() <= (1+float(lam)*(2*x-1))/(1+float(lam)):
                break
        t=af+d*x
        c=k-t; marks=[t]
        while c>1e-10:
            v=rng.random()*c
            marks.append(v); c-=v
        assert max(marks)<1 and abs(sum(marks)-k)<2e-10
        assert sum(v>.5 for v in marks)<=2
        low+=sum(v for v in marks if v<=.5)
        high+=sum(v for v in marks if v>.5)
        A=sum(.64<v<=.7 for v in marks)
        B=sum(.27<v<=.3 for v in marks)
        C=sum(.38<v<=.42 for v in marks)
        test_1+=A
        test_2+=B*C # B+C<=.72<.7665
    print('MC anchor',a,'low',low/nrows,'high',high/nrows,
          'single [.64,.7]',test_1/nrows,'target',math.log(.7/.64),
          'pair [.27,.3]x[.38,.42]',test_2/nrows,'target',math.log(.3/.27)*math.log(.42/.38))

# Finite arithmetic searches of the *hypothetical* R911, not a test of its
# eventual quantifiers. 4 heights per P, 41 offsets in each P-length band.
PI=100003
sieve=bytearray(b'\x01')*(PI+1); sieve[:2]=b'\x00\x00'
for p in range(2,math.isqrt(PI)+1):
    if sieve[p]: sieve[p*p::p]=b'\x00'*((PI-p*p)//p+1)
primes=[p for p in range(2,PI+1) if sieve[p]]
for P in (997,5003,20011,100003):
    assert sieve[P]
    smallq=[(q,math.log(q)) for q in primes if math.isqrt(P)<q<=P**.911]
    best=(0.,None,None); worstgap=100.; ctr=0
    for K in (5/3,42/25,1.75,1.90):
        N0=2*math.ceil(P**K/2)
        for j in range(41):
            N=N0+2*int(j*P/82)
            val=0.
            for q,w in smallq:
                r=N%q
                # q odd; count every prime ell≥3, excluding prime 2.
                if r==0: r=q
                if r==1: r+=q
                if r%2==0: r+=q
                val+=w*sum(sieve[ell] for ell in range(r,P+1,2*q))
            val/=P
            if val>.412: ctr+=1
            if val>best[0]: best=(val,N,math.log(N)/math.log(P))
    print('finite R911 search P',P,'164 N samples, max(val,N,K)',best,'val>.412 count',ctr)

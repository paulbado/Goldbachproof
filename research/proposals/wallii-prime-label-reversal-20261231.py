#!/usr/bin/env python3
"""Exact exponent margins, harmonic integrals, finite reversal identity.
Finite diagnostics are not a proof of the asymptotic estimates."""
from fractions import Fraction as F
from math import isqrt
from random import Random
Kmin=F(5,3); s0=F(597,400); d=F(1,3000); u0=F(9,16)
C=F(20000,1599); a=s0/2;c=s0-u0;eps=mesh=F(1,10**6)
# K upper, low-angular cutoff, certified good fraction lower.
bands=[
(Kmin+F(1,10000),F('.7695'),F('.5968')),
(Kmin+F(1,1000),F('.7705'),F('.5927')),
(F('1.67'),F('.7732'),F('.5811')),
(F('1.675'),F('.779'),F('.5514')),
(F('1.68'),F('.7847'),F('.5140'))]
D=10**15

def log_bracket(x,n=8):
    assert x>=1
    z=(x-1)/(x+1);w=z;y=F(0)
    for j in range(n):y+=2*w/(2*j+1);w*=z*z
    return y,y+2*w/((2*n+1)*(1-z*z))
def ceilq(q):return -((-q.numerator*D)//q.denominator)
def harmonic_upper(lo,hi,ratio,inc,panels=10000):
    assert lo<hi
    step=(hi-lo)/panels; num=0
    for i in range(panels):
        l=lo+i*step;r=l+step
        upper=log_bracket(ratio(r if inc else l))[1]
        num+=ceilq(step*upper/l)
    return F(num,D)
for K,tau,target in bands:
    b=(K-d)/2
    e1=1-K+(F(13,15)-eps)*(tau-mesh)
    e2=2*(u0-mesh)-(K-(tau-mesh))
    assert min(e1,e2)>0 and 2*mesh<d/2
    assert a<tau<b<c<1 and 2*tau<Kmin-d
    r1=lambda t:t/(s0-t)
    r2=lambda t:(K-d-t)/(s0-t)
    r3=lambda t:(K-d-t)/u0
    low=harmonic_upper(a,tau,r1,True)
    high=sum([harmonic_upper(tau,b,r1,True),
              harmonic_upper(b,c,r2,True),
              harmonic_upper(c,F(1),r3,False)])
    cap=C*low; threshold=F('.149')-cap
    assert threshold>0
    good=1-high/threshold
    assert good>target,(K,good,target)
    print('Kmax',K,'tau',tau,'margins',e1,e2,
          'low',low,'high',high,'cap',float(cap),'good',float(good),'certified',target)

# Exact deterministic reversal: arbitrary real weights can be reduced to
# integers for this diagnostic; sample signed integers on every odd n.
def primes(n):
    s=bytearray(b'\x01')*(n+1);s[:2]=b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if s[p]:s[p*p:n+1:p]=b'\x00'*((n-p*p)//p+1)
    return [n for n,b in enumerate(s) if b]
rng=Random(90421)
tests=0
for P in [101,1009,3001,10007]:
    ell=primes(P)[1:]
    for j in range(25):
        X=rng.randrange(P**2,2*P**2);Y=rng.randrange(1,1+isqrt(P))
        E=[N for N in range(X,X+Y) if N%2==0]
        an={n:rng.randrange(-6,7) for n in range(X-P,X+Y) if n%2}
        sum1=sum(an[N-l] for N in E for l in ell)
        sum2=sum(a*sum(X<=n+l<X+Y for l in ell) for n,a in an.items())
        assert sum1==sum2
        tests+=1
print('exact signed reversal cases',tests)

# Actual high prime pairs with static and moving clipping (exact integer comparisons).
from sympy import integer_nthroot,factorint
def rootfloor(x,k):return int(integer_nthroot(x,k)[0])
def clip(N,P):return rootfloor(N**3000//P,3000)
tau=F('.7847');hits=0;windows=0
for P in [1009,3001,10007]:
    ell=primes(P)[1:]; Y=max(3,rootfloor(P,5)); smallest=rootfloor(P**9,16)
    topcut=rootfloor(P**tau.numerator,tau.denominator)
    smin=rootfloor(P**597,400);lower=rootfloor(P**5,3)+1;upper=rootfloor(P**42,25)
    assert upper-lower>Y
    for X in [lower,(lower+upper-Y)//2,upper-Y+1]:
        E=[N for N in range(X,X+Y) if N%2==0]
        # For each odd n, find unique qualifying pair in the enlarged static polygon.
        a={}
        largeclip=clip(X+Y-1,P); smallclip=clip(X,P)
        for n in range(X-P,X+Y):
            if n%2==0:continue
            ql=sorted(q for q in factorint(n) if smallest<q<=P)
            qq=[q*r for i,q in enumerate(ql) for r in ql[i+1:]
                    if r>topcut and smin<q*r<=largeclip]
            assert len(qq)<=1
            if qq:a[n]=qq[0]
        cp={N:clip(N,P) for N in E}
        exact=sum(a.get(N-l,largeclip+1)<=cp[N] for N in E for l in ell)
        # Independent label-wise exact factors and moving clip.
        independent=0
        for N in E:
            for l in ell:
                pp=sorted(q for q in factorint(N-l) if smallest<q<=P)
                independent+=sum(smin<q*r<=cp[N] and r>topcut for i,q in enumerate(pp) for r in pp[i+1:])
        assert independent==exact
        below=sum(sum(X<=n+l<X+Y for l in ell) for n,d0 in a.items() if d0<=smallclip)
        above=sum(sum(X<=n+l<X+Y for l in ell) for n in a)
        assert below<=exact<=above
        print('finite',P,'window',X,'Y',Y,'sum incidences',exact,'clip sandwich',below,above)
        hits+=len(E)*len(ell);windows+=1
print('actual row/height comparisons',hits,'windows',windows)

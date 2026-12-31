#!/usr/bin/env python3
"""Exact exponent margins, harmonic integrals, finite reversal identity.
Finite diagnostics are not a proof of the asymptotic estimates."""
from fractions import Fraction as F
from math import isqrt
from random import Random
Kmin=F(5,3); s0=F(597,400); d=F(1,3000); u0=F(9,16)
C=F(20000,1599); a=s0/2;c=s0-u0;eps=mesh=F(1,10**6)
# K upper, low-angular cutoff, certified good fraction lower.
bands=[(F("1.6775"),F(".8132"),F(".1464")),(Kmin+F(".001"),F(".8014"),F(".1165"))]
D=10**15

def log_bracket(x,n=8):
    assert x>=1
    z=(x-1)/(x+1);w=z;y=F(0)
    for j in range(n):y+=2*w/(2*j+1);w*=z*z
    return y,y+2*w/((2*n+1)*(1-z*z))
def ceilq(q):return -((-q.numerator*D)//q.denominator)
def harmonic_upper(lo,hi,ratio,inc,panels=3000):
    assert lo<hi
    step=(hi-lo)/panels; num=0
    for i in range(panels):
        l=lo+i*step;r=l+step
        upper=log_bracket(ratio(r if inc else l))[1]
        num+=ceilq(step*upper/l)
    return F(num,D)
for K,tau,target in bands:
    b=(K-d)/2
    e1=1-K+(F(5,6)-eps)*(tau-mesh)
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
    cap=C*low; total=cap+high
    assert total<target,(K,total,target)
    print('Kmax',K,'tau',tau,'margins',e1,e2,
          'low',low,'high',high,'cap',float(cap),'sum',float(total),'certified',target)


# Finite exact residue transfer algebra, including non-unit odd target residues.
from math import gcd
checks=0
for d0 in range(2,101,2):
 for q in range(1,d0):
  if gcd(q,d0)>1: continue
  for a0 in range(1,d0,2):
   units=[b for b in range(d0) if gcd(b,d0)==1]
   for b in units:
    v=(a0*pow(q*b,-1,d0))%d0
    assert v%2==1 and q*b*v%d0==a0
    checks+=1
print("residue lift identities",checks)

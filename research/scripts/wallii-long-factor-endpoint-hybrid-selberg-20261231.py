#!/usr/bin/env python3
# Rational regressions, not prime-distribution or convergence evidence.
from fractions import Fraction as F
from itertools import product
from random import Random
D=F("0.00001")
tau=F(".99998")
def params(K,t):
 h=K-1+D
 l=1-K/2-F(".0002")
 L=2*(t-h)-F(".004") if t<=tau else 1-K/2-F(".005")
 return h,l,L
def plus(x):return max(x,F(0))
r=Random(2212)
mn={}
def chk(key,slack):
 assert slack>0,(key,slack)
 mn[key]=min(mn.get(key,slack),slack)
Klo=F(5,3);Khi=F("1.68")
for K in [Klo,F("1.667"),Khi]:
 for t in [F(".70"),F(".865"),F(".95"),F(".99"),tau,F(".99999"),F(1)]:
  h,l,L=params(K,t);y=L+F(".002")
  chk("lambdaR positive",L)
  chk("y<h",h-y)
  chk("y<t",t-y)
  chk("q>lambda",F(".167")-l)
  # interior basic sieve for a+beta>= eps
  e0=F(".00001")
  for a,beta in [(e0,0),(0,e0),(l,0),(0,l)]+[(l*F(i,20),l*(1-F(i,20))) for i in range(21)]:
   E=(plus(2*a+h-K+t+beta)+plus(2*a+h-t))/2-a-beta
   if t<=tau:chk("interior large conductors",-E)
   else:chk("endpoint r-tail all conductors",F(".001")-E)
   E_lo=(plus(2*a+F(".0001")-K+t+beta)+plus(2*a+F(".0001")-t))/2-a-beta
   chk("low freq large conductors",-E_lo)
  if t<=tau:
   chk("interior tiny B square",-(F(".00001")+2*h-2*t+y))
   assert K-t-F(".00001")-h>=0
  else:
   for a,beta in [(0,0),(l,0),(0,l)]+[(l*F(i,20),l*(1-F(i,20))) for i in range(21)]:
    E=(plus(2*a+h-K+t+beta)+3*a+2*h-2*t+y)/2-a-beta
    chk("endpoint small-j all conductors",-E)
for i in range(20000):
 K=Klo+(Khi-Klo)*F(r.randrange(10001),10000)
 t=F(".70")+(F(".99998")-F(".70"))*F(r.randrange(10001),10000) if i%2 else tau+(1-tau)*F(r.randrange(10001),10000)
 h,l,L=params(K,t);y=L+F(".002")
 A=l*F(r.randrange(10001),10000)
 a=A*F(r.randrange(10001),10000);b=A-a
 # same checks, including both-active region
 E=(plus(2*a+h-K+t+b)+plus(2*a+h-t))/2-a-b
 if t<=tau and A>=F(".00001"):chk("interior large conductors",-E)
 if t>tau:
  chk("endpoint r-tail all conductors",F(".001")-E)
  chk("endpoint small-j all conductors",-(plus(2*a+h-K+t+b)+3*a+2*h-2*t+y)/2+a+b)
print("Margins:", {k:(str(v),float(v)) for k,v in mn.items()})
for K in [Khi,F("1.667")]:
 l=1-K/2-F(".0002");L=1-K/2-F(".005");u0=F(".5625")
 mass=4/(l*L)*(1-tau)*(K-F(1,3000)-tau-u0)/u0
 print("upper mass for K<=",K,"=",mass,float(mass),"weighted",float(K*mass))
 assert mass<F(".0007")
 assert K*mass<F(".0012")

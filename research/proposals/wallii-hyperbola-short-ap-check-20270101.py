"""Exact rational certificates and finite local Fourier smoke tests."""
from fractions import Fraction as F
from math import gcd,prod,pi
from cmath import exp
from itertools import combinations
import random
rng=random.Random(202701011303)
for a,b,e,s,t,bv in [(F(5,3),F('1.684'),F('.013'),F('.398'),F('.5844'),False),(F(5,3),F('1.6697'),F('.01392'),F('.40458'),F('.5833'),True),(F('1.6697'),F('1.69'),F('.01304'),F('.39098'),F('.5833'),True)]:
 assert s+b/3<1 and 2*s+b-3*(1-e)/2<1 and s+2-a<1 and s<a/3 and b<2*(1-e) and (1-2*e)/a<=t
 margin=a-1+(e if bv else -2*e*e/(1-e))-8*e/s**2
 assert margin>F(1,5000)
 print(a,b,float(margin),float((1-2*e)/a))
c=F(71,500);d=F(1,5000);kap=F(1,10000);w=F(1,12);cap=(1+2*d)*4*c*w/((1-c)*w-kap)
e=c/6
assert F(2,3)-2*e**2/(1-e)-cap>F(23,10000) and F(3,5)*(1-2*e)==F(1429,2500)
print("fixed short AP",float(cap))
root_trials=fourier_trials=0
for k in range(1,4):
 for pp in combinations([2,3,5,7,11],k):
  d=prod(pp)
  for N in [0,1,2,3,6,30,210,rng.randrange(1,100000)]:
   roots=[[q for q in range(d) if q*(N-b*q)%d==0] for b in range(d)]
   assert sum(map(len,roots))==prod(2*p-1 for p in pp)
   root_trials+=1
   for f in [0,1,2,3,5,6,10,d-1]:
    W=[sum(exp(-2j*pi*f*q/d) for q in row) for row in roots]
    assert sum(abs(x)**2 for x in W)/d<=4**k*gcd(gcd(d,N),f)+1e-7
    if d<100:
     Wh=[sum(W[b]*exp(-2j*pi*j*b/d) for b in range(d))/d for j in range(d)]
     assert sum(abs(x) for x in Wh)<=2**k*(d*gcd(gcd(d,N),f))**.5+1e-7
    fourier_trials+=1
for _ in range(10000):
 N=rng.randrange(20,10000);Y=rng.randrange(5,N-2); b=rng.randrange(1,100);d=rng.randrange(1,40);r=rng.randrange(d)
 n1=N-Y-1;n2=N-3
 assert (n2-b*r)//(d*b)-(n1-b*r)//(d*b)==sum(q%d==r for q in range(n1//b+1,n2//b+1))
print("density trials",root_trials,"Fourier smoke tests",fourier_trials,"floor tests",10000)
kap=delta=F(1,10**6)
lo=F(19,300);hi=F(1,6)
def cap_upper(c,w):
 r=5*c*w/(6*(w-kap))
 assert 0<r<1
 return (1+2*delta)*F(24,5)*(sum(r**j/j for j in range(1,8))+r**8/(8*(1-r)))
c=F(31,200);C=cap_upper(c,lo);e=c*hi
assert C<F(663875,10**6) and F(2,3)-2*e*e/(1-e)-C>F(14,10000)
assert F(3,5)-c/5==F(569,1000)
c=F(161,1000);C=cap_upper(c,hi)
assert C<F(691508,10**6) and F(2,3)+c*hi-C>F(199,100000)
r=5*c*lo/(6*(lo-kap))
Bprime=(1+2*delta)*F(24,5)*5*c*kap/(6*(lo-kap)**2*(1-r))
assert Bprime<F(1,5000) and -1+c+Bprime<0
assert F(3,5)-c/5==F(2839,5000)
for N in [10000,30000,50000]:
 Y=500;delta=F(1,200)
 for x in [F(250),F(300),F(400),F(500)]:
  H=x*Y/N;h=(1+2*delta)*H;starts=[]
  for b in range(1,N+1):
   t=F(N,b)
   if x<=t<(1+delta)*x:
    aa=F(N-Y,b);aa2=F(N,b)
    assert aa-delta*H>=x/2 and aa<=2*x and aa-delta*H+h>=aa2
    starts.append(aa)
  for aa,bb in zip(starts,starts[1:]):assert aa-bb>=x*x/(8*N)
print('adaptive log rational cap and derivative, endpoint enclosures passed')
for r, lim in [(F(73625,569991),F(663876,10**6)),(F(8750,65217),F(691509,10**6))]:
 assert F(2500005,2500000)*F(24,5)*(sum(r**j/j for j in range(1,8))+r**8/(1-r))<lim

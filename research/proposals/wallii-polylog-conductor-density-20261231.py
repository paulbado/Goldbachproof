#!/usr/bin/env python3
"""Outward rational certificates and finite block-convolution identities.
No finite diagnostic is used to establish any analytic asymptotic."""
from fractions import Fraction as F
from random import Random
s=F(597,400); d=F(1,3000); u=F(9,16); a=s/2;c=s-u
cap=F(20000,1599)
eps=mesh=F(1,10**6); M=10**15
data=[
 (F(5,3)+F('.0001'),F('.9787'),F('.794'),F('.9786'),F('.1482')),
 (F(5,3)+F('.001'),F('.9793'),F('.79435'),F('.9792'),F('.1482')),
 (F('1.67'),F('.9807'),F('.79543'),F('.9806'),F('.1482')),
 (F('1.675'),F('.9837'),F('.79773'),F('.9836'),F('.1482')),
 (F('1.6775'),F('.9852'),F('.79889'),F('.9851'),F('.1482')),
 (F('1.68'),F('.9867'),F('.80004'),F('.9866'),F('.1482'))]
def logup(x,n=8):
    assert x>=1
    z=(x-1)/(x+1); w=z;y=F(0)
    for j in range(n): y+=2*w/(2*j+1);w*=z*z
    return y+2*w/((2*n+1)*(1-z*z))
def ceilq(v): return -((-v.numerator*M)//v.denominator)
def upper(l,h,ratio,increasing,panels=3000):
    step=(h-l)/panels
    assert step>0
    total=0
    for j in range(panels):
        x=l+j*step; y=x+step
        total+=ceilq(step*logup(ratio(y if increasing else x))/x)
    return F(total,M)
for K,rho,tau,theta,target in data:
    b=(K-d)/2
    margins=[rho-K+(F(13,15)-eps)*(tau-mesh),
             2*(u-mesh)-K+(tau-mesh),rho-theta-mesh,
             rho-F(5,8)-eps,1-rho]
    assert min(margins)>0
    assert a<tau<b<c<theta<1 and 2*mesh<d/2
    assert 2*tau<F(5,3)-d
    r1=lambda t:t/(s-t)
    r2=lambda t:(K-d-t)/(s-t)
    r3=lambda t:(K-d-t)/u
    low=upper(a,tau,r1,True)
    middle=upper(tau,b,r1,True)+upper(b,c,r2,True)+upper(c,theta,r3,False)
    top=upper(theta,F(1),r3,False)
    val=cap*(low+top)+middle
    assert val<target<F('.149'),(K,val,target)
    print('K,rho,tau,theta',K,rho,tau,theta,'margins',[str(m) for m in margins],
          'low,middle,top',low,middle,top,'total',float(val),'cert',target)

# Fixed exponent checks for the three density ranges and Type-II slack.
A=F(30,13); a=F(1,200)
assert 3/(2-F(7,10))==A
assert 2/F(7,8)<A
assert 2*a<(A-2)/8
assert 15/(6+10*F(7,8))>1
print('density split checks passed')

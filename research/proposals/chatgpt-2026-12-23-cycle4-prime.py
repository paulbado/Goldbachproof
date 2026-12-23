"""Endpoint and branch checks for the actual-prime Cycle 4 extension."""
from fractions import Fraction as F
from math import isqrt
assert __debug__
def R(s):return F(str(s))
v=R(.6701)
def check(t,b,m,s):
    x=max(0,v-t)-2*s
    y=v/2-t+max(0,v-m*b)+(2*m-2)*s
    assert max(x,y)<R(-.003), (x,y)
    return float(x),float(y)
print('subset',check(R(.59),R(.20),3,R(.045)))
# for three terms the exponents are convex functions of the smallest scale
# after setting t=u-alpha. At each u check both endpoints.
for u in (R(.86),R(.92)):
    for a in (u-R(.671),u/3):
        print('three',float(u),float(a),check(u-a,a,3,R(.052)))
print('four',check(R(.645),R(.189),4,R(.02)))
assert F(5,3)-R(.545)-R(.92)>R(.20)
assert -R(.43)+v/2+(v-R(.50))/2<R(-.009)
assert R(.86)-R(.671)>R(.92)/5
assert 5*(R(.86)-R(.671))>R(.86)
assert min((6*R(.1789)-v)/30,R(.1789)/30,R(.15)/90)>R(.0015)
def bounds(x):
    z=(x-1)/(x+1)
    assert 0<z<1
    s=2*sum(z**(2*j+1)/(2*j+1) for j in range(12))
    return s,s+2*z**25/(25*(1-z*z))
l,L=bounds(F(109,100))
r,H=bounds(F(46,43))
C=F(400,33)
mass=C*L*H
weighted=C*(R(.045)*H+R(.06)*L-l*r)
print('mass, excess upper',float(mass),float(weighted))
assert mass<R(.07045) and weighted<R(.02902)
# Finite sharp pair counts, checked against direct progression counts.
for P in (101,211,509,1009,2003,5003,10007):
    def prime(n):return n>=2 and all(n%a for a in range(2,isqrt(n)+1))
    I=[n for n in range(3,P+1,2) if prime(n)]
    Q=[q for q in I if q*q>P and q**200<=P**109]
    Rr=[r for r in I if r**50>=P**43 and r**25<=P**23]
    n=int(P**(5/3))
    while n**3<P**5:n+=1
    n+=n%2
    assert (n-2)**3<P**5 and n**100<=P**167
    labels=set(I)
    best=tests=0
    for N in range(n,n+80,2):
        if N**100>P**167:break
        v1=sum(sum(l%q==N%q for q in Q)*sum(l%r==N%r for r in Rr) for l in I)
        v2=sum(sum(l in labels for l in range(N%(q*r),P+1,q*r)) for q in Q for r in Rr)
        assert v1==v2
        best=max(best,v1)
        tests+=1
    print(P,tests,len(Q),len(Rr),best)

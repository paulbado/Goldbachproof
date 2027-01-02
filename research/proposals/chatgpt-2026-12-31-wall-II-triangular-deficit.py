#!/usr/bin/env python3
"""Rationally verified triangular pair-transport cut on the SAME U_k (k<=27).
No floating arithmetic in any bound/assertion; decimals only for printing.
"""
from fractions import Fraction as F
from math import factorial
from random import Random

K,h,a,b=F(5,3),F(1,2),F(379,1500),F(223,600)
C=F(161,1161); A=F(".374");B=F(".490")
d=F(".0117");e=F(".0001");u=h-A;t=2*u;m=K//A;M=27
assert A>max(b,h-a/2) and B<h and e<h-B and t<a and m==4

def log_bounds(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    s=2*sum(z**(2*k+1)/F(2*k+1) for k in range(32))
    return s,s+2*z**65/(65*(1-z*z))

def exp_pos_bounds(x,n=48):
    assert 0<=x<n+2
    p=s=F(1)
    for j in range(1,n+1):p*=x/j;s+=p
    return s,s+p*x/F(n+1)/(1-x/F(n+2))

def ceil_grid(v,den=10**14):
    return F(-(-v.numerator*den//v.denominator),den)

# For y in [l,r], v in [0,min(d,B-y)], denominator lower bound
# (1-min(2*B,2*r+v1))*l*(l+v0) on each v-subcell, q=min(d,B-l).
# Since q<=d, integration of 2*(d-v) over v from 0 to q
# subcell is 2*d*(v1-v0)-(v1^2-v0^2). Round upward.
H=F(0); step=F(1,10000); l=A; n=0
while l<B:
    r=min(l+step,B); q=min(d,B-l)
    for j in range(20):
        v0=q*j/20; v1=q*(j+1)/20
        den=(1-min(2*B,2*r+v1))*l*(l+v0)
        H+=ceil_grid((r-l)*(2*d*(v1-v0)-(v1*v1-v0*v0))/den)
    l=r;n+=1
Llo,Lhi=log_bounds(B/A)
D=d*(Llo-C)-H
bound=A*(D-e*Lhi)/(m*t)
print("BT strip cells",n,"triangular BT cost upper",float(H),"D lower",float(D))
print("full deficit lower",float(bound))
# Same exact order-28 tail upper and parameters as 4dfb51e5.
lam=F(24); l=e; I=F(0); cells=0
while l<u:
    r=min(F(41,40)*l,u)
    I+=ceil_grid(log_bounds(r/l)[1]/exp_pos_bounds(lam*l,24)[0],10**10)
    l=r;cells+=1
tail=A*exp_pos_bounds(lam*t)[1]*I**(M+1)/factorial(M+1)
cut=bound-tail
print("tail upper",float(tail),"finite 27-order cut",float(cut))
assert cut>F(".0002623")
slope=F(m)*t/(A*d)
intercept=Llo-H/d-e*Lhi/d-slope*tail
print("joint dual slope",float(slope),"intercept lower",float(intercept))
assert slope<F("230.358") and intercept>F(".1991128")

# Search for deterministic counterexample (including ties) on exact rational
# grids. Test the independent triangular inequality and old packing transfer.
rng=Random(261231); tested=ties=0;scale=30000;total=int(K*scale)
def check(row):
    global tested,ties
    ys=sorted(y for y in row if A<=y<=B)
    if not ys:return
    tested+=1;ties+=int(len(ys)>len(set(ys)))
    z=max(ys);Drow=sum(z-y for y in ys)
    Hrow=sum(max(0,d-(w-y)) for i,y in enumerate(ys) for w in ys[i+1:])
    assert Drow>=d*(len(ys)-1)-Hrow
    R0=h-z;pool=[x for x in row if e<=x<=u];Q=0
    while sum(pool)>=R0:
        s=F(0)
        while s<R0:s+=pool.pop()
        assert R0<=s<t
        Q+=1
    assert sum(sum(x for x in row if e<=x<h-y) for y in ys) <= len(ys)*(h-z)+m*t*Q
for _ in range(10000):
    cuts=sorted(rng.sample(range(1,total),rng.randint(3,50)))
    row=[F(y-x,scale) for x,y in zip([0]+cuts,cuts+[total])]
    check(row)
for j in range(374,491):
    y=F(j,1000)
    for c in range(2,5):
        R=K-c*y
        if R<0:continue
        check([y]*c+[R])
print("exact row tests",tested,"tied cases",ties)

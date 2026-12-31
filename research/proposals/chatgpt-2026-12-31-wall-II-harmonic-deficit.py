#!/usr/bin/env python3
"""Exact rational bounds on selected factorial-deficit cut; no network."""
from fractions import Fraction as F
from math import factorial
from random import Random
K=F(5,3);h=F(1,2);a=F(379,1500);b=F(223,600)
C=F(161,1161);A=F(374,1000);B=F(490,1000);d=F(46,10000)
e=F(1,10000);u=h-A;t=2*u;m=K//A
assert A > max(b,h-a/2) and B<h and e<h-B and t<a and m==4

def log_bounds(x):
    assert 1<=x
    if x>2:
        n=0
        while x>2:x/=2;n+=1
        l,r=log_bounds(x);l2,r2=log_bounds(F(2))
        return l+n*l2,r+n*r2
    z=(x-1)/(x+1)
    s=2*sum(z**(2*k+1)/F(2*k+1) for k in range(32))
    return s,s+2*z**65/(65*(1-z*z))

def exp_pos_bounds(x,n=48):
    assert 0<=x<n+2
    p=s=F(1)
    for j in range(1,n+1):p*=x/j;s+=p
    return s,s+p*x/F(n+1)/(1-x/F(n+2))

lL,uL=log_bounds(B/A)
H=sum(F(1,1000)*d*2/((1-min(2*B,F(2*(j+1),1000)+d))*F(j,1000)**2) for j in range(374,490))
D=d*(lL-C-H)
bound=A*(D-e*uL)/(m*t)
print("separation", float(D), "full harmonic deficit lower",float(bound))
# Long greedy-block count: every block >27 contains a distinct 28-subset in U_28.
lam=F(24); l=e; I=F(0); cells=0
while l<u:
    r=min(F(41,40)*l,u)
    v=log_bounds(r/l)[1]/exp_pos_bounds(lam*l,24)[0]
    I+=F(-(-v.numerator*10**10//v.denominator),10**10)
    l=r;cells+=1
M=27
assert I<M+2
tail=A*exp_pos_bounds(lam*t)[1]*I**(M+1)/factorial(M+1)
cut=bound-tail
print("mesh cells",cells,"I upper",float(I),"tail upper",float(tail),"finite cut",float(cut))
assert H<F(".062928353606")
assert D>F(".00031531934090")
assert cut>F(".0001067") # adjust only if exact bound disproves chosen threshold
# Greedy identity check in seeded integer-grid partitions: exact rational arithmetic.
rng=Random(20261231);tested=0
scale=30000;total=int(K*scale)
for _ in range(10000):
    cuts=sorted(rng.sample(range(1,total),rng.randint(3,60)))
    row=[F(t-s,scale) for s,t in zip([0]+cuts,cuts+[total])]
    ys=[y for y in row if A<=y<=B]
    if not ys:continue
    z=max(ys);r=h-z
    pool=[x for x in row if e<=x<=u]
    L=sum(pool);blocks=[]
    while sum(pool)>=r:
        s=F(0);block=[]
        while s<r:
            x=pool.pop();s+=x;block.append(x)
        assert r<=s<t and s<=a
        blocks.append(block)
    assert L<=r+t*len(blocks)
    T=sum(sum(x for x in row if e<=x<h-y) for y in ys)
    Drow=sum(z-y for y in ys)
    assert T-sum(h-y for y in ys)+Drow <= m*t*len(blocks)
    tested+=1
print("exact greedy packing row tests",tested)

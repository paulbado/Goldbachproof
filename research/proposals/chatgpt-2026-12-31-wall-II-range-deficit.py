#!/usr/bin/env python3
"""Exact rational certificate for range/last-index F27 cuts."""
from fractions import Fraction as F
from math import factorial
from random import Random

K,h,a,b=F(5,3),F(1,2),F(379,1500),F(223,600)
C0=F(161,1161);A=F(".374");B=F(".490")
e=F(".0001");u=h-A;t=2*u;m=K//A;M=27
assert A>b and B<h and e<h-B and t<a and m==4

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

def floor_grid(v,den=10**14):
    return -ceil_grid(-v,den)

# Same exact tail as 25bc3de5, but now multiplied by the max number m of
# tall occurrences since a long witness can be reused for different y's.
lam=F(24);l=e;I=F(0)
while l<u:
    r=min(F(41,40)*l,u)
    I+=ceil_grid(log_bounds(r/l)[1]/exp_pos_bounds(lam*l,24)[0],10**10)
    l=r
E28=exp_pos_bounds(lam*t)[1]*I**28/factorial(28)
assert A*E28<F(".000000223348")

Llo,Lhi=log_bounds(B/A)
step=F(".0001")
def fixed(y):return F(".0117")
def adaptive(y):
    D=F(".012");l=A+((y-A)//step)*step
    # B endpoint belongs to final cell, irrelevant to integrals.
    c=l+step/2
    return min(D,F(".011")-F(".39")*(c-F(".474"))) if F(".471")<=c<F(".483") else D

def cut(D,d):
    H=E_d=F(0);l=A
    while l<B:
        r=min(l+step,B);vmax=min(d(l),B-l);delta=d(l)
        assert 0<=delta<=D
        E_d+=floor_grid(delta*log_bounds(r/l)[0])
        for j in range(20):
            v0=vmax*j/20;v1=vmax*(j+1)/20
            den=(1-min(2*B,2*r+v1))*l*(l+v0)
            H+=ceil_grid((r-l)*(2*delta*(v1-v0)-(v1*v1-v0*v0))/den)
        l=r
    intercept=(E_d-H-e*Lhi)/D-(2*u*m/D)*E28
    slope=(2*u)/(A*D)
    lower=(intercept-C0)/slope
    print("E_d lower",float(E_d),"H upper",float(H),"slope",float(slope),"intercept lower",float(intercept),"critical F27 lower",float(lower))
    return slope,intercept,lower

slope,c0,lower=cut(F(".0117"),fixed)
assert slope<F("57.5895") and c0>F(".1991128") and lower>F(".0010494")
slope,c0,lower=cut(F(".012"),adaptive)
assert slope<F("56.14974") and c0>F(".19801837") and lower>F(".0010569")
print("A E28 upper",float(A*E28),"mA E28 upper",float(m*A*E28))

# Deterministic row checks with occurrence labels (including repeated values).
# The injection retains the last occurrence index, not its numerical value.
rng=Random(26123105);tested=ties=long=0;scale=30000
def check(row):
    global tested,ties,long
    ys=sorted(y for y in row if A<=y<=B)
    if not ys:return
    tested+=1;ties+=int(len(ys)>len(set(ys)))
    R=ys[-1]-ys[0]
    for D,d in [(F(".0117"),fixed),(F(".012"),adaptive)]:
        Hrow=sum(max(0,d(y)-(z-y)) for i,y in enumerate(ys) for z in ys[i+1:])
        assert R>=sum(map(d,ys))-D-Hrow
    pool=[x for x in row if e<=x<=u];X=sum(pool)
    assert sum(abs(X-(h-y)) for y in ys)>=R
    for y in ys:
        R_y=h-y;prefix=F(0);used=set();longsets=set()
        for i,x in enumerate(pool):
            prefix+=x
            if prefix<R_y:continue
            # Backward greedy consecutive occurrence subset ending at i.
            subset=[i];s=x;j=i
            while s<R_y:j-=1;subset.append(j);s+=pool[j]
            assert R_y<=s<=t and max(subset)==i
            tup=tuple(sorted(subset));assert tup not in used;used.add(tup)
            if len(subset)>=28:
                long+=1
                short=tuple(sorted(subset[:28]))
                assert max(short)==i and sum(pool[j] for j in short)<=t
                assert short not in longsets;longsets.add(short)
        assert max(0,X-R_y)<=u*len(used)

for _ in range(10000):
    total=int(K*scale);cuts=sorted(rng.sample(range(1,total),rng.randint(3,50)))
    check([F(y-x,scale) for x,y in zip([0]+cuts,cuts+[total])])
for j in range(374,491):
    y=F(j,1000)
    for c in range(2,5):
        R=K-c*y
        if R>=0:check([y]*c+[R])
# Exercise long-witness injection in structured rows with 100+ tiny marks.
for k in (40,80,140,250):
    y=A
    for x in (e,F(".0005"),F(".001"),F(".0025")):
        small=[x]*k;R=K-2*y-sum(small)
        if R>=0:check([y]+small+[y,R])
print("row tests",tested,"ties",ties,"long witnesses",long)
assert long>0

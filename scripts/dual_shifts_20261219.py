"""Check the affine margins in the two-frequency argument, using rationals."""
from fractions import Fraction as F
from itertools import product
from math import gcd
if not __debug__:
    raise RuntimeError("Enable assertions")

# 5/3 <= K <= 2, K/2 <= t <= 1, 0 <= s <= 1-t.
# All expressions and slacks are affine. These are the vertices.
vertices = [(F(5,3),F(5,6),F(0)), (F(5,3),F(5,6),F(1,6)),
            (F(5,3),F(1),F(0)), (F(2),F(1),F(0))]
for K,t,s in vertices:
    delta=(2*t-K)/18
    d0=(5-K-2*t)/6
    d=d0+delta+s/6
    assert d0>=1-t and d==(15-4*K-4*t)/18+s/6
    h=d+t-1
    r=d-s
    tau=h+r
    x=3*delta
    assert h<=r
    assert K-t-2*d+s == (13*K-5*t-15)/9 + 2*s/3 >= F(5,27)
    assert h-4*x == (8*K-10*t-3+3*s)/18 >= F(1,54)
    assert 2*h-6*x-s == (10*K-8*t-6-12*s)/18 >= F(1,9)
    assert 3*d+t+(K-5)/2-s/2 == x
    assert 4*h+tau+t-K == 4*t-2*K+6*delta == 14*x
    assert K-t-tau-2*(r-h)-2*x == (16*K-2*t-24)/9+8*s/3 >= F(2,27)
print('All affine margins verified at the four vertices.')

# Local shifts in the determinant and period preservation.
count=0
for g,u,v,b1,b2 in product(range(1,8), repeat=5):
    U=g*u*b1
    V=v*b2
    if gcd(U,V)!=1:
        continue
    m=g*u*v*b1*b2
    a,l=3,7
    def k(x,y): return x*v-y*u
    i,j=19,-11
    assert k(i,j+a*g*b1)-k(i,j) == -a*U
    assert k(i+l*b2,j)-k(i,j) == l*V
    assert k(i+l*b2,j+a*g*b1)-k(i,j) == l*V-a*U
    assert (a*U)*(l*V)==a*l*m
    count+=1
print(count,'shift checks passed.')

for a,b in product(range(1,101),repeat=2):
    g=gcd(a,b)
    u,v=a//g,b//g
    g1=g
    while gcd(g1,v)>1:
        g1//=gcd(g1,v)
    g2=g//g1
    assert gcd(g1*u,g2*v)==1 and g1*u*g2*v==a*v
print("General divisor splitting checked.")

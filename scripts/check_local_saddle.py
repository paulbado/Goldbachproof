"""Exact inequalities for the local capped saddle (Python standard library)."""
from fractions import Fraction as Q
from math import factorial

A, B = Q(4450,91), Q(617333,139230)
r = B/A
k = Q(90693,10**6)
assert r > Q(9067,10**5)
assert k**3 > Q(1571,2106000)
l = Q(17,3)
p = Q(2,3)

def trace_bound(c):
    return (c**3/3-Q(2,5)*c*c+c/5+c**4/(12*l))/l

def tail_bound(c):
    return Q(1,25)+(c-Q(2,5))**2+c**3/(3*l)

gap = Q(1,10)-Q(4,75)*Q(17,19)+(Q(1,25)+Q(4,25)*Q(2,17)+p**3/(3*l))/2
assert gap == Q(19711,218025) < r
assert trace_bound(p) < Q(101,10000)
assert (k-r)/(r-Q(1,100)) < Q(18,1000)**2
assert trace_bound(p)/(r-Q(1,100)) < Q(126,1000)
assert tail_bound(p) < Q(36,100)**2
assert (Q(35,39)-p*Q(8,5))**2 > Q(8,100)**2*B
c = Q(175,312)
h = Q(64,25)/B
u = Q(3,2)/l
w1, w2, w3 = Q(7,3)*u, Q(35,9)*u**2, Q(455,81)*u**3
i2hi = c**3/3-w1*c**4/12+w2*c**5/30
i2lo = i2hi-w3*c**6/60
i1lo = c**2/2-w1*c**3/6
assert i2hi/i1lo < Q(39,100)
for x in (2*c/3,Q(39,100)):
    d = Q(1,25)+(c-Q(2,5))**2+2*x*(Q(2,5)-c)+x*x*(1-h)
    assert d < Q(1,200)
assert h*(c**4/(800*l*l)+c**7/(252*l**3)) < Q(157,100000)**2
assert k*(k-r) < Q(145,100000)**2
assert (1+u*c)**4*Q(832,1000)**3 > 1
assert Q(1,10)-r+trace_bound(c)+Q(416,1000)*tail_bound(c) < Q(1,20)
x = Q(96219,10**6)
assert k+h*i2hi/l < x
lo, hi = Q(9619,100000), Q(9642,100000)
assert r+h*i2lo/l > lo
assert x+Q(302,100000)**2/(x-Q(1,20)) < hi
z=Q(8,5)
elo=sum(z**i/factorial(i) for i in range(24))
ehi=elo+z**24/factorial(24)/(1-z/25)

def arctan(t):
    s=sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(16))
    return s,s+t**33/33

a,b = arctan(Q(1,5))
v,w = arctan(Q(1,239))
plo,phi=16*a-4*w,16*b-4*v
assert (elo/(4*phi))**2/(2*hi)>Q(89755,100000)**2
assert (ehi/(4*plo))**2/(2*lo)<Q(89864,100000)**2
print("All rational inequalities passed.")
print("Gap", gap, "squared norm in", (lo,hi))

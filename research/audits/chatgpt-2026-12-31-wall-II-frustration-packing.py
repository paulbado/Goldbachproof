"""Exact arithmetic checks only; no asymptotic theorem verified by finite tests."""
from fractions import Fraction as F
from math import gcd,isqrt,prod

eps=F(1,10000)
h=26
w_min=F(5,3)-F(41,25)
assert w_min==F(2,75)
growth=w_min-5*eps
assert growth < 1-F(19,20)-2*eps
assert growth < 1-F(4,5)-2*eps
exponent=1-F(41,25)-eps+(h-1)*growth
assert exponent==F(211,15000)>0
assert F(26,10)/52000==eps/2
assert (F(5,3)-1)/26==F(1,39)>F(1,40)
assert F(1,40)==F(1,4)*F(1,10)
assert 1-F(42,25)+6*(F(42,25)-F(79,50))==-F(2,25)
print('exact exponent:', exponent, 'cycle-average log margin:',F(1,39)-F(1,40))

# Prior genuine I-cycle, used only to exercise the gcd and alternating-product algebra.
P,N=20_000_003,1_559_234_502_622
rows=[(14029,1058507,105,6058807),(10301,1058507,143,8175821),
      (10301,1441579,105,15448327),(9923,1441579,109,12565169),
      (9923,1277501,123,7484593),(14029,1277501,87,15149599)]
def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
assert prime(P)
for q,r,v,ell in rows:
    assert all(map(prime,(q,r,ell))) and 3<=ell<=P and q*r*v==N-ell
A=prod(x[2] for x in rows[::2]); B=prod(x[2] for x in rows[1::2])
M=prod({q for q,_,_,_ in rows})*prod({r for _,r,_,_ in rows})
j=len(rows)//2
assert A*M==prod(N-x[3] for x in rows[::2])
assert B*M==prod(N-x[3] for x in rows[1::2])
g=gcd(A,B)
assert abs(A-B)==6 and g==3
assert abs(A-B)*M<=j*P*N**(j-1)
assert min(A//g,B//g)*j*P*N**(j-1)>=(N-P)**j
assert 2*j*P*min(A//g,B//g)>=N
print('prior I-cycle: A,B,g =',A,B,g)

# Reduced rational factors and integrality conditions in arbitrary synthetic rank-one edges.
count=0
for a in (F(1),F(7,3),F(5,14),F(15,77),F(101,2)):
    for b in (F(1),F(3),F(14,5),F(77,3),F(2,101)):
        v=a*b
        if v.denominator!=1:
            continue
        assert a.numerator%b.denominator==0
        assert b.numerator%a.denominator==0
        assert (a.numerator//b.denominator)*(b.numerator//a.denominator)==v
        count+=1
assert count>=4

# Abstract alternating labels: balanced and unbalanced examples with exact gcd.
for vals,bal in [([6,10,15,9],True),([2,3,5,7,11,13],False)]:
    A=prod(vals[::2]); B=prod(vals[1::2]); g=gcd(A,B)
    assert (A==B)==bal
    if not bal: assert g<=abs(A-B)
print('synthetic integral rank-one entries:',count)

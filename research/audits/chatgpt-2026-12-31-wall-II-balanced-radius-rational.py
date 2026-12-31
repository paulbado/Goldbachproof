from fractions import Fraction as F
from math import gcd
from random import Random
from collections import deque
assert F(74,75)+F('.003')<F('.99')
assert F(74,75)+F('.003')+F('.009')<1
assert F('.95')+F('.003')+F('.009')<1
assert 1-F(5,3)+6*(F(5,3)-F('1.58')) < 0
assert 1-F('1.68')+6*(F('1.68')-F('1.58'))==-F('.08')
# Integer potentials need not exist: exponents x1+y1=0,
# x2+y1=10, x2+y2=0 force x2=10,y2=-10 if all nonnegative.
# Rational assignment works and cross-denominators divide.
q=[F(1),F(2**10)];r=[F(1),F(1,2**10)]
for i,j in [(0,0),(1,0),(1,1)]:
    v=q[i]*r[j]; assert v.denominator==1
    assert q[i].numerator%r[j].denominator==0
    assert r[j].numerator%q[i].denominator==0
    assert (q[i].numerator//r[j].denominator)*(r[j].numerator//q[i].denominator)==v
# Many random reduced rational factors, test every integer-product edge.
rng=Random(20261231);checks=0
for _ in range(60000):
    a=F(rng.randrange(1,100),rng.randrange(1,100))
    b=F(rng.randrange(1,100),rng.randrange(1,100))
    v=a*b
    if v.denominator==1:
        assert a.numerator%b.denominator==0 and b.numerator%a.denominator==0
        assert (a.numerator//b.denominator)*(b.numerator//a.denominator)==v
        checks+=1
print("rational factors: passed",checks,"integer-product tests; exact exponent margins passed")

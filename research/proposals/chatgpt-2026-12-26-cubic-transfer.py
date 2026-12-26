"""Exact arithmetic on the two new path budgets and all matching points."""
from fractions import Fraction as F
from math import ceil
assert __debug__
def upper_log(x):
    y=(x-1)/(x+1)
    assert 0<y<1
    return 2*sum(y**i/i for i in range(1,20,2))+2*y**21/(21*(1-y*y))
for row in [('2.4','2.6','1.14','.61','.89','1.45'),
            ('2.6','2.949','1.28','.56','.84','1.65')]:
    lo,hi,b,R,Z,D=map(F,row)
    B=b/2+F('.001')
    assert B+R-F('.005')<F('1.5')
    assert b+R+Z+1/(2*D)<3 and 2*Z<3-b
    dense=1+2*upper_log(1+B/(R-F('.005')))
    sparse=1+2*B/Z
    assert max(dense,sparse)<lo*F('.99')
    for s in (0,(3-lo)/3):
        c0=1-(b+R)*s
        assert c0>s/(2*D) and Z*s<1-b*s
        assert (Z-1/(2*D))*(D*c0+s)<=1-(3-b-R)*s
    s=(3-hi)/3
    d=ceil(D*(1-(b+R)*s)/s)
    assert d<=98
    print(lo,hi,float(dense),float(sparse),d)
for hi,b in [('2.4','1.02'),('2.6','1.14'),('2.949','1.28')]:
    K=F(hi)
    exponent=(1-F(b)*(3-K)/3)/K
    print(K,exponent,float(exponent))
    assert exponent<F('.33172')
assert F('.9781')/F('2.949')<F('.3318')

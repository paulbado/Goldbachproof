"""Rational interval arithmetic for limiting pair caps."""
from fractions import Fraction as F

def log_bounds(y):
    assert y >= 1
    z=(y-1)/(y+1)
    lo=sum(2*z**k/k for k in range(1,50,2))
    return lo,lo+2*z**51/(51*(1-z*z))

a=F(2,3)
b=F(5,3)-F(8427,10000)
def H(t):return F(12)/(F(13,3)-3*t)-1
def mass(D):
    x=max(a,min(b,(F(13,3)-12/(1+D/2))/3))
    return tuple(F(23,13)*log_bounds(x/a)[i]+
        F(36,13)*log_bounds((F(13,3)-3*a)/(F(13,3)-3*x))[i]+
        D/2*log_bounds(b/x)[i] for i in (0,1))

if __name__=='__main__':
    assert __debug__
    l,h=log_bounds(1/a)
    assert F(493260,100000)<2/h<=2/l<F(493261,100000)
    assert 1/l < H(a)
    assert log_bounds(F(4,3))[0]>F(2876,10000)
    low,high=F(1070,100),F(1071,100)
    for _ in range(12):
        mid=(low+high)/2
        l,h=mass(mid)
        if h<1: low=mid
        else:
            assert l>1
            high=mid
    assert mass(low)[1]<1<mass(high)[0]
    assert low>F(107086,10000) and high<F(107088,10000)
    assert 2*H(b)<12
    assert mass(F(12))[0]>F(10005,10000)
    print('certified D bracket',low,high,float(low),float(high))
    print('capacity at 12',float(mass(F(12))[0]))

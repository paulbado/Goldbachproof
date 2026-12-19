"""Rational endpoints for the first-rank note. Run with Python 3."""
if not __debug__:
    raise RuntimeError("Enable assertions")

from fractions import Fraction as F

def log_bound(x):
    assert x >= 1
    if x > 2:
        return log_bound(F(2))+log_bound(x/2)
    z=(x-1)/(x+1)
    return 2*sum(z**i/i for i in range(1,22,2))+2*z**23/(23*(1-z*z))

b=F('.925')
for b0, k0,k1,coeff in [(b,F(5,3),F('2.4'),2),(F('.911'),F(5,3),F('2.0001'),2),
                      (F('.9006'),F('1.8'),F('2.0001'),3)]:
    for K in [k0,k1]:
        c=b0+F(12,coeff)*log_bound(1+coeff*(1-b0)/(3-K))
        print('completion',b0,K,float(c),float(K-c))
        assert c<K-F('.001')
for j,lo,hi in [(-3,'2.4','3'),(-4,'3','3.7'),(4,'3.7','4.3'),(5,'4.3','5.5'),(9,'5.5','10')]:
    if j<0:
        p=F(1,2**(-j)-2)
        a=-j*p
    else:
        p=F(2,(j-1)**2*(j+2))
        a=p+F(3*j-2,j*(j-1)*(j+2))
    m=3*a/(2+2*a)
    for K in [F(lo),F(hi)]:
        h=(a-p*(K-1))/(2+2*a)
        c=b+2/(1-m)*log_bound(1+(1-m)*(1-b)/h)
        print(j,K,float(h-m*(1-b)),float(c),float(K-c))
        assert c<K-F('.01')
        for t in [b,F(1)]:
            d=h-m*(1-t)
            assert d>F('.0005')
            z=3*t-2-2*d
            assert z>F('.5')
            if j==-3: assert 2*d<=z/4
            if j==-4: assert 2*d<=z/8
assert F(".925")+2*log_bound(1+F(".075")*100/F(".14")) < F("9.9")

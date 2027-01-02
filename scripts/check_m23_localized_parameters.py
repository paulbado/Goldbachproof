from fractions import Fraction as F
a=F(5,3)
worst=(F(0),None)
minmargin=F(1)
n=0
while a<F(73,40):
    b=min(a+F(1,1000),F(73,40))
    c=2-b
    alpha=max(F(0),(5*c-1)/(F(1,2)+c))
    sigma=min(F(1,2)/(5-alpha),c/(2+alpha))-F(5,10000)
    h=sigma+F(1,10000)
    u=2*sigma+F(1,1000)
    eta=F(995,1000)*(a-1)*sigma/(2-sigma)
    exps=[1-h+sigma,(1-eta)*(2*u-F(1,2))+(b+h)/2+sigma,F(3,2)-a/2+2*sigma,
        1-u/2+sigma,(b+h)/2+sigma*(1+alpha)/2,F(7,8)+sigma*(5-alpha)/4,F(5,4)-a/4+F(5,4)*sigma,F(1,2)+sigma]
    assert all(e<1 for e in exps)
    assert 2*u<F(1,2)
    assert 2*(1-eta)-b-h>0
    assert a-sigma-F(3,2)>0
    margin=a-1+eta-2*eta/sigma
    assert margin>=F(1,300)
    minmargin=min(minmargin,margin)
    error=(1-2*eta)/a
    assert error<F(11,20)
    if error>worst[0]: worst=(error,a)
    a=b;n+=1
assert 1/F(73,40)<F(11,20)
print(n,worst,float(worst[0]),minmargin)

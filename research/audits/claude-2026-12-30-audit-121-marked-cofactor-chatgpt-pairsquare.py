from fractions import Fraction as F
def logb(x,n=12):
    z=(x-1)/(x+1)
    a=2*sum((z**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
    return a,a+2*z**(2*n+1)/((2*n+1)*(1-z*z))
assert logb(F(60,43))[0]>F('.33')
assert logb(F(57,37))[1]<F('.44')
assert 2*logb(F(114,77))[0]>F('.78')
assert F(1)/F('1.33')<F('.752')<F('.78')
assert F('1.414')*F('.752')<F(7,6)
d=F('.33')**2/(F('1.44')**2*(F('.44')**2+4*F('.44')+2))
assert d==F(75625,5693184) and d>F('.01328')
assert F('1.295')*d*logb(F(31,30))[0]>F('.00056')
assert F('.549939138088')-F('.00056')<F('.54938')

"""Exact verification of additional disjoint two-mark events."""
from fractions import Fraction as F
Klo,Khi=F(5,3),F(42,25);lam=F('.1599')
def logq(x):
    z=(x-1)/(x+1)
    S=2*sum((z**(2*i+1)/F(2*i+1) for i in range(30)),F(0))
    return S,S+2*z**61/(61*(1-z*z))
def E(s):return 2/(s+F('.5')-Klo)
def D(s):return 2/lam*logq(2*s-1)[1]/s
rows=[
('1.364','1.37','.070','.104','.123','.182','.4393'),
('1.37','1.38','.064','.094','.123','.182','.3689'),
('1.38','1.39','.063','.087','.119','.179','.3058'),
('1.39','1.40','.073','.096','.109','.160','.2256'),
('1.40','1.41','.080','.102','.102','.144','.1598'),
('1.41','1.414','.082','.106','.106','.136','.1759')]
W=F(0);last=F('1.364')
for row in rows:
    lo,hi,b1,c1,b2,c2,g=map(F,row)
    assert lo==last;last=hi
    assert F('.015')<=b1<c1<=b2<c2<=F('.182')
    assert b1+b2>=F('.182') and lo/2>=F('.682')
    assert hi/2+c1+c2<F('.99') and hi-F('.5')<F('.99')
    assert Klo-hi-c1-c2>=F('.01')
    assert b1+b2+F('.182')>Khi-lo
    pen1=2*b1+b2<Khi-lo
    pen2=b1+2*b2<Khi-lo
    a,A=logq(c1/b1);b,B=logq(c2/b2)
    coeff=E(hi)*(1-(pen1*A+pen2*B)/2)-D(hi)
    assert coeff>0 and coeff*a*b>g
    W+=g*(hi*hi-lo*lo)/2
    print(float(lo),float(hi),pen1,pen2,float(coeff*a*b))
assert last==F('1.414') and W==F('.0192966368')
print('additional saving',W,float(W),'total',float(W+F('.1360534077')))
# Existing earlier double bands sharpen without changing their event:
# all triple terms n1*binom(n2,2) vanish if b1+2*b2 >= wmax.
earlier=[
('1.34','1.35','.052','.075','.147','.212','.2679','.5357'),
('1.35','1.36','.051','.072','.143','.202','.2128','.4256'),
('1.36','1.364','.015','.021','.175','.245','.1935','.3865')]
V=F(0)
for row in earlier:
    lo,hi,b1,c1,b2,c2,g0,g=map(F,row)
    assert b1+2*b2>=Khi-lo
    a,A=logq(c1/b1);b,B=logq(c2/b2)
    G=(E(hi)*(1-A/2)-D(hi))*a*b
    assert G>g>g0
    V+=(g-g0)*(hi*hi-lo*lo)/2
print('earlier sharpen', V,float(V),'new combined total',float(W+V+F('.1360534077')))

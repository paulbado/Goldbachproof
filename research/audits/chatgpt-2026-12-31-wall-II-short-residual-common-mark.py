"""Exact rational certificate for removing the W>lambda condition.
No LP, no floating assertions, no prime distribution experiment.
"""
from fractions import Fraction as F
from math import gcd
Klo,Khi=F(5,3),F(42,25)
lam,eps,alpha,g=F('.1599'),F('.00001'),F(1,10**6),F(1,10**25)
Zmin=F('.01')-alpha
assert (Khi-1+eps)/Zmin < F('69.5')
assert Zmin/2-68*alpha-(2**70-2)*g>0
assert Zmin/2-2*g>0
assert Zmin-alpha-2**68*g>0
assert Zmin/8>g and Zmin/4-alpha>g
assert Khi-1+eps+2*alpha<F('.682')
assert Khi/2-1+lam+eps<0
assert (F('.99')-1+eps)/2<0

def logq(x):
    assert x>=1
    z=(x-1)/(x+1)
    S=2*sum((z**(2*i+1)/F(2*i+1) for i in range(30)),F(0))
    return S,S+2*z**61/(61*(1-z*z))
def E(s):return 2/(s+F('.5')-Klo)
def D(s):return 2/lam*logq(2*s-1)[1]/s
def DH(s):return 2/lam*(s-F('1.3'))/(F('.5')*(s-F('.5')))
# endpoints s_lo,s_hi and common mark band endpoints
double=[
('1.291','1.30','.076','.121','.123','.196','.7574'),
('1.30','1.31','.071','.111','.112','.175','.6214'),
('1.31','1.32','.077','.118','.137','.210','.5080'),
('1.32','1.33','.058','.087','.131','.197','.4132'),
('1.33','1.34','.072','.106','.127','.187','.3340'),
('1.34','1.35','.052','.075','.147','.212','.2679'),
('1.35','1.36','.051','.072','.143','.202','.2128'),
('1.36','1.364','.015','.021','.175','.245','.1935')]
single=[
('1.364','1.37','.182','.2866','2.1701'),
('1.37','1.38','.182','.2766','1.7794'),
('1.38','1.39','.182','.2666','1.4378'),
('1.39','1.40','.182','.2566','1.1404'),
('1.40','1.41','.182','.2466','.8830'),
('1.41','1.414','.182','.2426','.7904')]
high=[
('1.30','1.31','.190','.3466','8.2024'),
('1.31','1.32','.185','.3366','7.4418'),
('1.32','1.33','.182','.3266','6.6312'),
('1.33','1.34','.182','.3166','5.7285'),
('1.34','1.35','.182','.3066','4.9220'),
('1.35','1.36','.182','.2966','4.1998'),
('1.36','1.37','.182','.2866','3.5524'),
('1.37','1.38','.182','.2766','2.9721'),
('1.38','1.39','.182','.2666','2.4529'),
('1.39','1.40','.182','.2566','1.9895'),
('1.40','1.41','.182','.2466','1.5781'),
('1.41','1.414','.182','.2426','1.4273')]
oldgain=F('.01704492312'); oldhigh=F('.3236860955')
W=F(0); Wabove=F(0)
last=F('1.291')
for row in double:
    lo,hi,b1,c1,b2,c2,d=map(F,row)
    assert lo==last;last=hi
    assert 0<b1<c1<=b2<c2<F('.5')
    assert lo-F('.682')+b1>=F('.683')
    assert b1+b2>=F('.182')
    assert lo/2+b2>=F('.682')
    assert hi/2+c1+c2<F('.99') and F('.682')+c2<F('.99')
    assert hi-F('.5')<F('.99')
    assert Klo-hi-c1-c2>=F('.01')
    a,A=logq(c1/b1);b,B=logq(c2/b2)
    G0=E(hi)*(1-(A+B)/2)-D(hi)
    assert G0>0 and G0*a*b>d,(row,float(G0*a*b))
    W+=d*(hi*hi-lo*lo)/2
    print('all-double',float(hi),float(G0*a*b),'certified',float(d))
for row in single:
    lo,hi,b,c,d=map(F,row)
    assert lo==last;last=hi
    assert lo/2>=F('.682') and b>=F('.182')
    assert hi/2+c<F('.99') and hi-F('.5')<F('.99')
    assert Khi-lo<=2*b
    assert Klo-hi-c>=F('.01')
    G0=(E(hi)-D(hi))*logq(c/b)[0]
    assert G0>d,(row,float(G0))
    W+=d*(hi*hi-lo*lo)/2
    if lo>=F('1.39'):Wabove+=d*(hi*hi-lo*lo)/2
    print('all-single',float(hi),float(G0),'certified',float(d))
assert last==F('1.414')
print('all-u total',W,'=',float(W),'old',float(oldgain),'added',float(W-oldgain))
print('all-u s>=1.39 alone',Wabove,float(Wabove))
assert W==F('.1360534077') and Wabove>F('.031')
H=F(0);last=F('1.30')
for row in high:
    lo,hi,b,c,d=map(F,row)
    assert lo==last;last=hi
    assert b>=F('.182') and Khi-lo<=2*b
    assert hi-F('.8')+c<F('.99') and hi-F('.5')<F('.99')
    assert Klo-hi-c>=F('.01')
    G0=(E(hi)-DH(hi))*logq(c/b)[0]
    assert G0>d,(row,float(G0))
    H+=d*(hi*hi-lo*lo)/2
    print('high-t',float(hi),float(G0),'certified',float(d))
assert last==F('1.414')
assert H==F('.6736645754')
print('high-t total',H,'=',float(H),'old',float(oldhigh),'added',float(H-oldhigh))

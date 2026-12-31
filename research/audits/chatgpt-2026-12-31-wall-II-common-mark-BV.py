"""Exact rational checks for the adaptive marked all-u and high-t BV savings.

No numerical LP or external dependencies. log enclosures follow
log(x)=2*(z+z**3/3+...), z=(x-1)/(x+1) in [0,1).
"""
from fractions import Fraction as F

Klo,Khi=F(5,3),F('1.68')
eps,alpha,g=F('.00001'),F('.0001'),F('.000001')
zmin=Klo-F('1.316')-F('.3')-alpha
assert (Khi-1+eps)/zmin < F('13.5')
assert zmin/2-12*alpha-(2**14-2)*g>0
assert zmin/2-2*g>0
assert zmin-alpha-2**12*g>0
assert zmin/8>g
assert zmin/4-alpha>g
assert Khi-1+eps+2*alpha < F('.682')
assert Khi/2-1+F('.1598')+eps < 0
assert (F('.95')-1+eps)/2 < 0

def logs(x):
    assert x >= 1
    z=(x-1)/(x+1)
    S=2*sum((z**(2*i+1)/F(2*i+1) for i in range(30)), F(0))
    return S, S+2*z**61/(61*(1-z*z))

# Full-u two-mark intervals: (s_min,s_max, mark1 min,max,mark2 min,max, level, saved density)
double = [
 ('1.291','1.30','.074','.103','.108','.144','.119','.4077'),
 ('1.30','1.31','.065','.089','.117','.150','.117','.2914'),
 ('1.31','1.32','.055','.074','.127','.157','.115','.2018'),
 ('1.32','1.33','.045','.060','.137','.163','.113','.1337'),
 ('1.33','1.34','.035','.046','.147','.169','.111','.083'),
 ('1.34','1.35','.025','.032','.157','.175','.109','.047'),
 ('1.35','1.36','.015','.019','.167','.180','.107','.022'),
 ('1.36','1.364','.015','.017','.167','.177','.108','.0129'),
]
# Full-u one-mark intervals (t>=.682 automatically): (s_min,s_max, mark max, level,gain)
single = [
 ('1.364','1.37','.1989','.0971','.1339'),
 ('1.37','1.375','.1947','.0963','.077'),
 ('1.375','1.38','.1906','.0954','.036'),
 ('1.38','1.385','.1866','.0944','.010'),
 ('1.385','1.388','.1842','.0938','.0025'),
 ('1.388','1.39','.1827','.0933','.00024'),
]
# Entire high-t region, t>.8: (s_min,s_max, mark min,max,level,gain)
high=[
 ('1.30','1.316','.190','.300','.050','5.40'),
 ('1.316','1.33','.182','.285','.050','4.19'),
 ('1.33','1.34','.182','.274','.052','3.22'),
 ('1.34','1.35','.182','.259','.057','2.39'),
 ('1.35','1.36','.182','.245','.061','1.71'),
 ('1.36','1.37','.182','.233','.063','1.16'),
 ('1.37','1.38','.182','.221','.065','.73'),
 ('1.38','1.39','.182','.210','.066','.40'),
 ('1.39','1.4','.182','.199','.067','.17'),
 ('1.4','1.405','.182','.194','.067','.093'),
 ('1.405','1.41','.182','.190','.066','.038'),
 ('1.41','1.414','.182','.186','.066','.011'),
]

def E_min(s):return 2/(F('.5')-Klo+s)
def D_full(s,L):return (2/L)*logs(2*s-1)[1]/s
def D_high(s,L):return (2/L)*(s-F('1.3'))/(F('.5')*(s-F('.5')))

full_gain=F(0)
for i,row in enumerate(double):
    lo,hi,b1,c1,b2,c2,L,d=map(F,row)
    if i:assert lo==F(double[i-1][1])
    assert 0<b1<c1<=b2<c2
    assert b1+b2>=F('.182')
    assert lo-F('.682')+b1>=F('.683')
    assert lo/2+b2>=F('.682')
    assert hi/2+c1+c2<=F('.95')
    assert F('.682')+c2<=F('.95')
    # positive residual at all d<=P^L and low-conductor z bounds
    wmin=Klo-hi-c1-c2
    assert wmin>L
    assert wmin-alpha>=zmin
    assert L<=F('.1598')
    a,A=logs(c1/b1); b,B=logs(c2/b2)
    G=E_min(hi)*(1-(A+B)/2)-D_full(hi,L)
    assert G>0 and G*a*b>d,(row,float(G*a*b))
    full_gain+=d*(hi*hi-lo*lo)/2
    print('all-u double',float(hi),float(G*a*b),'certified',d)

last=F(double[-1][1])
for row in single:
    lo,hi,b,L,d=map(F,row)
    assert lo==last;last=hi
    assert lo/2>=F('.682')
    assert b>F('.182')
    assert Khi-lo<=2*F('.182') # the single mark is unique
    assert hi/2+b<=F('.95')
    wmin=Klo-hi-b
    assert wmin>L and wmin-alpha>=zmin and L<=F('.1598')
    G=(E_min(hi)-D_full(hi,L))*logs(b/F('.182'))[0]
    assert G>d,(row,float(G))
    full_gain+=d*(hi*hi-lo*lo)/2
    print('all-u single',float(hi),float(G),'certified',d)
print('all-u weighted saving',full_gain,float(full_gain))
assert full_gain>F('.017')

high_gain=F(0);last=F('1.3')
for row in high:
    lo,hi,b0,b1,L,d=map(F,row)
    assert lo==last;last=hi
    assert b0>=F('.182')
    assert Khi-lo<=2*b0
    assert hi-F('.8')+b1<=F('.95')
    wmin=Klo-hi-b1
    assert wmin>L and wmin-alpha>=zmin and L<=F('.1598')
    G=(E_min(hi)-D_high(hi,L))*logs(b1/b0)[0]
    assert G>d,(row,float(G))
    high_gain+=d*(hi*hi-lo*lo)/2
    print('high-t',float(hi),float(G),'certified',d)
print('high-t weighted saving (not additive)',high_gain,float(high_gain))
assert high_gain>F('.20')

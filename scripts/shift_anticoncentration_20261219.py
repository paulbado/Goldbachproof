"""Rational arithmetic for the fixed-shift anti-concentration bounds."""
from fractions import Fraction as F
from math import isqrt

def moment_bound(r, W=256):
    c=F(1)
    for p in range(3,W+1):
        if all(p%i for i in range(2,isqrt(p)+1)):
            c*=1+(F(p,p-1)**r-1)/p
    u=F(r,W-r)
    assert 0<u<1
    return c/(1-u)

assert moment_bound(4)<4
assert moment_bound(64)<3*10**24
K=F('1.68')
a=F(1,10**5)
b=K-1
assert F(2)*384*4*((1-b)**(-3)-1)/3 < 31000
assert F(2)*384*(F(26,3)+27)<31000
tail=F(3*10**24,12**31)
C=31000
loss=4*C*tail
assert loss<F('.000131')
mass=F('.0131')-F('.75')*F('.004')-loss
assert mass>F('.0099')
assert mass/(12*C)>F('2.6e-8')
shortloss=F('.75')*C*tail
assert shortloss < F('.000025')
mass=F('.0131')-F('.75')*F('.004')-shortloss
assert mass>F('.010')
assert mass/(12*C)>F('2.7e-8')
mass4=F('1.041')-2*F('.12')-loss
assert mass4>F('.800')
assert mass4/(C*12)>F('2.15e-6')
print('shift coefficients',float(moment_bound(4)),float(moment_bound(64)))
print('short and full loss',float(shortloss),float(loss))
print('retained short matching',float(mass),float(mass/(12*C)))
print('retained A4 contribution',float(mass4),float(mass4/(12*C)))
# Rectangle checks
from math import factorial
B=F('.20506')+F('.97')*(F('1.99')-F(5,3))
R=F('1.06')
J=F(5,9)*R**2-F('.02')*R
T=3*R-F('1.5')
assert (B-J/F('1.5'))/(2*T)>F('.0347')
def log_upper(x):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    return 2*sum(z**j/j for j in range(1,22,2))+2*z**23/(23*(1-z*z))
assert log_upper(F(51,49))/2<F('.0201')
assert log_upper(1/F('.992'))<F('.0081')
assert 768*100**4<8*10**10
assert moment_bound(8)<36 and moment_bound(16)<11000
assert F('.0035')**4>F('1e-20')**3*(8*10**10)**4*36*11000
assert sum(F(48**j,factorial(j)) for j in range(100))>4*10**20
print("rectangle checks passed")

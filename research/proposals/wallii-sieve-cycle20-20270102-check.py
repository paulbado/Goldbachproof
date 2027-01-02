from fractions import Fraction as F
def ln_upper(q, n=12):
    assert q>=1
    t=(q-1)/(q+1)
    return sum((2*t**(2*k+1)/F(2*k+1) for k in range(n)),F(0))+2*t**(2*n+1)/(F(2*n+1)*(1-t*t))
a0,a1,smin,smax,delta=map(F,['.501','.647','1.295','1.414','.00001'])
def g_upper(s):
    return ln_upper(a1/a0)+ln_upper((s-a0)/(s-a1))
def upper(K):
    h=K-F('.5')
    s0=K-1+a1+delta
    lo=2*(s0-smin)+2*h*ln_upper((s0-h)/(smin-h))
    hi=2/(1-K/2)*(smax-s0)*(g_upper(s0)+g_upper(smax))/2
    return lo+hi
assert upper(F(5,3))<F('.887')
assert upper(F('1.68'))<F('1.123')
s0min=F(5,3)-1+a1+delta
assert g_upper(s0min)<F('.5')
assert 2*s0min/(a1+delta-F('.5'))>17
H0,H1,eps = map(F,['.681','.682','.0000001'])
assert F('5')/3-F('.549')-F('.33')-eps>F('.7876')
assert 4*F(5,3)/3+2*F('.7876')/3-4*eps/3-H0-3*H1>F('.0202')
assert 1-F('.277')/F('.7876')>F('.648')
assert F('.309')*F('.014')/(2*F('2.046'))>F('.00105')
assert (F('.638')-F('.553'))/12-F('.00525')>F('.0018')
print('Exact cap at K=5/3',float(upper(F(5,3))))
print('Exact cap at K=1.68',float(upper(F('1.68'))))
print('ALL RATIONAL CHECKS PASS')

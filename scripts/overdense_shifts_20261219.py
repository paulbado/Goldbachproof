"""Rational margins for common shifts on individually overdense cofactors.

The inherited bounds come from the same cofactor selection and ordinary
comparison checks. Only the display uses floats.
"""
from fractions import Fraction as F
from contextlib import redirect_stdout
from io import StringIO
from math import isqrt, factorial, prod
with redirect_stdout(StringIO()):
    import cofactor_selection_20261219 as cs
    import adjacent_model_20261219 as am

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

K0,K1,a,y=cs.K0,cs.K1,cs.a,cs.y
eps=F('.00001')
for k,m in zip((K0,K1),cs.bounds[36]):
    assert m+((k-a)*y-y*y/2)/36 > F('.158616')-F('.09')*(K1-k)
assert am.w1<F('.086295') and am.left-am.right>F('.1')
assert min(am.g_bounds(am.K1)[0],am.g_bounds(am.K0-am.b)[0]) > F('.229')*am.D

# Local factor bounds. The tail after W is bounded by 1/(1-u)
# where u bounds its logarithm, using sum_{n>W} 1/n^2 <= 1/W.
W=1024
primes=[p for p in range(3,W+1) if all(p%j for j in range(2,isqrt(p)+1))]
assert prod(1-F(1,(p-1)**2) for p in primes)*(1-F(1,W-1))>F('.65')
def local(p):
    v=(1-F(1,(p-1)**2))**25*(1+(F(p-1,p-2)**25-1)/p)
    assert v>=1
    return v
u=F(25,W-26)
tail=y*prod(local(p) for p in primes)/(1-u)/4**24
assert tail < F('3e-8')
def shift(p):
    return 1+(F(p,p-2)**30-1+2*(F(p,p-1)**30-1))/p
u=F(120,W-60)
moment=prod(shift(p) for p in primes)/(1-u)
assert moment < 2*10**28

# Every retained cofactor has many shifts, at both horizons.
assert 8*384/(1-y)**4 < 50000
delta=F('1e-8')
for sigma,diff in [(36,F('.238')),(8,F('.90'))]:
    margin=diff*F('.229')-1/(sigma*F('.65'))
    assert margin>F('.011')
    assert (F('.011')/50000)**30 > F(sigma,2)*2*10**28*delta**29
assert sum(F(23**j,factorial(j)) for j in range(100)) > 36/delta

# Right endpoint sums in x for (s-a)g(s), s=K0-x>1.5.
T=am.T
assert T*eps==am.a and F(am.K0,T)==K0
A=int(a*T)
assert F(A,T)==a
def small(t):
    assert t*T==int(t*T) and K0-t>F(3,2)
    return F(sum((am.K0-j-A)*am.g_bounds(am.K0-j)[1]
                 for j in range(am.a+1,int(t*T)+1)),T*T*am.D)

# Multiplier at b, lower exponent, certified mass.
rows = [
    ('1.838','.00001','.000001'),
    ('1.82','.0008','.00002'),
    ('1.75','.004','.00002'),
    ('1.50','.0149','.00003'),
    ('1.25','.025','.00005'),
    ('1.10','.0308','.00003'),
    ('1.01','.0341','.00004'),
]
print('tail mass, shift moment',float(tail),float(moment))
for line in rows:
    lam,t,mass=map(F,line)
    diff=F('.158616')-F('.086295')*lam-(F('12.5')-lam)*small(t)
    bound=diff/F('4.262')-F('3e-8')
    print(*line,'mass lower',float(bound))
    assert bound>mass

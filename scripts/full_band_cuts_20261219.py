"""Directed checks for the all-cuts argument throughout Wall II.

Companion inputs: original_kernel_20261219.py and internal_cuts_20261219.py.
All inequalities are checked with exact rationals.
"""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise RuntimeError("Enable assertions")

a = F(2671,2000)
m = 1-a/2
lam = F('.42001')
k = F(5,3)
b = 1 + 1/a
y = F(1,3)
L0 = 2*sum(y**i/i for i in range(1,18,2))
L = L0 + 2*y**19/(19*(1-y*y))
assert L<F('.694') and L0>F('.693')
assert m==F('.33225') and m<F(1,3)
assert F('1.70')<b<F('1.75') and 1/a>F('.5')
assert 2/(3*a)<F('.5') and m/(1/a-F('.5'))==a
assert 1/a<F('.75') and k-1/a>F('.9')
# The dynamic cutoff has d*x - 1 >= n at every level d >= (2-K)/2.
def cutoff(v):
    n = 1
    while v*factorial(n) <= 4*(1+a/2)*10**6:
        n += 1
    x = -(-2*(n+1)//v)
    assert v*x/2-1>=n and 4*(1+a/2)/(v*factorial(n))<F('.000001')
    return n,x
assert cutoff(F(1,3)) == (11,72)
assert cutoff(F('.32')) == (11,75)
assert cutoff(F('.1')) == (12,260)
assert cutoff(F('.01')) == (13,2800)
# I derivative on the part with a nonzero single weight.
Cmin = 12/(5-k-2*F('.9'))
Cprime = 12/(3-F('1.75'))**2
assert 1-a*(k-1)<F('.11')
assert a*(Cmin-F('2.31')*F('.41'))-F('.11')*Cprime>F('8.2')
# Universal lower bound for the full row integral at K>=1.75.
assert L0/3 > F('.23')
assert a*L<1
assert 1-F('.75')*a<0
assert (1-F('.75')*a)*L+a/4>F('.23')
assert F('.23')-F('.204')/2>=F('.128')
assert L-F('.49')<F('.204')

def gain(t):
    return F('4.1')*((b-k)**2-max(0,b-t)**2)-F('.00231')*(min(t,F('1.7'))-k)

def cost(t,kap,ell):
    # Only needed on [1.68,1.75]. The cost is convex there.
    j = F('.19137')-a*L*(t-F('1.68'))
    return F('.204')*max(0,lam-ell-kap*j)

S = F('.70779636')
J = F('.1281034')
tiny = F('.000001')
for kap,ell in [(F('2.28'),F('.00008')),(F('2.27'),F('.0018'))]:
    assert ell + kap*F('.183')<lam
    assert ell + kap*F('.19137')>lam
    small = 1-S-tiny-lam*L
    reserve = 1-S-kap*J-tiny-ell*L
    assert small>F('.001') and reserve>F('.00007')
    # On either side of 1.70, gain minus cost is concave up to 1.75.
    for t in [F('1.68'),F('1.70'),F('1.75')]:
        assert gain(t)>cost(t,kap,ell)
    assert gain(F('1.75')) > F('.204')*max(0,lam-ell-kap*F('.128'))
    print("multiplier",float(kap),"vertex term",float(ell),
          "small and large reserves",float(small),float(reserve))
assert F('.00007') - F('.00001')/4 > F('.00006')
assert 12*F('.000005')==F('.00006')
assert F('.00008')/F('7.535')>F('.00001')
print("Directed comparisons passed.")

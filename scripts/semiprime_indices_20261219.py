"""Certified constants for the prime or semiprime index count.

All bounds use integers or Fraction. The printed decimals are for display.
"""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

def up(a, b):
    return -(-a // b)

# Grid for s=10*level. At K=5/3 the endpoints of the two
# integrals belong to this grid since n is divisible by 9.
n, scale = 90000, 10**14
assert n % 9 == 0
# C(s)=s F(s) exp(-gamma), including C(s)=2 at s<=3.
# Each increment of prefix bounds scale * integral_{j/n}^{(j+1)/n} C(s) ds/s.
# Upper logarithm via the positive left rectangles of 1/t.
C, logarithm = 2*scale, 0
prefix = [0]
for j in range(1,5*n):
    if j >= 3*n:
        logarithm += up(scale,j-2*n)
        C += up(2*logarithm,j-n)
    prefix.append(prefix[-1]+up(C,j))

def integral(i,j):
    assert 0<i<j<=5*n
    return F(prefix[j-1]-prefix[i-1],scale)

# Slope multiplicities in the absolute and factorable estimates.
b = 20*n//9
# log(9) = 2 log(3), via the lower expansion in 1/2.
mass = 1 + 4*sum(F(1,(2*j+1)*2**(2*j+1)) for j in range(32))
assert mass > F('3.1972')
for name,slope,a,goal in [('absolute',3,10*n//3,F('.20')),
                          ('factorable',2,40*n//9,F('.30'))]:
    assert a == b*slope//(slope-1)
    price = integral(a,5*n) + slope*integral(b,a)
    log_gain = F(7,6)*mass-price
    # B'(K) <= 2/(3-K) <= 2.  The log_gain - goal*K
    # comparison has its minimum at K=5/3.
    assert mass-2-goal > 0
    assert log_gain > F(5,3)*goal
    print(name,'cost upper, log lower, count lower at 5/3',
          float(price),float(log_gain),float(F(3,5)*log_gain))

"""Rational exponent checks and a finite check of the divisor transfer.

These tests verify the numerical margins, not the analytical hypotheses.
"""
from fractions import Fraction as Q
from math import gcd
from itertools import product

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

# Elementary alternative for the unweighted edge input at t=.05.
# log(10/9) <= 1/9 - 1/(2*9^2) + 1/(3*9^3).
u=Q(1,9)
small=Q('.10')+Q('.452')*(u-u**2/2+u**3/3)
assert Q('.1502')-small>Q('.0025')

# A pool above L^3 and through exp(J^7) gives mass 6 log J + O(1).
assert 7-1>4
for alpha,beta in [('.25','.73'),('.49','.49'),('.95','.03')]:
    alpha,beta=Q(alpha),Q(beta)
    assert alpha+Q('.03')<1 and alpha+Q('.01')<3
    assert alpha+beta+Q('.01')<1
for cutoff,bases,starts in [('.0671','.067','.432'),('.05','.049','.450')]:
    assert Q(bases)<Q(cutoff)
    assert Q(bases)+Q(starts)<Q('.5')
assert 1-Q('.499')>Q('.5')

# Toy prime pool. For every split s of S, the short side remains
# consecutive in the abstract four-term list. The long index gap is
# independent of s and h. This checks the identities, not primality.
S=11*13*17
for base,s,t,h in product([3,7],[11,13,17],[106,138],[2,4,6]):
    assert gcd(base*t*h,S)==1
    d=base*s
    k=S//s*t
    assert 0<h<k and d*k==base*S*t
    assert gcd(d*h,S)==s and gcd(k,S)==S//s
    offsets=[0,h,k,k+h]
    assert [d*v for v in offsets]==[0,d*h,base*S*t,base*S*t+d*h]
print('All rational margins and transfer identities passed.')

"""Rational margins and finite checks for the common products result.
The two analytic input margins and the cap are from common_moduli_20261219.py.
"""
from fractions import Fraction as F
from itertools import combinations
if not __debug__:
    raise RuntimeError('Enable assertions')
sigma=F(1,10**10)
edge=20000*sigma
cap=F('6.31')
extra=F(1,10**6)
assert 8000*5==10000*4==2000*20==40000
assert 0<sigma/100<F(1,1200000)
assert 3*sigma/100<sigma/2
assert 2*F(1,4*10**6)<extra
for name,margin,root,last,mass in [
        ('S',F(1,12),F('.0402'),F('.04'),F('.010')),
        ('T',F('.0106'),F('.011'),F('.01'),F('.0008'))]:
    assert margin>root/2+cap*(mass+extra+edge)
    assert root-last>F(1,10000)
    print(name,'remaining score margin',float(margin-root/2-cap*(mass+extra+edge)),
          'common cardinality exponent',float(F(1,2)+mass))
# Finite check of the centered variance formula including repeated primes.
ps=(3,5,7,11)
for size in range(len(ps)+1):
    for subset in combinations(ps,size):
        center=sum((F(1,p) for p in subset),F(0))
        variance=sum((F(p-1,p*p) for p in subset),F(0))
        values=[sum(int(x%p==0) for p in subset)-center for x in range(3*5*7*11)]
        assert sum(values)==0
        assert sum(x*x for x in values)==len(values)*variance
        assert variance<=center
print("All rational checks passed.")

"""Rational checks of the height-dependent derivative losses."""
from fractions import Fraction as F
from math import ceil
assert __debug__
lo=F('3.1')
v0=F('.15')
u0=F('.30')
a0=F('.998')
assert a0-u0-v0/lo**2>F('.68')
assert 2*(1-1/lo-v0/lo**3)/(F('1.5')+1/lo)>F('.68')
assert F('.68')/(F('1.5')*(F('1.5')+1/lo))>F('.24')
assert F('1.5')*v0<F('.24')
assert F('1.5')*F('.68')>1
assert 2/(F('.15')*F('.075'))==F(1600,9)
assert 1/lo+F(1600,9)*F('.0035')<F('.95')
assert F('.0069')<2*F('.0035')
assert F('.9781')<1-F('.0069')/lo
assert F('.9813')<1-F('.0069')/lo
# On each closure with k constant, check minima of the two
# linear exponent constraints and of 2*(K-1-.15/K²) * K².
count=0
for k in range(5,ceil(959*F('1.5'))+1):
    low=max(F(2*(k-1),3),lo)
    high=min(F(2*k,3),F(959))
    assert low<=high
    assert high-1+F('.01')-k*F('.68')<-1
    assert F('.68')*low**2 > F('.24')*k*(k-1)
    assert 2*((low-1)*low**2-v0)>F('.24')*k**2*(k-1)
    count+=1
print("closed k intervals checked",count)
for B in (lo,4,10,20,100,959):
    print(B, "strip start", float(1-F('.0035')/B), "exception exponent",float(1-F('.0069')/B))

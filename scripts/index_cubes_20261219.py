"""Finite checks for the cube recurrence and sampling exponents."""
from itertools import product, combinations
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

# For any old vertex set, summing over a new positive translation counts
# every pair in the same residue class with positive distance <= rT.
for word in product([False,True], repeat=8):
    E={i for i,take in enumerate(word) if take}
    for r in [1,2,3]:
        for T in [1,2,3,4]:
            translated=sum(sum(x+r*t in E for x in E) for t in range(1,T+1))
            pairs=sum((y-x)%r==0 and y-x<=r*T for x,y in combinations(sorted(E),2))
            assert pairs==translated
            if r*T<=8:
                assert translated>=Q(T*len(E)**2,4*8)-Q(len(E),2)

for n in range(1,30):
    a=Q('.25')
    b=Q('.73')/n
    assert a+n*b==Q('.98')
    assert a+Q('.01')+n*b<1
    assert a+Q('.01')+(n-1)*b<a+Q('.02')+(n-1)*b<1
print('Cube counts and sampling margins passed.')

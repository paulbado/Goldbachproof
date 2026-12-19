"""Exact margins for the growing common-pattern argument.
The small exhaustive test checks how the greedy subsequence is decoded.
"""
from fractions import Fraction as F
from itertools import combinations
from math import factorial

# gamma >= H_n - log(n+1). Thus exp(H_n) > (n+1)/.562 suffices.
n = 1000
harmonic = sum(F(1,j) for j in range(1,n+1))
assert sum(harmonic**j/factorial(j) for j in range(19))*F('.562') > n+1
x0, x1 = F('.005'), F('.96')
low_loss = F('1.06')*8*x0/(1-x0)**2
high_loss = F('1.06')/3*(1-x1)*2/(F('.54')*F('.46'))
for K in (F(5,3), F('1.96'), F(2)):
    R = K - F('.94')
    B = F('.20506') + F('.97')*(K-F(5,3))
    J = 5*R**2/9 - F('.02')*R
    margin = B - low_loss - F('.562')*J
    if K>=F('1.96'):
        margin -= high_loss
    print('K and margin', K, float(margin))
    assert margin>F('.005')
assert F('.0049')<x0 and F('.0049')+F('.034')<1-x1
assert F('.034')+F('.0049')<F('.039')<1-x1

def differences(seq):
    return {b-a for a,b in combinations(seq,2)}

def select(seq, banned):
    accepted = [0]
    for h in seq[1:]:
        avoid = banned | differences(accepted)
        if any(h-a in avoid for a in accepted):
            assert h in {a+b for a in accepted for b in avoid}
        else:
            accepted.append(h)
    return accepted

for offsets in combinations(range(2,30,2),6):
    for forbidden in [set(),{2,6},{8,14,18}]:
        result = select((0,)+offsets,forbidden)
        diffs = differences(result)
        assert not diffs.intersection(forbidden)
        assert len(diffs)==len(result)*(len(result)-1)//2
print('margins and finite selection checks passed')

# Additional small-cofactor bound in the review guide.
assert 512*((1-F('.000686'))**(-3)-(1-F('.00001'))**(-3)) < F('1.0398')

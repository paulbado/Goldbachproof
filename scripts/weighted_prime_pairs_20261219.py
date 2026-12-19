"""Rational constants and signed covering on a finite test mesh."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
if not __debug__:
    raise RuntimeError("Enable assertions")
alpha = F('1.4')
# log 2 = 2 atanh(1/3), with a geometric bound on the tail.
x = F(1,3)
log2 = 2*sum(x**j/j for j in range(1,16,2)) + 2*x**17/(17*(1-x*x))
assert (1-alpha*log2)/4 > F('.0073')
assert alpha/4 == F('.35')
assert alpha/F('1.2') == F(7,6)
assert F(1,2)-F(1,36) == F(17,36)
loss = 16*F('.000002')/F('.999998')+F('8.1')*F('.000001')
loss += F('.00002')*log2+2*F('.000001')
assert F('.0073')-loss > F('.0072')
print("Row fraction and deletion budget", float((1-alpha*log2)/4), float(loss))
# Scaled by 20, t>1/2. Include signs of g and nonzero w.
trials=0
for size in range(4):
    for t in combinations_with_replacement(range(11,21),size):
        for e in (0,1):
            for w in [0]+list(range(21,41)):
                if sum(t)+w+e>40:
                    continue
                g = sum(t)+w-20+e
                for b in range(size+1):
                    covered = int(size>=2 and b==0)
                    assert g-w <= b*g+covered*g+e
                    trials+=1
print("Signed covering cases",trials)

from fractions import Fraction as F
from math import factorial
L=10**12;t=F('.1');c=F('.071')
assert 7*c<F('.5') and 8*c>F('.5')
assert c+F(7,L)<F('.072')
def exp_upper(x,terms=12):
    s=sum((x**j/F(factorial(j)) for j in range(terms)),F(0))
    return s+x**terms/F(factorial(terms))/(1-x/F(terms+1))
assert exp_upper(F('.2'))<F('1.23')
assert exp_upper(F('.0072'))<F('1.01')
b1=t*F(924*28+1165,L)
b2=F('1.23')*F('.2')**8/factorial(8)
b3=F('1.01')*F('.0072')**8/factorial(8)
b4=7*t/L+12*t*t/L**2
assert b1+b2+b3+b4<F('2.8e-9')
print('uniform Laplace error',float(b1+b2+b3+b4),'terms',*[float(b) for b in [b1,b2,b3,b4]])
# Nonreduced labels: any q with gcd(q,N)>1 permits at most one prime label.
from math import gcd,isqrt
P=211;ps=[p for p in range(3,P+1,2) if all(p%d for d in range(2,isqrt(p)+1))]
k=0
for q in range(2,400):
    for N in range(-100,301):
        if gcd(q,N)>1:
            assert sum((p-N)%q==0 for p in ps)<=1
            k+=1
print('nonreduced finite checks',k)

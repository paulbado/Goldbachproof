"""Exact scalar certificates and finite checks of the completed marked remainder."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import exp, pi, sqrt
from cmath import exp as cexp

T=(F('.5001'),F('.53'))
V=(F('.15'),F('.165'))
K=F('1.667')
def lam(t): return max((14-K-10*t)/14,1-K/6-t/2)-F('.0005')
def de(t,v): return (6-7*t-3*v)/5-F('.003')

for t,v in product(T,V):
    assert (14-K-10*t)/14 > 1-K/6-t/2
    assert 3*v < t and de(t,v)<t
    assert v>2*lam(t)/7
    assert de(t,v)+v < F('.563')
    assert t+F(5,6)*de(t,v)+t/6+v/2==F('.9975')
    assert de(t,v)-lam(t)+v > F('.01314')
    assert F('2.04')<=lam(t)/v-1<=F('2.72')
    assert F('2.1575')<de(t,v)/v<F('2.72')
# Ratios are affine in 1/v at each fixed t, so extrema are at corners.
# Log(1.72)<.55 and lower bound on g'.
s=F('2.72'); x=F('.55')
assert 1+x+x*x/2+x**3/6 > F('1.72')
assert 2*(s/(s-1)-x)/s**2 > F('.25')
x=F('.1575')
assert 2*(x-x*x/2)/(2+x)>F('.13')
area=(T[1]-T[0])*(V[1]-V[0])
gain=area*F('.25')*F('.01314')/V[1]**3
lower=area*F('.13')/V[1]**2
assert gain>F('.00032') and lower>F('.0021')
print("Certified gain >",float(gain),"and patch lower >",float(lower))

def prime(n):
    return n>1 and all(n%d for d in range(2,int(sqrt(n))+1))
ps=[5,7,11,13,17]
tuples=list(product(ps,repeat=3))
m=Counter(sum((F(1,p) for p in a),F(0)) for a in tuples)
assert sum(r*r for r in m.values())==sum(n*n for n in Counter(tuple(sorted(a)) for a in tuples).values())
Jsum=0; nc=0
for q in filter(prime,range(19,54)):
    inv=lambda p:pow(p,-1,q)
    Z=Counter(sum(inv(p) for p in a)%q for a in tuples)
    J=sum(n*n for n in Z.values()); Jsum+=J
    def e(a): return cexp(2j*pi*(a%q)/q)
    assert abs(sum(abs(sum(e(x*inv(p)) for p in ps))**6 for x in range(q))/q-J)<1e-6
    for H in [17,57,133]:
        for d in [1,3,5,7,9,11,13,15]:
            M=(H//d+1)//2
            coeff=[sum(e(-h*j) for j in range(M))/q for h in range(q)]
            for h in range(1,q):
                assert abs(coeff[h]) <= 1/(2*min(h,q-h))+1e-10
            for a in [1,2,q-1]:
                actual=sum(1 for p in ps for j in range(M) if p*d*(2*j+1)%q==a)
                main=len(ps)*M/q
                var=sum(coeff[h]*e(-h*inv(2))*sum(e(h*a*inv(2)*inv(d)*inv(p)) for p in ps) for h in range(1,q))
                assert abs(actual-main-var)<1e-8
                nc+=1
print("Finite completed congruence identities:",nc,"; reciprocal energy sum:",Jsum)

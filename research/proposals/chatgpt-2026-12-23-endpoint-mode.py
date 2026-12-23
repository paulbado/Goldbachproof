"""Endpoint checks for the common zero determinant term."""
from random import Random
from math import gcd,sin,pi
from cmath import exp
R=Random(2312)
ok=bad=0
def sinc(t):
    return sin(pi*t)/(pi*t) if t else 1.
for i in range(1800):
    q=R.choice([53,67,101,157,211])
    D=2*R.randint(1,40)
    d=R.randint(1,43)
    P=q+R.randint(0,q)
    if gcd(d,D)>1:
        bad+=1
        continue
    n=R.randint(1,2*q)
    H=R.randint(2,12)
    def wt(u):
        return sum(exp(2j*pi*((n+j*D)*u%q)/q) for j in range(H))/H
    main=sum(sinc(P*u/q)**6*wt(u) for u in range(-q,q+1) if 2*abs(D*u)<q)
    raw=0
    for r in range(q):
        k=(d*r+q//2)%q-q//2
        y=(D*r+q//2)%q-q//2
        if D*k==d*y:
            assert k%d==0 and y==D*(k//d)
            raw+=wt(r)*sum(sinc(P*(l+k/q)/d)**6 for l in range(-60,61))
    assert abs(raw-main)<=1e-10+25*(d/P)**5
    ok+=1
print('coprime cases and omitted pairs',ok,bad)
# If the gcd restriction is dropped, there are fractional frequencies.
q,d,D,r=101,6,10,51
k=(r*d+q//2)%q-q//2
y=(r*D+q//2)%q-q//2
assert D*k==d*y and k%d!=0
print('counterexample',q,d,D,r,k,y)

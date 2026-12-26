"""Rational certificate for the Pouly/FA-F transfer and marked Richert bound.
External analytic results are hypotheses, not tested by this file."""
from fractions import Fraction as F

def log_unit(x):
    assert 1<=x<=2
    t=(x-1)/(x+1); p=t; a=F(0)
    for k in range(12):
        a+=2*p/(2*k+1); p*=t*t
    return a,a+2*p/(25*(1-t*t))
LOG2=log_unit(F(2))
def log_bounds(x):
    assert x>=1
    k=0
    while x>=2: x/=2; k+=1
    a,b=log_unit(x)
    return a+k*LOG2[0],b+k*LOG2[1]

SCALE=10**12
def down(x): return x.numerator*SCALE//x.denominator
def up(x): return -down(-x)
def linF_bounds(s,n=2000):
    # exp(-gamma) F(s), 3<=s<=5. log(1+x)/(2+x) increasing on [0,2].
    h=(s-3)/n; lo=hi=0
    for i in range(n):
        x=i*h; y=(i+1)*h
        lo+=down(log_bounds(1+x)[0]/(2+x))
        hi+=up(log_bounds(1+y)[1]/(2+y))
    return 2*(1+h*F(lo,SCALE))/s,2*(1+h*F(hi,SCALE))/s

def lam(t): return max((14-F('1.667')-10*t)/14,1-F('1.667')/6-t/2)-F('.0005')
def u(t):return 2*lam(t)/7
assert u(F('.5'))<F('.1496')
g35=linF_bounds(F('3.5'))
cells=[('.5001','.524','4.75','.034'),('.524','.547','4.5','.032'),('.547','.568','4.25','.029'),('.568','.585','4','.024')]
gain=F(0)
for row in cells:
    a,b,s,margin=map(F,row)
    for t in (a,b):
        # two-variable level from Pouly Th 9.1, k=2
        assert lam(t)==(14-F('1.667')-10*t)/14-F('.0005')
        assert 2-F('2.5')*t-F('.001')>s*u(t)
    diff=g35[0]-linF_bounds(s)[1]
    assert diff>margin
    gain+=(b-a)*margin/F('.1496')
    print("F difference >",float(diff),"on",float(a),float(b))
assert gain>F('.017')
assert F('3.098226')-gain < F('3.082')
assert F('3.082')-F('1.916')<F(7,6)
print("Certified upper-budget reduction >",float(gain))

# Richert lower bound at the worst corner of each strip.
z=F('.15'); w=F('.36')
rows=[('.5001','.505','.20','.245','.46'),('.505','.510','.20','.245','.19'),('.510','.515','.225','.245','.15')]
lower=F(0)
for row in rows:
    a,b,v,V,margin=map(F,row)
    D=2-3*b-F('.001')
    Dmax=2-3*a-F('.001')
    assert V<a/2 and v>z>u(a)
    assert 2*z<D<Dmax<4*z and w<D
    h=1-v; eta=3-h/w
    assert eta>0
    main=2/D*log_bounds(D/z-1)[0]
    inte=2/D*log_bounds(w/z)[1]+2*(1/D-1/w)*log_bounds((D-z)/(D-w))[0]
    val=main-inte/eta
    assert val>margin
    lower+=(b-a)*margin*log_bounds(V/v)[0]/3
    print("Richert coefficient >",float(val),"on",row)
assert lower>F('.00023')
print("Certified triple/semiprime correction >",float(lower))

# Small exact arithmetic: odd restriction identity and weighted support
from math import isqrt
def prime(n): return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
cases=0
for q in [31,37,41]:
    for a in range(1,q):
        for p in [5,7,11]:
            for d in [1,3,5,9]:
                P=447
                ct=lambda X,c:sum(1 for l in range(1,X+1) if l%(p*d)==0 and l%q==c)
                odd=sum(1 for l in range(1,P+1,2) if l%(p*d)==0 and l%q==a)
                assert odd==ct(P,a)-ct(P//2,a*pow(2,-1,q)%q)
                cases+=1
print("Odd restriction finite identities:",cases)

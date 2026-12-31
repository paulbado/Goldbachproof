from fractions import Fraction as F
from math import factorial, isqrt
from itertools import product

def logs(x,n=120):
    if x<1:
        a,b=logs(1/x,n);return -b,-a
    z=(x-1)/(x+1)
    l=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return l,l+2*z**(2*n+1)/(F(2*n+1)*(1-z*z))

# Use range reduction for 40 (the direct atanh series is slow).
def logrange(x):
    r=0
    while x>2:x/=2;r+=1
    lo,hi=logs(x);a,b=logs(F(2))
    return lo+r*a,hi+r*b
K0,K1,A=F(5,3),F('1.67'),F('.59413')
Z,U,W,T,lo=map(F,('.9241','.072','.147','.9991','.0004'))
b0,c0,c1=map(F,('.31','.2085','.213'))
g=min(W-U,T-Z)
assert g==F('.075')
assert 1-(K0-U-Z)/g<0 and F('.668')/g-c1/(3*A-K1)>0
base=b0-c0-2*logs(F('.5')/(F('.5')-lo))[1]-F('.001853')/g
mass=2*logs((F('.5')-lo)/(F('.5')-W))[1]
for r,l,claim in [(6,'.2','.0708'),(8,'.1','.0733'),(10,'.05','.0744'),(12,'.025','.0748')]:
    lam=F(l);x=logrange(1/lam)[0]
    err=1-lam*sum((x**j/factorial(j) for j in range(r)),F(0))
    lower=base-mass*err
    alpha=W*lam
    assert lower>F(claim)
    assert K0-1-6*alpha>0
    assert K1/2+(K1+W)/12<1 and T<1 and (K1+W)/2<1 and K0-W>1
    print(r, float(err), float(lower),float(alpha),float(6*alpha),float(1-6*alpha))
# Test exact canonical prefix with multiplicity and unique high q in qM.
ps=[]
for n in range(2,10001):
    if all(n%d for d in range(2,isqrt(n)+1)):ps.append(n)
for v in range(2,5001):
    t=v;f=[]
    for p in ps:
        if p*p>t:break
        while t%p==0:f.append(p);t//=p
    if t>1:f.append(t)
    f.sort(reverse=True)
    for r in (6,8,10,12):
        M=1
        for p in f[:r]:M*=p
        d=v//M
        assert M*d==v
        assert all(p<=f[r-1] for p in f[r:]) if len(f)>=r else d==1
print('19996 canonical prefix checks')

"""Run with Python and NumPy. The analytic interface (2) is an input."""
from fractions import Fraction as F
import numpy as np

assert F('9.6')*F('1.01')*F('.766') + 16/(6*F('.82')) < F('10.7')
for z,k,a,c in [('.01',76,'1.05','1.104'),('.005',151,'1.62','2.64'),
                ('.001',751,'2.09','4.374'),('.00005',15001,'2.20','4.845')]:
    z,a,c=map(F,(z,a,c))
    assert k*z>F(3,4)>=(k-1)*z
    for J in (F('.09255'),F('.114')):
        W=F('2.20')*J+F('.000679')-F('10.7')*z
        M=J+F('.000002')
        assert 2*a*W-a*a*M>c*M
    print('z, k, worst exponent',z,k,(F(3,4)-k*z)/(k-1))

# Repeated colors and cross-role prime collisions. Arbitrary positive reference
# weights, including low degrees. Zero isolated vertices are permitted.
rng=np.random.default_rng(23122026)
def le(x,y):
    assert x<=y+2e-9*max(1,abs(y)),(x,y)

def check(n,k):
    rows=[(i,j+n,int(rng.integers(5)),rng.uniform(.07,.875))
          for i in range(n) for j in range(i+1,n) if rng.random()<.81]
    if not rows: return 0
    size=2*n
    h=rng.uniform(.3,2,size)
    H=rng.uniform(.3,2,5)
    d=np.zeros(5)
    for i,j,m,w in rows: d[m]+=w
    C=np.zeros((5,size,size))
    for i,j,m,w in rows: C[m,i,j]=C[m,j,i]=w*d[m]/(H[m]*h[i]*h[j])
    A=C.sum(axis=0)
    D=(C@C).sum(axis=0)
    B=max((D@h)/h)
    le(B,np.max(C@h/h)*np.max(A@h/h))
    le(abs(h@A@h-2*np.sum(d*d/H)),1e-9)
    powers=[np.eye(size)]
    for _ in range(2*k): powers.append(powers[-1]@A)
    Z=np.trace(powers[-1])
    le((h@A@h/(h@h))**(2*k),Z)
    upper=B*np.trace(powers[-3])
    le(upper,B*np.trace(powers[2])**(1/(k-1))*Z**((k-2)/(k-1)))
    same=np.equal.outer(np.arange(size)%n,np.arange(size)%n)
    for a in range(2*k-1):
        loss=sum(np.trace(X@powers[a]@X@powers[2*k-2-a]) for X in C)
        le(loss,np.trace(D@powers[-3]))
        le(loss,upper)
    for l in range(1,2*k):
        le(np.sum((powers[l]*powers[-1-l].T)[same]),2*upper)
    return 1

print('weighted graph tests',sum(check(n,k) for n in range(4,12)
                                 for k in range(2,10) for _ in range(15)))

# Exhaustive small decorated C4 and C6. Each color has one original edge
# and two isolated candidate companions. One pair of candidates clashes.
from itertools import product
for k in (2,3):
    n=2*k
    E=[(i,(i+1)%n) for i in range(n)]
    choices=[[(i,j),(n+4*s,n+4*s+1),(n+4*s+2,n+4*s+3)]
             for s,(i,j) in enumerate(E)]
    choices[-1][-1]=(n+2,5*n-1)
    cnt=sum(len(set(range(n)).union(*fs))==3*n for fs in product(*choices))
    assert cnt==3*2**(n-2)
    print('fresh choices on cycle',n,cnt)

from math import factorial, prod
from itertools import combinations
for z,k,a,c in [('.01',751,'1.05','1.103'),('.005',1501,'1.62','2.64'),
                ('.001',7501,'2.09','4.372'),('.00005',150001,'2.20','4.843')]:
    z,a,c=map(F,(z,a,c))
    y=z/10
    assert k*y>F(3,4) and F('.15')*z*k>F('1.125')
    assert F(7,8)*2/((1-8*y)*factorial(8))<F('.000044')
    for J in (F('.09255'),F('.114')):
        W=F('2.20')*J+F('.000679')-F('10.7')*z-F('.000044')
        M=J+F('.000002')
        assert 2*a*W-a*a*M>c*M
# Exact integer weights in units of y/10, including extremal equality.
samples=[[10]*8,[8]*10,[10]*7+[2]*5]
samples.extend(rng.integers(1,11,size=(200,14)).tolist())
tested=0
for xs in samples:
    if sum(xs)>=80:
        assert sum(prod(s) for s in combinations(xs,8))>=10**8
        tested+=1
print('factorial moment checks',tested)

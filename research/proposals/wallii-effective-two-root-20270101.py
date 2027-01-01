from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
def log_upper(x,n=12):
    assert x>=1
    y=(x-1)/(x+1)
    return 2*(sum(y**(2*j+1)/Q(2*j+1) for j in range(n))+y**(2*n+1)/(Q(2*n+1)*(1-y*y)))
T=Q(99998,100000); U=Q(9,16); eta=Q(1,100000)
e=Q(1,10**24); err=Q(3,10**13); d=Q(1,3000)
for K,caps in [(Q(1667,1000),(Q(246,10**6),Q(397,10**6),Q(722,10**9))), (Q(42,25),(Q(297,10**6),Q(481,10**6),Q(767,10**9)))]:
    a=(1-K+T)/2-eta
    c=(1+Q(1,10**6))*2/a**2
    l=log_upper((K-T)/U)
    bounds=[c*((1-T+e)*l+err),c*((1-T+e)*(K-T-U+l)+err),c*((1-T+e)*d/(K-1-e-d)+err)]
    for b,cap in zip(bounds,caps): assert b+Q(1,10**20)<cap
    print("K",float(K),"finite bounds",*[float(b) for b in bounds])
count=0
for z in (1,2,3,5,9,15,21,30,50,80,120,200):
    ps=[p for p in range(2,z+1) if all(p%j for j in range(2,isqrt(p)+1))]
    def G(bad):
        a=[Q(0)]*(z+1); a[1]=Q(1)
        for p in ps:
            h=Q(1,p-1) if p==2 or p in bad else Q(2,p-2)
            for j in range(z//p,0,-1):
                a[j*p]+=a[j]*h
        return sum(a)
    base=G(set())
    for r in range(5):
        for bs in combinations([3,5,7,11,13,17,19],r):
            ratio=Q(1)
            for p in bs: ratio*=Q(p-2,p-1)
            assert G(set(bs))>=ratio*base
            count+=1
print(count,"exact normalized monotonicity instances")

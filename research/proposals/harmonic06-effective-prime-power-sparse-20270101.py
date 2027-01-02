from fractions import Fraction as F
from collections import defaultdict
from math import isqrt
from random import Random
from functools import reduce
# Exact arithmetic on explicit constants.
assert F(1)/(1-F('.51'))<3
assert F(1)/(1-F('.51'))**2<5
assert 3*F('1.01624')/(1-F('.51'))<7
assert 1+2*F('42.2')/F('.69')<125
assert 9*(5*12+3*12)+5*12==924
assert 9*(5*11+3*22)+5*11+20==1164
L=10**9
assert F(10,L**12)+F(5000,L**7)+F(4*24*16,L**15)+F(20*24*16,L**3)<F(1,L)
assert 4*60*7*2==3360
L=10**12
assert F(9*(924*28+1165),L)<F(1,2*10**6)
assert F(3780*24)/(F('.4')**4*L**3)<F(1,8*10**12)
print('explicit constants and threshold verified')

def primes(n):return [p for p in range(3,n+1,2) if all(p%d for d in range(2,isqrt(p)+1))]
def factor(n):
    d={};p=2
    while p*p<=n:
        while n%p==0:d[p]=d.get(p,0)+1;n//=p
        p+=1
    if n>1:d[n]=1
    return d
def mob(n):
    f=factor(n)
    return 0 if max(f.values(),default=0)>1 else (-1)**len(f)
def divs(d):return [e for e in range(1,d+1) if d%e==0]
rng=Random(2027010106);checks=0;collision_checks=0
for P in [101,257,1009]:
    ps=primes(P);m=len(ps);allowed={p for p in ps if p*p<=P}
    ds=[d for d in range(1,100) if set(factor(d))<=allowed and sum(factor(d).values())<=5]
    t={p:F(p.bit_length(),P.bit_length()) for p in allowed}
    td={d:reduce(lambda a,p:a*t[p]**factor(d)[p],factor(d),F(1)) for d in ds}
    w={d:td[d]*F(rng.randrange(-10,11),10) for d in ds}
    B=defaultdict(F)
    for d in ds:
        for e in divs(d):B[e]+=w[d]/F(d//e)
    for N in [1,3,9,27,P,P*P]+[rng.randrange(1,P*P+1) for _ in range(12)]:
        A={d:F(sum((N-p)%d==0 for p in ps),m) for d in ds}
        lhs=sum(w[d]*(A[d]-F(1,d)) for d in ds)
        rhs=sum(B[e]*sum(mob(e//q)*q*(A[q]-F(1,q)) for q in divs(e))/e for e in ds if e>1)
        assert lhs==rhs; checks+=1
    for delta in range(1,501):
        D=sum(td[d] for d in ds if delta%d==0)
        product=F(1)
        for p,v in factor(delta).items():
            if p in allowed:product*=(1+t[p])**v
        assert D<=product; collision_checks+=1
print('prime-power decompositions',checks,'multiset-divisor collision checks',collision_checks)

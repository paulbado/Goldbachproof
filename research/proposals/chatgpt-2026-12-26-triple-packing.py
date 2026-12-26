"""Rational interval certificate and packing stress tests. No third-party packages."""
from fractions import Fraction as F
from math import prod
from random import Random
from itertools import combinations,combinations_with_replacement
assert __debug__
h=F('.999999')
def logup(x):
    assert 1<=x<=3
    t=(x-1)/(x+1)
    return 2*sum(t**i/i for i in range(1,42,2))+2*t**43/(43*(1-t*t))
def certificate(k,basic,extended):
    v=k-h
    r=2*h-k
    a=k-F(4,3)+F('.00001')
    assert 0<r<a<F(1,2)<v<h
    assert v<2*a and k<5*a
    loss=F('.005541')+8/h*(1/(1+h-k)-1/(2-k))
    charge=(logup(1/(2*r))+2*logup(v/(1-v)))/3
    vertices=[(h/2,)*3,(k/3,)*3,(h/2,h/2,v),(r,v,v)]
    vol=(k-3*h/2)**3/9
    cap=vol/(2-k)*sum(1/prod(p) for p in vertices)
    A=1-loss-charge
    B=1-loss-logup(a/r)-cap
    assert A>F(basic) and B>F(extended)
    print(k, 'basic, triple, extended', *(float(x) for x in (A,cap,B)))
for k,a,b in [('1.667','.395','.951'),('1.67','.383','.930'),('1.69','.301','.789'),
              ('1.71','.215','.640'),('12/7','.196','.607'),('1.73','.125','.481')]:
    certificate(F(k),a,b)
eta=F('.099')
assert eta**5/prod(F('.666')-i*eta for i in range(5))<F('.000541')
# Integral partitions in units of 1/30. Use exact subset sums as oracle.
def parts(n,b):
    if not n:
        yield ()
    for a in range(min(n,b),0,-1):
        for r in parts(n-a,a):yield (a,)+r
def pack(v,H,K):
    bits=1
    for x in v:bits|=bits<<x
    return bool((bits>>(K-H)) & ((1<<(2*H-K+1))-1))
cases=failures=0
for K in (50,51):
    for v in parts(K,30):
        cases+=1
        if pack(v,30,K): continue
        failures+=1
        assert sum(60-K<x<K-30 for x in v)>=3
        if not any(60-K<x<=K-40 for x in v):
            assert v[1]+v[2]>30 and v[2]>K-40
print('partitions, unsplittable',cases,failures)
# Designed no-split configurations and random decompositions, scale 30000.
rng=Random(4241)
counts=[0]*7
for _ in range(40000):
    k=rng.randint(50000,51900)
    V=k-30000+1
    h0=k-V
    num=rng.randint(3,10)
    cuts=sorted(rng.sample(range(1,k),num-1))
    v=sorted([b-a for a,b in zip([0]+cuts,cuts+[k])],reverse=True)
    if v[0]>h0 or pack(v,h0,k):continue
    l=r=0
    for i,x in enumerate(v,1):
        l,r=sorted((l,r))
        if l+x>h0:break
        l+=x
    else:raise AssertionError
    assert i in (3,4,5)
    counts[i]+=1
    if i==3:
        assert sum(v[3:])<v[0]
    if i==4:
        assert sum(v[4:])+v[3]<v[0]
    if i==5:
        assert 3*(v[0]+sum(v[5:]))<4*V-k
# Pointwise test of the mixed effective length inequality at all breakpoints.
for a,b in combinations_with_replacement(range(1,101),2):
    for H in [0,2*a,2*b,300]:
        assert min(a,H-a)+min(b,H-b)+(b-a)<=H
assert not pack([10200]*5,29999,51000)
print('random failed indices',counts)

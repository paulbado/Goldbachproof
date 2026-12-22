"""Exact certificates for the cap-optimized abstract model; no arithmetic Goldbach claims."""
from fractions import Fraction as Q
from itertools import permutations,product
from collections import Counter
from math import factorial,prod

K=Q(5,3)
a=Q(2,3)
A=Q(13,3)
def log_bounds(y,n=12):
    assert y>=1
    z=(y-1)/(y+1)
    lo=2*sum((z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    hi=lo+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
    return lo,hi
def capacity_bounds(c):
    b=K-c
    l,u=log_bounds(b/a)
    l2,u2=log_bounds((A-3*a)/(A-3*b))
    return Q(23,13)*l+Q(36,13)*l2,Q(23,13)*u+Q(36,13)*u2
c0,c1=Q(8427,10000),Q(8428,10000)
l0,u0=capacity_bounds(c0)
l1,u1=capacity_bounds(c1)
assert l0>1>u1
print("capacity root bracket:",float(c0),float(c1),"capacities:",float(l0),float(u1))
assert (1+Q(20,3)*a)*(A-3*a)==Q(343,27)>12
assert (1+Q(20,3)*Q(5,6))*(A-3*Q(5,6))==Q(649,54)>12
T0=Q(22,25)
b0=K-T0
assert b0==Q(59,75) and b0-a==Q(3,25)
assert Q(20,3)*(b0-a)==Q(4,5)
assert (1-Q(4,5))/(1+Q(9,50))==Q(10,59)>Q(1,6)
assert Q(1,6)*Q(1,23)**2==Q(1,3174)
print("exact density and uniform deficit certificates pass")

def partitions(n,minpart=1):
    if not n:
        yield ()
    for k in range(minpart,n+1):
        for tail in partitions(n-k,k):
            yield (k,)+tail
gap_checks=0
for n in range(1,21):
    for parts in partitions(n):
        for j in range(31):
            v=a+(K-c0-a)*Q(j,30)
            m=K-v
            sizes=[m*Q(k,n) for k in parts]
            assert sum(sizes)+v==K and all(0<x<=1 for x in sizes+[v])
            assert sum(x>Q(1,2) for x in sizes)<=1
            s=sum((x for x in sizes if x<=Q(1,2)),Q(0))
            assert s<=Q(1,2) or s>=a
            gap_checks+=1
print("exact row-gap probes:",gap_checks)

def cycles(p):
    seen=set(); out=[]
    for i in range(len(p)):
        if i in seen: continue
        k=0
        while i not in seen:
            seen.add(i);k+=1;i=p[i]
        out.append(k)
    return out
tests=0
for n in range(1,8):
    for r in range(1,4):
        counts=Counter()
        for p in permutations(range(n)):
            counts.update(permutations(cycles(p),r))
        for h in product(range(1,n+1),repeat=r):
            assert Q(counts[h],factorial(n))==(Q(1,prod(h)) if sum(h)<=n else 0)
            tests+=1
print("exact ordered moment identities:",tests)

"""Exact rational certificates for the full-moment one-appendage obstruction."""
from fractions import Fraction as Q
from math import factorial,prod
from itertools import permutations,product
from collections import Counter
K=Q(5,3); M=K/2; A=Q(13,3)
c=Q(19091,25000)  # .76364
b=K-c
C=Q(76377,100000) # exclusion .76377
B=K-C
def log_bounds(y,n=12):
    assert y>=1
    z=(y-1)/(y+1)
    lo=sum((2*z**(2*j+1)/Q(2*j+1) for j in range(n)),Q(0))
    return lo,lo+2*z**(2*n+1)/(Q(2*n+1)*(1-z*z))
def F(t):return 12/(A-3*t)

# g0(t) = 18-9/t on [c,b]; exact normalization.
l,u=log_bounds(b/c)
Zlo=18*(b-c)-9*u
Zhi=18*(b-c)-9*l
assert Zlo>Q(10000595,10000000)>1
assert 2*c>1 and c>M-Q(1,10) and b<1
assert 18*c-9>0 and 18*b-9<12
# h0(t)+h0(u) = 18(t+u)-18 <= 12 for both on support.
assert 18*K-18==12

# F(t)-C0(t) >= F(left)-C0(right) for each interval.
# C0 increasing, and upper enclosure uses lower log endpoint.
margin=Q(100)
n=1000
for j in range(n):
    left=c+(b-c)*Q(j,n); right=c+(b-c)*Q(j+1,n)
    qlo,_=log_bounds((K-right)/c)
    C0hi=18*b-9-9*qlo
    margin=min(margin,F(left)-C0hi)
assert margin>Q(753,10000)
print('normalization interval',float(Zlo),float(Zhi))
print('certified F margin',float(margin))

# Uniform upper obstruction under F and AP2 by integration of deficiency.
# h(s) <= 12 everywhere, hence G(K-t) >= 1-12(t-C)/(K-t).
def lowcap(t):return F(t)-1+12*(t-C)/(K-t)
def diff(t):return 1/t-1/(K-t)
n=1000
loss=Q(0)
# Both factors nonnegative decreasing -> right Riemann lower bound.
for j in range(1,n+1):
    t=C+(M-C)*Q(j,n)
    loss+=max(Q(0),6-lowcap(t))*diff(t)*(M-C)/n
_,ell_hi=log_bounds(B/C)
cap_hi=6*ell_hi-loss
assert cap_hi<Q(9999,10000)
print('reflection capacity upper',float(cap_hi),'certified loss',float(loss))
# Exactly-two occupancy bound and C11 lower-tail envelope.
assert log_bounds(2*c)[0]>Q(423,1000)>Q(301,1000)
for j in range(501):
    x=Q(j,1002)
    assert x/(c-x)<=2*x/(Q(1,2)-x)
print('occupancy > .423; tail stress checks 501')

# Finite cycle partitions: check the gap and at most two large parts.
def parts(n,start=1):
    if n==0:
        yield ()
    for i in range(start,n+1):
        for r in parts(n-i,i):
            yield (i,)+r
count=0
for n in range(1,19):
    for p in parts(n):
        for j in range(21):
            v=c+(b-c)*Q(j,20); m=K-v
            xs=[m*Q(k,n) for k in p]+[v]
            assert sum(xs)==K and all(0<t<=1 for t in xs)
            assert sum(t>Q(1,2) for t in xs)<=2
            S=sum((t for t in xs if t<=Q(1,2)),Q(0))
            assert S<=Q(1,2) or S>=c
            count+=1
print('finite row witnesses',count)
def cycles(p):
    seen=set(); lengths=[]
    for i in range(len(p)):
        if i in seen:continue
        k=0
        while i not in seen:
            seen.add(i); k+=1; i=p[i]
        lengths.append(k)
    return lengths
checks=0
for n in range(1,8):
    for r in range(1,4):
        counts=Counter()
        for p in permutations(range(n)):
            counts.update(permutations(cycles(p),r))
        for h in product(range(1,n+1),repeat=r):
            assert Q(counts[h],factorial(n))==(Q(1,prod(h)) if sum(h)<=n else 0)
            checks+=1
print('exact factorial identities',checks)

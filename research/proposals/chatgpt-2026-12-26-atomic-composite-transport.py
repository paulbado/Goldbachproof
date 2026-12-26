"""Rational certificates, exact sampling marginals, and finite column repair checks.
The finite examples test the rounding mechanism, not asymptotic Goldbach."""
from fractions import Fraction as F
from math import prod
from collections import Counter
from random import Random
SCALE=10**12
def log_unit(x):
    assert 1<=x<=2
    t=(x-1)/(x+1); p=t; a=F(0)
    for k in range(10):
        a+=2*p/(2*k+1); p*=t*t
    return a,a+2*p/(21*(1-t*t))
LOG2=log_unit(F(2))
def log_bounds(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2; k+=1
    a,b=log_unit(x)
    return a+k*LOG2[0],b+k*LOG2[1]
def down(x):
    z=x*SCALE
    return z.numerator//z.denominator
def up(x): return -down(-x)
K=F(1667,1000); tau=F(1,100000)
def lam(t): return max((14-K-10*t)/14,1-K/6-t/2)-F(1,2000)
def alpha(t): return lam(t)+F(1,200)
def u(t): return 2*lam(t)/7
a,b=F(14,25),F(77,100); c=F(2,3); cross=4*K/9
assert a<c<cross<b
assert F(1,3)<alpha(b)<alpha(a)<F(1,2)
assert 8*11**2>31**2  # 2^(3/2)>31/11
assert (1-alpha(a))/a<F(92,100)
assert (1-alpha(cross))/cross<F(92,100)
assert LOG2[1]<F(694,1000)
assert 2*F(694,1000)*F(92,100)*F(31,20)<F(2)
assert 2*b<F(5,3)
def f(t): return 2/alpha(t)-2
N=4000
def cells(a,b):
    h=(b-a)/N
    for j in range(N):
        x=a+j*h
        yield x,x+h,h
prime=1-4*tau+F(sum(down(h*f(x)/3) for x,y,h in cells(a,b)),SCALE)
prime_upper=1+F(sum(up(h*f(y)/3) for x,y,h in cells(a,b)),SCALE)
assert prime_upper<F(241,200)
assert (F(7,6)-1)/(F(241,200)-1)>F(81,100)
def slot(start,end,base):
    return 2*log_bounds(base)[1]+F(sum(up(h*f(y)/(3*x)) for x,y,h in cells(start,end)),SCALE)
low=slot(a,c,F(4,3)); high=slot(c,b,F(3,2))
assert prime>F(120,100)>F(7,6)
assert low<F(73,100) and high<F(98,100)
print("full transport prime coefficient lower/upper",float(prime),float(prime_upper),"low/high slot probability uppers",float(low),float(high))
# Triple-label coefficient, with the selected-strip correction at mixing theta>=.81.
def b3_bound(v,upper,n=150):
    h=(1-3*v)/n; z=0
    for j in range(n):
        x=v+j*h;y=x+h
        if upper:
            z+=up(h*log_bounds((1-x-v)/v)[1]/(3*min(x*(1-x),y*(1-y))))
        else:
            den=F(1,4) if x<=F(1,2)<=y else max(x*(1-x),y*(1-y))
            z+=down(h*log_bounds((1-y-v)/v)[0]/(3*den))
    return F(z,SCALE)
h=F(1,300)
full=F(sum(up(h*b3_bound(u(F(1,2)+(j+1)*h),True)) for j in range(150)),SCALE)
h=(b-a)/150
strip=F(sum(down(h*b3_bound(u(a+j*h),False)) for j in range(150)),SCALE)
upper=2*(full-F(81,100)*strip/3)
assert upper < F(163,100) < F(194,100)
print("triple integral full upper",float(full),"strip lower",float(strip),"mixed composite coefficient upper",float(upper))

# Exact interval rounding: place disjoint intervals of lengths p_i in [0,k],
# choose U in [0,1), include iff one of U,U+1,... hits the interval.
def sample(v,k,U):
    assert sum(v.values())<=k and all(0<=p<=1 for p in v.values())
    s=F(0); out=set()
    for q,p in v.items():
        hits=sum(s<=U+j<s+p for j in range(k))
        assert hits<=1
        if hits:out.add(q)
        s+=p
    assert len(out)<=k
    return out
rng=Random(681)
for k in (1,2):
    checks=0
    for _ in range(300):
        v={j:F(rng.randrange(11),100) for j in range(20)}
        if sum(v.values())>k:continue
        cnt=Counter()
        for i in range(100):
            cnt.update(sample(v,k,F(2*i+1,200)))
        assert all(cnt[q]==100*p for q,p in v.items())
        checks+=1
    print("exact marginal checks, k",k,checks)

# A finite independently sampled table with safe prime products; arbitrary
# target column counts within the odd-label population, and empty-row repairs.
P=1009
N0=100002
small=[37,41,43,47,53,59,61,67,71,73,79,83,89,97] # <= P^(2/3)
large=[103,107,109,113,127,131,137,139,149,151,157,163,167,173,179]
middle=[47,53,61,71,83,97,103,113]
assert all(q**3<=P**2 for q in small)
assert all(q**6<=P**5 for q in middle)
labels=range(3,P+1,2)
table={}
for l in labels:
    U=F(rng.randrange(100),100)+F(1,200)
    V=F(rng.randrange(100),100)+F(1,200)
    if l%4==1:
        table[l]=sample({q:F(3,100) for q in small},1,U)|sample({q:F(4,100) for q in large},1,V)
    else:
        table[l]=sample({q:F(8,100) for q in middle},2,U)
def valid():
    assert all(len(qs)<=2 and prod(qs)**3<=P**5 for qs in table.values())
valid()
allq=sorted(set(small+large+middle))
target={q:sum((N0-l)%q==0 for l in labels) for q in allq}
empty=[l for l,qs in table.items() if not qs]
removed=added=0
for q in allq:
    rows=[l for l,qs in table.items() if q in qs]
    for l in rows[target[q]:]:
        table[l].remove(q);removed+=1
    for _ in range(max(0,target[q]-len(rows))):
        l=empty.pop(); assert not table[l]
        table[l].add(q); added+=1
valid()
assert all(sum(q in qs for qs in table.values())==target[q] for q in allq)
print("column repair exact",len(allq),"columns;",removed,"deletions,",added,"additions")

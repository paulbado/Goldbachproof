"""Exact certificate for the dominant two-largest mark event.
All arithmetic assertions are exact integers/Fractions. No LP and no float quadrature.
"""
from fractions import Fraction as F
from itertools import combinations
from math import floor
K0,K1=F(5,3),F(42,25)
L=F('.682')
U=F('.99')
b0=L-F('.5')
W0=F('.01')
lam=F('.1599')
eps=F('.015')
Q=4000 # mark-coordinate grid
SCALE=10**13

def log_bounds(z):
    assert z>=1
    h=(z-1)/(z+1)
    a=2*sum(h**(2*i+1)/F(2*i+1) for i in range(30))
    return a, a+2*h**61/(F(61)*(1-h*h))

def ceil(x):return -floor(-x)

def mass(a,b,disjoint_single=False):
    # Closed cells inside the sorted region, strict dominant and upper/lower group margins.
    # x in [i/Q,(i+1)/Q], y in [j/Q,(j+1)/Q].
    assert a>K1-F('.5')
    assert b>=a and b-F('.5')<U
    assert K0-b-W0 < F('.5')
    both=disjoint_single
    if both:assert a/2>=L
    # Check the larger grouped polynomial when we put both marks with q.
    assert min(b/2,b-L)+K0-b-W0 < U
    mins=ceil(Q*max(eps,b0/2,2*L-a if not both else 0))
    maxs=floor(Q*min(U-b/2 if not both else b0,F('.5')))-1
    y_min=ceil(Q*max(eps,L-a/2 if not both else 0))
    y_max=floor(Q*(U-L))-1
    min_sum=ceil(Q*b0)
    max_sum=floor(Q*(K0-b-W0))-2
    min_dom=floor(Q*(K1-a))+1
    num=0;cells=0
    for i in range(mins,maxs+1):
        # Integer constraints guarantee the entire cell is inside the event.
        # Lower bounds on x,y ensure grouping for both possible t regions.
        j0=max(y_min,min_sum-i,ceil(F(min_dom-i,2)))
        j1=min(y_max,i-1,max_sum-i)
        for j in range(j0,j1+1):
            assert i+j>=min_sum and i+2*j>=min_dom
            assert i+j<=max_sum and i>j
            num+=SCALE//((i+1)*(j+1))
            cells+=1
    return F(num,SCALE),cells

def compute(a,b,both):
    m,c=mass(a,b,both)
    # E_K(s)=2/(s+.5-K) decreasing in s, increasing in K.
    E=2/(b+F('.5')-K0)
    # D(s)=2/lambda log(2s-1)/s increasing for s<=1.414.
    D=2/lam*log_bounds(2*b-1)[1]/b
    assert E>D and m>0
    raw=(E-D)*m
    G=F(floor(raw*10000),10000)
    assert G>0
    return G,m,c

# Pure-value certificate: retain existing single mark event on >=1.364; replace
# earlier all-u double events by the dominating event. All old double gains are discarded.
edges=[F(x) for x in ('1.291','1.30','1.31','1.32','1.33','1.34','1.35','1.36','1.364','1.37','1.38','1.39','1.40','1.41','1.414')]
singles=list(map(F,['2.1701','1.7794','1.4378','1.1404','.8830','.7904']))
weighted=F(0);Bweighted=F(0)
for i,(a,b) in enumerate(zip(edges,edges[1:])):
    both=a>=F('1.364')
    G,m,c=compute(a,b,both)
    if both:
        Bweighted+=G*(b*b-a*a)/2
        G+=singles[i-8]
    weighted+=G*(b*b-a*a)/2
    print('I',a,b,'cells',c,'mass>=',float(m),'G>=',float(G))
print('I-domain weighted gain',weighted,float(weighted),'new B contribution',float(Bweighted))
assert weighted==F(7172264673,20000000000) and Bweighted==F('.049892131')

# Optional separate low-s slab (not claimed as net budget reduction)
low=[F(x) for x in ('1.181','1.19','1.2','1.21','1.22','1.23','1.24','1.25','1.26','1.27','1.28','1.29','1.291')]
lowgain=F(0)
for a,b in zip(low,low[1:]):
    G,m,c=compute(a,b,False)
    lowgain+=G*(b*b-a*a)/2
    print('low',a,b,'cells',c,'mass>=',float(m),'G>=',float(G))
print('separate low-s pure-BV gain',lowgain,float(lowgain))
assert lowgain==F(24901103903,20000000000)

# Independent finite consistency check of deterministic uniqueness: for every
# integer up to 20000, there is at most one unordered distinct-prime pair with
# residual below its smaller prime. There cannot be a prime > H elsewhere if
# largest mark <= H. This test is not needed for the proof.
primes=[[] for _ in range(20001)]
for p in range(2,20001):
    if not primes[p]:
        for n in range(p,20001,p):primes[n].append(p)
cnt=0
for v in range(1,20001):
    marks=[(p,q) for p,q in combinations(primes[v],2) if v//(p*q)<p]
    assert len(marks)<=1
    if marks:
        assert tuple(primes[v][-2:])==marks[0]
        cnt+=1
print('uniqueness test',cnt,'positive checks')

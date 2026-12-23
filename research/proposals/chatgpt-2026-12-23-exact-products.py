"""Exact interval certificate and finite congruence checks. Run without -O."""
from fractions import Fraction as F
from collections import Counter
from math import gcd
from random import Random
assert __debug__
# All exponents below use integer units 1/30000, except for the slope c/(2d).
D=30000
def log_hi(x):
    assert x>=1
    y=(x-1)/(x+1)
    # positive rational upper bound through y^7 and geometric remainder
    return 2*sum(y**j/j for j in (1,3,5,7))+2*y**9/(9*(1-y*y))
def cell(k,K,m,lo,hi):
    d=min(10,(k-D-2)//hi) if lo<11100 else 1
    assert d>=1 and hi*d<k-D
    r=m-hi
    a=(D+m)//2-3
    assert 2*a<D+m and a>0
    z=min(F(14970),F(2*D-K+m,2)-9,2*D-K+lo-F(lo,2*d)-15)
    V=3*D-3*K+2*k+3*r-18
    v=max(F(a),min(F(D),F(V-D//2,3)))
    w=max(F(a),min(F(D),(V-z)/3))
    if r<=D//2 or K-D-r+3>=a-D//2:
        w=v=F(a)
    assert a<=v<=w<=D
    if w>a:
        delta=K-D-r+3
        assert 0<delta<a-D//2 and r>D//2
        assert V-3*w>0
        assert min(V-3*w,D//2)>=60
        assert 3*delta<2*k-3*w-min(D//2,V-3*w)
        assert 3*delta<2*k-3*v-min(D//2,V-3*v)
        if v>a:assert V-3*v>=D//2
        if w>v:assert V-3*v<=D//2
    if w<D:
        assert 0<z<min(a,k-D,m)
        for c in [lo,hi]:
            loss=max(F(c,2*d),c+z+D-k)
            assert 2*z<2*D-K+m and z+K-c+loss<2*D and loss<=c
            if lo>=30:assert loss<c
    if K>=58500 and lo<30:
        assert w==D and r>21000
    avg=F(a,D)+4*(v-a)/D
    if w>v:avg+=F(2,3)*log_hi((V-3*v)/(V-3*w))
    if w<D:avg+=2*(D-w)/z
    return 1-avg*D/k
bands=[(1668,650),(1690,660),(1710,666),(1750,690),(1800,720),(1850,750),
       (1900,780),(1950,810),(2000,840),(2025,850),(2050,875),(2075,910),
       (2100,940),(2125,965),(2150,980),(2170,990)]
k=50000
total=0
for end,exp in bands:
    m=30*exp
    worst=1
    while k<30*end:
        K=min(k+30,30*end)
        for lo in range(0,11101,30):
            hi=lo+30 if lo<11100 else m
            try:cert=cell(k,K,m,lo,hi)
            except AssertionError:
                print('bad',k,K,m,lo,hi)
                raise
            worst=min(worst,cert)
            total+=1
        k=K
    print(end,exp,float(worst),flush=True)
    assert worst>F(6,1000)
print('cells',total)

# Verify enlarged residue square and its two classes independently.
from cmath import exp,pi
from math import isqrt,log
rng=Random(9502)
cases=diag=off=0
for i in range(75):
    U=rng.randint(4,17)
    n0=rng.randint(130,650)
    ns=rng.sample(range(n0,n0+80),20)+[2*n0,n0]
    terms=[(h*n,exp(2j*pi*rng.random())) for n in ns for h in range(1,9)]
    for b in range(U,2*U):
        raw=sum(abs(sum(w*exp(-2j*pi*((v*j)%b)/b) for v,w in terms))**2 for j in range(b))
        same=other=0j
        for v,w in terms:
            for u,y in terms:
                if (v-u)%b:continue
                if v==u:
                    same+=w*y.conjugate()
                    diag+=1
                else:
                    other+=w*y.conjugate()
                    off+=1
        assert abs(raw-b*(same+other))<1e-7
        cases+=1
print('complete squares',cases,'exact terms',diag,'other congruences',off)

# Search actual heights on both sides of the square boundary.
def primes(N):
    a=bytearray([1])*(N+1)
    a[:2]=bytes(2)
    for p in range(2,isqrt(N)+1):
        if a[p]:a[p*p::p]=bytes((N-p*p)//p+1)
    return [i for i in range(2,N+1) if a[i]]
tests=heights=0
results=[]
for P in [29,43,61,79,97,127,149,179,211,239]:
    start=int(P**(5/3))
    while start**3<P**5:start+=1
    top=int(P**2.17)+2
    pr=primes(top)
    labels=[q for q in pr if 2<q<=P]
    ok=bytearray(top+1)
    for q in pr:
        if q>P:ok[q::q]=bytes([1])*(top//q)
    counts=[]
    N=start+start%2
    for end,ex in bands:
        bound=P**end
        stop=int(P**(end/1000))
        while stop**1000>bound:stop-=1
        while (stop+1)**1000<=bound:stop+=1
        assert stop<=top
        while N<=stop:
            counts.append(sum(ok[N-l] for l in labels))
            N+=2
            heights+=1
        M=int(P**(ex/1000))
        while M**1000<P**ex:M+=1
        if M<=len(counts):
            tests+=1
            results.append((sum(sorted(counts)[:M])*log(P)/(M*P),P,end))
print('prefix tests',tests,'heights',heights,'minimum',min(results))

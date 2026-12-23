"""Independent finite checks of the AP3 parameter split and local sieve."""
from fractions import Fraction as R
from math import gcd, isqrt, log
from random import Random
from itertools import product, combinations
assert __debug__
rng=Random(230707)
# 8 int_0^(1/6) s²/(1+2s) ds, with log(4/3) bounded above
l=sum((-1)**(k-1)*R(1,k*3**k) for k in range(1,18))
cap=R(1,18)-R(1,3)+l
assert cap<R(9905,10**6)
assert R(2917,10000)-cap>R(2817,10000)
assert R(4,3)*R(1,6)**3==R(1,162)
print('triple upper, residual double lower',float(cap),float(R(2917,10000)-cap))
# Scales in integer units with d=1/1000. Test actual subset sums by bitset.
B=3000000
d=3000
K=B*5//3
v=2*B//3+6
slack=6
def parts(n):
    # Coarser units for efficient bitsets, with exact lengths
    marks=sorted(rng.sample(range(1,n),rng.choice([0,0,1,1,2,3,7])))
    return [b-a for a,b in zip([0]+marks,marks+[n])]
def can_split(a,total):
    b=1
    for x in a:b|=b<<x
    lo=(v+slack+999)//1000
    return bool((b>>lo)&((1<<(total-2*lo+1))-1))
counts=[0,0,0,0]
mx=-10**10
for _ in range(50000):
    p=sorted(rng.choices(range(1503,1992),k=3))
    if sum(p)>4997:continue
    sets=[parts(x) for x in p]
    a=sum(sets,[])
    b=5000-sum(p)
    for mode in (0,1):
        if can_split(a+[b]*mode,sum(p)+mode*b):
            counts[mode*2]+=1
            continue
        counts[mode*2+1]+=1
        giants=[]
        for i in range(3):
            anchor=p[1 if i==0 else 0]*1000
            U=(sum(p)+b*mode)*1000-v-slack-anchor
            gg=[x*1000 for x in sets[i] if x*1000>U]
            assert len(gg)==1
            giants.append(gg[0])
        x=K-sum(giants)
        if mode:
            assert x<min(giants) and 2*min(giants)>v+B//6-d//100
        else:
            assert min(giants)>B//3+19*d//10
            twice=2*(d//1000+v)-K+max(0,x-giants[-1])
            mx=max(mx,twice)
            assert twice<=-6*d
print('split and no split, without and with cofactor',counts,'largest small mixed upper exponent',mx/(2*B))
assert min(counts)>0
def prime(p): return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
local=0
for p in [2,3,5,7,11,13]:
    for N in range(p):
        for b in range(p):
            if N==b==0:continue
            good=sum(bool(x*y*z*(N-b*x*y*z)%p) for x,y,z in product(range(p),repeat=3))
            assert good==(p-1)**2*(p-2 if N*b else p-1)
            assert R(good,p**3)<=R(p-1,p)**(4 if N*b else 3)
            local+=1
print('local density checks',local)
# Search dense triple rows at critical heights by enumerating products,
# then compare to direct prime divisibility at the maximizer.
total=0
for P in [101,211,503,1009,2003,5003]:
    I=[p for p in range(3,P+1,2) if prime(p)]
    J=[p for p in I if p*p>P]
    N=int(P**(5/3))
    while N**3<P**5:N+=1
    N+=N%2
    stop=N+1000
    hits=[0]*500
    for i,q in enumerate(J):
        if q**3>stop:break
        for j in range(i+1,len(J)):
            r=J[j]
            if q*r*r>stop:break
            for z in J[j+1:]:
                w=q*r*z
                if w>stop:break
                for a in range(1,stop//w+1,2):
                    if a*w<N-P:continue
                    for ell in I:
                        n=a*w+ell
                        if n>=stop:break
                        if n>=N:hits[(n-N)//2]+=1
    n=N+2*hits.index(max(hits))
    assert sum(sum((n-l)%q==0 for q in J)==3 for l in I)==max(hits)
    total+=len(hits)
    print('P, maximizer, max triples, normalized',P,n,max(hits),max(hits)*log(P)/P)
print('total heights',total)

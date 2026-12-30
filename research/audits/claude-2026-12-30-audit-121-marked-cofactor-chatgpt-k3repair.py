from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from collections import Counter
from math import factorial
from bisect import bisect_left,bisect_right
K=F(5,3); c=F(5,24); a=K-F('1.414'); b=K-F('1.295')
half=F(1,2); bud=K-half
@lru_cache(None)
def logs(x):
    assert x>=1
    z=(x-1)/(x+1); n=8
    s=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return s,s+2*z**(2*n+1)/((2*n+1)*(1-z*z))
def ceil(x): return -(-x.numerator//x.denominator)
h=F('.002'); lo=F('.06'); hi=F('.15')
es=[lo+i*h for i in range(ceil((hi-lo)/h)+1)]; es[-1]=hi
cells=list(zip(es,es[1:]))
ws=[a+i*h for i in range(ceil((b-a)/h)+1)]; ws[-1]=b
acc=[0]*len(ws); n=0
for inds in combinations_with_replacement(range(len(cells)),3):
    ls=[cells[i][0] for i in inds]; hs=[cells[i][1] for i in inds]
    if sum(ls[1:])>c: continue
    tl=sum(ls); th=sum(hs); jl=ls[0]; jh=hs[0]
    if th<=c or tl>=b: continue
    th=min(th,c+jh,b)
    x=max(a,tl); B=min(b,th+jh)
    if x>=B: continue
    al=min(jl,b-th); beta=(half-tl)/2
    f=F(0) if al<=0 else (F(1) if beta<=al else 1/(1+logs(beta/al)[1]))
    A=2*logs((half-x)/(half-B))[1]; H=(K-x)*A
    loss=max(F(0),1-f/A,1-bud/H)
    if not loss: continue
    mass=loss
    for l,u in zip(ls,hs): mass*= (u-l)/l
    for v in Counter(inds).values(): mass/=factorial(v)
    i=max(0,bisect_right(ws,x)-1); j=min(len(ws)-1,bisect_left(ws,B))
    q=ceil(mass*10**10); acc[i]+=q; acc[j]-=q; n+=1
cur=0; mx=F(0)
for i in range(len(ws)-1):
    cur+=acc[i]; mx=max(mx,F(cur,10**10)*2/(half-ws[i+1]))
assert n==3203 and mx==F(21741057,336250000)<F('.065')
assert 2*logs(F(50,37))[1]*(1+logs(F(25,13))[1])<1
assert F('.06')/(half-c-F('.06'))<F('.26')
assert F('1.414')*2*logs(F(50,37))[1]<bud
assert F('1.414')*2*logs(F(16,11))[1]<bud
M4=2/(half-b)*logs(F(3,2))[1]**4/24
assert M4<F('.018')
A2=2*logs((half-a)/(half-c-F('.06')))[1]
F2=1/(1+logs(((half-c)/2)/((a-c)/3))[1])
assert A2<F2 and F('1.414')*A2<bud
assert F('7.65')-F('.065')-F('.018')>F('7.56')>F(125,17)>F(1000000,138159)

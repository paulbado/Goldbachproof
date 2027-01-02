from itertools import combinations
from collections import defaultdict
from math import isqrt

def prime_table(n):
 p=bytearray([1])*(n+1); p[:2]=b'\0\0'
 for i in range(2,isqrt(n)+1):
  if p[i]: p[i*i::i]=b'\0'*((n-i*i)//i+1)
 return p
count=0; targets=0; witness=None
for P in [503,1009,2003,5003,10007,20011,50021]:
 isp=prime_table(P)
 low=round(P**(5/3)); low+=low%2
 for N in range(low,low+20*max(2,P//100),2*max(2,P//100)):
  assert N> P
  rows=defaultdict(list)
  for r in range(max(3,(N-P+P-1)//P),P+1):
   if not isp[r]: continue
   for i in range(N%r,P+1,r):
    if i<3 or not isp[i]: continue
    a=(N-i)//r
    if 1<=a<=P: rows[a].append(r)
  pairs=defaultdict(list)
  for a,cols in rows.items():
   for rs in combinations(cols,2): pairs[rs].append(a)
  for (r,s),aa in pairs.items():
   for a,b in combinations(sorted(aa),2):
    d=b-a; e=s-r; labs=[N-a*r,N-a*s,N-b*r,N-b*s]
    H=max(labs)-min(labs)
    assert all(3<=i<=P and isp[i] for i in labs)
    assert labs[0]+labs[3]-labs[1]-labs[2]==-d*e
    assert d*e*(N-P)<=H*H
    assert b*b<=N or s*s<=N
    for forms in [[(1,0),(1,e),(-a,N),(-a,N-a*e),(-b,N),(-b,N-b*e)], [(-r,N),(-r,N-r*d),(-s,N),(-s,N-s*d)]]:
     assert all(x*v-y*u!=0 for (x,y),(u,v) in combinations(forms,2))
    count+=1
    if witness is None: witness=(P,N,a,b,r,s,labs)
  targets+=1
print('targets',targets, 'rectangles',count,'witness',witness)

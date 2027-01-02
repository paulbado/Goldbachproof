from math import isqrt
from bisect import bisect_left
from collections import defaultdict
from random import Random

def primes(n):
    a=bytearray(b'\1')*(n+1);a[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [i for i in range(2,n+1) if a[i]]
ps=primes(2000)
def allowed_max(v,P):
    return max((p for p in ps if p<P and v%p==0),default=0)
seen=defaultdict(set); checked=half=records=heights=rank_cases=tail=0
example=None
for P in [7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,73,89,101,127,199,307]:
    labels=[p for p in ps if 3<=p<P]; rng=Random(P)
    ns=list(range(P+1, min(3*P*P,2500),2)) if P<80 else [2*rng.randrange(P, P*P//2) for _ in range(80)]
    for N in ns:
        if N%2 or N<=P:continue
        heights+=1
        m=0; rcs=[]; good=True
        for i in labels:
            r=allowed_max(N-i,P)
            if r>m:
                m=r;rcs.append((i,r,(N-i)//r))
            if m<i:good=False
        if not good:continue
        rank_cases+=1
        for i,r,b in rcs:
            if 2*r<=P-3:continue
            records+=1
            if (r-i)*(b+2)<r+3:
                seen[(r,b)].add((i,N));tail+=1
            if i==3:continue
            q=labels[bisect_left(labels,i)-1]
            assert q*(b+2)+3<=N
            assert r+3<=(b+1)*(r-i)+(b+2)*(i-q)
            checked+=1
            if 2*(b+2)*(r-i)<=r+3:
                half+=1
                assert r+3<=2*(b+2)*(i-q) and r-i<=i-q
                example=example or (P,N,i,r,b,q)
assert all(len(w)==1 for w in seen.values())
scalar=0
for r in range(3,100):
  for b in range(1,30,2):
    for i in range(3,r+1):
      for q in range(3,i):
        if q*(b+2)+3>i+r*b:continue
        scalar+=1
        assert r+3<=(b+1)*(r-i)+(b+2)*(i-q)
        if 2*(b+2)*(r-i)<=r+3:
            assert r+3<=2*(b+2)*(i-q) and r-i<=i-q
print(dict(heights=heights,rank_cases=rank_cases,records=records,checked_owner_gaps=checked,half_tail=half,tail_records=tail,distinct_fibers=len(seen),scalar=scalar,example=example))

from sympy import primerange, factorint
from collections import Counter
C=Counter(); ex=None
for P in (11,17,23,31,47,71,101,149):
 I=list(primerange(3,P+1))
 for N in range(P+1,min(P*P,10000),2):
  C['heights']+=1; rec=[]; cap=1
  for i in I:
   v=max(factorint(N-i),default=1)
   if v>cap:
    cap=v
    if i<=v<P:rec.append((i,v,(N-i)//v))
  for a,(i,r,b) in enumerate(rec):
   C['records']+=1
   for k,s,c in rec[a+1:]:assert i<k and r<s and c+2<=b; C['order']+=1
   js=[j for j in I if j!=i and (N-j)%r==0]
   assert i+2*len(js)*r<=P
   for j in js:
    assert j>=i+2*r; C['shared']+=1
    if P<i+4*r:assert len(js)==1 and j==i+2*r and N-j==r*(b-2); C['exact']+=1
    for q in I:
     if not(r<q<=j and q<P and N-j<r*q):continue
     covers=[(k,s,c) for k,s,c in rec if k<=q<=s]
     if covers:
      assert all(i<k<j and c+2<=b for k,s,c in covers); C['third']+=1
      if ex is None:ex=(P,N,i,r,b,j,q,covers)
   if P<i+2*r:assert not js; C['private']+=1
print(C,ex)

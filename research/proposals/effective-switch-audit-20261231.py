from fractions import Fraction as Q
from math import gcd, isqrt
def primes(n):
 return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
ps=primes(100)
def g(d,N,v):
 w=Q(1)
 for p in ps:
  if d%p==0:
   if (d//p)%p==0 or N%p==0:return Q(0)
   w/=p-1 if v%p==0 else p-2
 assert d==1 or all(p<=100 for p in ps if d%p==0)
 return w
checks=0
for N in range(2,80,2):
 for v in (1,3,5,7,9,11):
  if gcd(N,v)>1:continue
  gvals=[Q(0)]+[g(d,N,v) for d in range(1,101)]
  full=[Q(0)]
  for z in range(1,101):full.append(full[-1]+gvals[z])
  for p in (3,5,7,11,13,17):
   if N*v%p==0:continue
   restricted=[Q(0)]
   for z in range(1,101):restricted.append(restricted[-1]+(gvals[z] if z%p else 0))
   for z in range(1,101):
    assert full[z]==restricted[z]+Q(1,p-2)*restricted[z//p]
    assert full[z]/restricted[z]<=1+Q(1,p-2)
    checks+=1
print("exact Selberg deletion identities checked:",checks)
# test exact arithmetic bounds for affected tuples and full product.
for P in (11,19,31,47,61):
 I=[p for p in ps if 3<=p<=P]
 H=[p for p in I if p*p>P]
 for N in range(P+1,P*P,2):
  if N%2:continue
  for e in (3,5,7):
   rows=[ell for ell in I if (N-ell)%e==0]
   pairs=sum(sum((N-ell)%(q*r)==0 for j,q in enumerate(H) for r in H[j+1:]) for ell in rows)
   assert pairs<=3*len(rows)
print("affected tuple multiplicity check passed")

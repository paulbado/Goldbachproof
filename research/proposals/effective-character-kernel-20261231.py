from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
def subsets(a):
    for j in range(len(a)+1):
        yield from combinations(a,j)
checks=0
for N in (2,6,10,14,30,42,70,210):
 for v in (1,3,5,7,9,11,15,21,25):
  if gcd(N,v)>1: continue
  for z in (3,5,8,12,20,35):
   primes=[p for p in range(3,z+1) if N%p and all(p%d for d in range(2,isqrt(p)+1))]
   alpha={p:Q(1,p if v%p==0 else p-1) for p in primes}
   g={p:a/(1-a) for p,a in alpha.items()}
   ds=[s for s in subsets(primes) if prod(s)<=z]
   G=sum(prod(g[p] for p in s) for s in ds)
   lam={}
   for s in ds:
    for t in subsets(s):
     d=prod(t)
     c=prod(-1/(1-alpha[p]) if p in t else g[p] for p in s)/G
     lam[d]=lam.get(d,Q(0))+c
   assert lam[1]==1
   assert all(abs(c)<=2**sum(d%p==0 for p in primes) for d,c in lam.items())
   qs={}
   for a,b in product(lam,repeat=2):
    k=lcm(a,b)
    qs[k]=qs.get(k,Q(0))+lam[a]*lam[b]*prod(alpha[p] for p in primes if k%p==0)
   assert sum(qs.values())==1/G
   for rr in subsets(primes):
    if len(rr)>3: continue
    r=prod(rr)
    actual=sum(c for k,c in qs.items() if k%r==0)
    diff=Q(0)
    for S in subsets(rr):
     excluded=set(rr)-set(S)
     moment=sum(c/prod(alpha[p] for p in rr if k%p==0)
                for k,c in qs.items() if all(k%p for p in excluded))
     assert moment>=0
     assert moment<=Q(1,G)*4**len(S)*prod((1+g[p])**2 for p in excluded)
     diff+=(-1)**(len(rr)-len(S))*moment
    assert actual==prod(alpha[p] for p in rr)*diff
    assert abs(actual)<=Q(1,G)*prod(alpha[p]*(4+(1+g[p])**2) for p in rr)
    assert abs(actual)<=Q(1,G)*prod(Q(12,p) for p in rr)
    checks+=1
print("Exact rational mixed coefficient and conditional moment checks:",checks)

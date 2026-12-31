from fractions import Fraction as Q
from math import gcd, log, isqrt, prod
from functools import lru_cache
def primes(n):return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
ps=primes(500)
@lru_cache(None)
def fac(n):
 f={}
 for p in ps:
  if n%p==0:
   k=0
   while n%p==0:k+=1;n//=p
   f[p]=k
  if n==1:return f
 assert n==1
 return f
def base(n):
 if n%2==0:return Q(0)
 return prod(Q(p-1,p-2) for p in fac(n))/Q(n)
def rn(n,N):
 if gcd(n,N)>1:return Q(0)
 return base(n)*prod(Q(p-1,p-2) for p in fac(N) if p>2)
def mass(d,N):
 f=fac(d)
 if d%2==0 or any(N%p for p in f):return Q(0)
 return prod(Q(1,p**f[p]) if p in f else Q(p-2,p-1) for p in fac(N) if p>2)
Ns=[2,6,10,30,42,210,2310,30030,510510,9699690,223092870,2*11*23*41]
checks=0
for N in Ns:
 for n in range(1,401):
  assert sum(mass(d,N)*rn(n//d,N) for d in range(1,n+1) if n%d==0)==base(n)
  checks+=1
print("Exact positive convolution identities",checks)
def g(p,N,v):
 if N%p==0:return Q(0)
 return Q(1,p-1 if v%p==0 else p-2)
def a(n,N,v):
 val=Q(1)
 for p,k in fac(n).items():
  gp=g(p,N,v)
  if k==1:val*=gp-Q(1,p)
  elif k==2:val*=-gp/p
  else:return Q(0)
 return val
def sg(n,N,v):
 f=fac(n)
 return Q(0) if any(k>1 for k in f.values()) else prod(g(p,N,v) for p in f)
checks2=0
for N in Ns[:8]:
 for v in (1,3,5,7,11,15,21,35,105):
  if gcd(N,v)>1:continue
  for p in ps:
   gp=g(p,N,v);a1=gp-Q(1,p);a2=-gp/p
   expected=-Q(1,p-1) if N%p==0 else -Q(1,p*(p-1)) if v%p==0 else Q(0)
   assert (a1+2*a2)/(1+a1+a2)==expected
   checks2+=1
  for n in range(1,201):
   assert sum(a(d,N,v)/Q(n//d) for d in range(1,n+1) if n%d==0)==sg(n,N,v)
   checks2+=1
print("Exact Selberg local derivatives and coefficient checks",checks2)
C2=prod(1-1/(p-1)**2 for p in primes(4000) if p>2)
worst=0
for N in Ns:
 E=sum(p*log(p)/(p-1)**2 for p in fac(N) if p>2)
 c=0.
 for y in range(1,401):
  c+=float(rn(y,N))*2*C2
  assert -9-.01<=c-log(y)<=4*E+36+.01
  worst=max(worst,abs(c-log(y)))
print("CDF numerical checks",len(Ns)*400,"max absolute discrepancy",worst)

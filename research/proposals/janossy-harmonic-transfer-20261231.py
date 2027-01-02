"""Diagnostics for distinct-value insertion and finite Janossy inversion.
All identities and margin checks below use exact integers and rational numbers.
They test finite harmonic reference measures, NOT asymptotic BV or Goldbach.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations,product
from math import comb,prod,lcm,gcd,factorial
from functools import lru_cache
import random

edges=list(map(Q,['.05','.10','.15','.20','.25','.30','.374','.40','.45','.49','.50']))
a,b=Q(379,1500),Q(223,600)
A=Q(1000,1161)
K0=Q(5,3); delta=Q(1,15000)
assert Q(86021,100000)+2*delta/(Q(1,2)-b-delta)<A
assert 2*delta/(Q(1,2)-b-delta)==Q(2,1924)
assert all((x*500).denominator==1 for x in edges)
assert K0+delta<Q(834,500)

def pats(w):
 out=[]
 def recurse(n,s):
  if len(n)==10:
   out.append(tuple(n));return
  u=edges[len(n)]
  for j in range(s//u+1):recurse(n+[j],s-j*u)
 recurse([],w)
 return set(out)
assert len(pats(K0))==34055 and pats(K0+delta)==pats(K0)
S=pats(b);assert len(S)==44
assert pats(b+delta)==S
print("exact height-strip residual",float(A-Q(86021,100000)-Q(2,1924)))

@lru_cache(None)
def primes(n):
 ps=[]
 p=2
 while p*p<=n:
  if n%p==0:
   ps.append(p)
   while n%p==0:n//=p
  p+=1
 if n>1:ps.append(n)
 return tuple(ps)

def g(p,N):return Q(-1) if N%p==0 else Q(1,p-2)
def F(v,N):
 return prod(Q(p-1,p-2) for p in primes(v) if p>2) if gcd(v,N)==1 else Q(0)
def conv(v,N):
 pp=primes(v)
 return sum(prod(g(p,N) for p in ss) for k in range(len(pp)+1) for ss in combinations(pp,k))
def mu(v,N):return F(v,N)/v # common factor S(N) cancels in exact identities

rng=random.Random(20261231)
for i in range(2000):
 N=2*rng.randrange(1,10**6)
 v=rng.randrange(1,10**5)
 assert F(v,N)==conv(v,N)
 # insertion inequality checked also when r contains any factor of d
 pp=[p for p in [3,5,7,11,13,17,19,23,29] if N%p]
 d=prod(rng.sample(pp,min(3,len(pp))))
 r=v if i%2 else v*d
 if gcd(r,N)==1:
  assert mu(r,N)/d<=mu(d*r,N)<=mu(r,N)/d*F(d,N)
print("2000 exact convolution and insertion diagnostics passed")

# Exact rational exponent comparison, avoiding rounding at bin endpoints.
def le_pow(x,P,t):
 return x**t.denominator<=P**t.numerator
def lt_pow(x,P,t):
 return x**t.denominator<P**t.numerator
def maxexp(P,t):
 lo,hi=1,2
 while le_pow(hi,P,t):lo,hi=hi,hi*2
 while hi-lo>1:
  md=(hi+lo)//2
  if le_pow(md,P,t):lo=md
  else:hi=md
 return lo
def count(v,P):
 n=[0]*10
 for p in primes(v):
  for i in range(10):
   if not lt_pow(p,P,edges[i]) and lt_pow(p,P,edges[i+1]):
    n[i]+=1
    break
 return tuple(n)

cases=0;rows=0
for P in (100003,10000019,1000000007):
 wpoints=[a+(b-a)*Q(j,15) for j in range(16)]
 lim=[maxexp(P,t) for t in wpoints]
 for N in (2,2*3*5*7*11*13,2*P):
  count_at={v:count(v,P) for v in range(lim[0]+1,lim[-1]+1)}
  for j in range(15):
   direct=defaultdict(Q);fact=defaultdict(Q)
   # half-open intervals (lim_j,lim_{j+1}], matched exactly by exponent bounds.
   for v in range(lim[j]+1,lim[j+1]+1):
    if gcd(v,N)>1:continue
    n=count_at[v];z=mu(v,N)
    assert n in S
    direct[n]+=z
    for k in product(*[range(x+1) for x in n]):
     fact[k]+=z*prod(comb(x,y) for x,y in zip(n,k))
    rows+=1
   for n in S:
    z=sum((-1)**(sum(k)-sum(n))*prod(comb(x,y) for x,y in zip(k,n))*q
          for k,q in fact.items() if all(x>=y for x,y in zip(k,n)))
    assert z==direct[n]
   assert sum(direct.values())==fact[(0,)*10]
   cases+=1
print(cases,"exact joint-bin inversion tests over",rows,"reference rows passed")

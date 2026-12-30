"""Exact arithmetic audit of strengthened PM hybrid transfer.
This checks the exponent margins and finite identities, not the large sieve itself."""
from fractions import Fraction as F
from itertools import product
from math import gcd
p=lambda x:max(0,x)
K0,K1=F(5,3),F('1.68')
S0,S1=F('1.397'),F('1.414')
U0,U1=F('.645'),F('.647')
a0,lam=F('.01'),F('.086')
eps=F(1,100000); delta=F(1,20000)
corners=list(product((K0,K1),(S0,S1),(U0,U1)))
def exponent(K,s,u,a,x=F(0),theta=None):
 h=K-1;w=K-s;t=s-u;H=(h if theta is None else theta)+2*a
 return (p(H-u)+p(H-2*u)+3*p(H-t)+p(H-3*(w-x)))/6-a-x
vv=[(exponent(K,s,u,a),K,s,u,a) for (K,s,u),a in product(corners,(a0,lam))]
mx=max(vv)
assert mx[0]==-F(1,3000),mx
# convex in K,s,u,a; monotone in theta; nonincreasing in x (slope <= -1/2)
assert mx[0]+eps<-F(3,10000)
# high frequency, small conductor: simple derivative and hybrid Cauchy
mm=min(3*(K-s)-(K-1)-a0-6*p((K-1-u)/2) for K,s,u in corners)
assert mm==F('.003')
Gmax=max(p((K-1-u)/2) for K,s,u in corners)
assert Gmax==F('.0175')
assert max(K-1-s/2+a0+eps for K,s,u in corners)<0
assert mm-7*eps-9*delta>F('.002')
wmin,wmax=min(K-s for K,s,u in corners),max(K-s for K,s,u in corners)
assert F('.55')-wmax>2*(Gmax+eps+delta)
assert wmin-Gmax-eps-delta-a0>2*(Gmax+eps+delta)
# low frequency, small conductor, x+a<.002; otherwise trivial.
assert max(F('.55')-u for K,s,u in corners)/2 < -a0
assert max(F('.55')-s/2+a0 for K,s,u in corners)<-a0
zmin=wmin-F('.002')
assert zmin-F('.002')-F('.15')>F('.09')
assert min(zmin-F('.002')-F('.42')/2,F('.15')/2)>F('.03')
assert 3*zmin-F('.55')-F('.002')>6*F('.003')
assert F('.42')-wmax>2*F('.003')
assert zmin-F('.002')>2*F('.003')
print('Hölder maximum',mx,'small-conductor margin',mm,'frequency tail',eps,'cap',2/lam)
# cap-26 and translated insertion; use smaller interior rectangles.
pmin=U0*(S0-U0);cap=2/lam
for a,b,al,be,f,xl,xh,yl,yh in [
 ('.501','.647','1.295','1.414','.875','.6451','.6469','1.3971','1.4139'),
 ('.501','.6454','1.291','1.4099','.866','.6451','.6453','1.3971','1.4098')]:
 a,b,al,be,f,xl,xh,yl,yh=map(F,(a,b,al,be,f,xl,xh,yl,yh))
 assert max(a,U0)<xl<xh<min(b,U1) and max(al,S0)<yl<yh<min(be,S1)
 den=f/((b-a)*(be-al));assert den*pmin>cap
 deficit=(xh-xl)*(yh-yl)*(den-cap/pmin)
 assert deficit>0
 print('insert min ratio',den*pmin,float(den*pmin),'gap',float(den*pmin-cap),'mass loss',deficit,float(deficit))
# Check principal main factor for small squarefree d, all N (incl nonreduced)
def factor(n):
 fac={};q=2
 while q*q<=n:
  while n%q==0:fac[q]=fac.get(q,0)+1;n//=q
  q+=1
 if n>1:fac[n]=fac.get(n,0)+1
 return fac
def mu(n):
 v=factor(n);return 0 if max(v.values(),default=0)>1 else (-1)**len(v)
def phi(n):
 for q in factor(n):n=n//q*(q-1)
 return n
count=0
for d in range(1,101):
 if not mu(d):continue
 for N in range(2,202,2):
  e=gcd(N,d);b=d//e
  assert gcd(e,b)==1 and gcd(b,N)==1
  assert sum(F(mu(c),c) for c in range(1,b+1) if b%c==0)/phi(b)==F(1,b)
  for v in range(1,2*d+1):
   g=(11*13*v-N)%d==0
   if gcd(11*13,d)==1:assert g==(v%e==0 and (11*13*(v//e)-N//e)%b==0)
   count+=1
print('finite modular checks',count)
# Signed finite Vaughan identity in exact formal prime logarithms.
from collections import defaultdict
def LN(n):return factor(n)
def Lambda(n):
 f=factor(n);return {next(iter(f)):1} if len(f)==1 else {}
def convadd(acc,coef,fac):
 for q,v in fac.items():acc[q]+=coef*v
cases=0
for P in (61,101,151):
 for N in (2*(P*P//14),2*(P*P//14)+2):
  primes=[q for q in range(2,N+1) if len(factor(q))==1 and next(iter(factor(q).values()))==1]
  A=[q for q in primes if P**.5<q<P**.68]
  B=[q for q in primes if P**.68<q<P**.88]
  H=sum(F(1,q*r) for q,r in product(A,B))
  W=[F(0)]+[sum((N-j)%(q*r)==0 for q,r in product(A,B))-H for j in range(1,P+1)]
  for U in (2,3,5):
   direct=defaultdict(F);terms=[defaultdict(F) for _ in range(4)]
   for j in range(1,P+1):
    convadd(direct,W[j],Lambda(j))
    if j<=U:convadd(terms[0],W[j],Lambda(j))
    for d in range(1,min(j,U)+1):
     if j%d:continue
     k=j//d
     convadd(terms[1],W[j]*mu(d),LN(k))
     for y in range(1,min(k,U)+1):
      if k%y==0:convadd(terms[2],-W[j]*mu(d),Lambda(y))
    for y in range(U+1,j+1):
     if j%y:continue
     x=j//y
     coeff=sum(mu(d) for d in range(U+1,x+1) if x%d==0)
     convadd(terms[3],W[j]*coeff,Lambda(y))
   assert all(direct[q]==sum(z[q] for z in terms) for q in set(direct).union(*map(set,terms)))
   cases+=1
print('finite Vaughan identities exact in prime logarithms',cases)

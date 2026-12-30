"""Exact rational certificate for a family of BV-legal forbidden-monomial squares.
A floating sparse least squares proposes polynomial coefficients; only the
outward rational Charlier-norm calculation certifies the upper bound.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement,product
from collections import Counter
from functools import lru_cache
from math import factorial,sqrt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
import sys
S=10**12;W=10**9
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def down(x):return F(floor(S*x),S)
def up(x):return F(ceil(S*x),S)
@lru_cache(None)
def rawlog(x,n=18):
 z=(x-1)/(x+1)
 lo=2*sum((z**(2*i+1)/F(2*i+1) for i in range(n)),F(0))
 return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
@lru_cache(None)
def logb(x):
 assert x>=1
 k=0
 while x>2:x/=2;k+=1
 l,u=rawlog(x);ll,uu=rawlog(F(2))
 return down(l+k*ll),up(u+k*uu)
def bins_of(R):
 # fine near threshold, coarser in long forbidden gap.
 es=[F(i,20) for i in range(2,21)]+[F(i,10) for i in range(11,21)]+[F(i,4) for i in range(9,17)]+[F(i,2) for i in range(9,21)]+[F(12),F(16)]
 es=sorted(set(x for x in es if x<R)|{R})
 return list(zip(es,es[1:]))
def cert(R,maxord=3):
 bins=bins_of(R);n=len(bins);ll=[logb(u/l) for l,u in bins]
 means=[float((l+u)/2) for l,u in ll]
 # include every allowed monomial of order up to maxord; restrict
 # degree>=3 to normalized exponents <=2 to limit size, but no such
 # restriction on degree 2.
 terms=[]
 for k in range(1,maxord+1):
  keys=range(n) if k<=2 else [i for i in range(n) if bins[i][1]<=2]
  for ids in combinations_with_replacement(keys,k):
   lo=sum(bins[i][0] for i in ids);hi=sum(bins[i][1] for i in ids)
   if lo<1 or hi>R:continue
   terms.append(tuple(sorted(Counter(ids).items())))
 rid={():0};cols=[];rows=[];data=[];expansions=[]
 @lru_cache(None)
 def weight(j):
  return prodflt([means[i]**v/factorial(v) for i,v in j])
 for col,c in enumerate(terms):
  entries=[]
  for js in product(*(range(v+1) for _,v in c)):
   j=tuple((i,r) for (i,v),r in zip(c,js) if r)
   rem=tuple((i,v-r) for (i,v),r in zip(c,js) if v>r)
   rr=rid.setdefault(j,len(rid));z=weight(rem)*sqrt(weight(j))
   entries.append((rr,rem))
   rows.append(rr);cols.append(col);data.append(z)
  expansions.append(entries)
 A=coo_matrix((data,(rows,cols)),shape=(len(rid),len(terms))).tocsc()
 div=np.sqrt(np.array(A.power(2).sum(axis=0)).ravel());assert np.min(div)>0
 A=A.multiply(1/div).tocsr();tar=np.zeros(len(rid));tar[0]=1
 res=lsmr(A,tar,atol=1e-10,btol=1e-10,maxiter=10000)
 trial=res[0]/div*W
 assert np.all(np.isfinite(trial)) and np.max(np.abs(trial))<2**62
 coef=np.rint(trial).astype(np.int64)
 # exact interval evaluation via orthogonal Poisson Charlier coefficients.
 # Every basis coefficient is 1_(j=0)-sum_i coef_i*product(lambda^a/a!).
 @lru_cache(None)
 def wi(j):
  a=b=F(1)
  for i,v in j:
   l,u=ll[i];a*=l**v/factorial(v);b*=u**v/factorial(v)
  return down(a),up(b)
 low=[0]*len(rid);high=[0]*len(rid);low[0]=high[0]=S
 for a,entries in zip(coef,expansions):
  if a==0:continue
  z=F(-int(a),W)
  for rr,j in entries:
   l,u=wi(j)
   a0,a1=(z*l,z*u) if z>=0 else (z*u,z*l)
   low[rr]+=floor(S*a0);high[rr]+=ceil(S*a1)
 total=0
 for j,rr in rid.items():
  m=max(abs(low[rr]),abs(high[rr]));u=wi(j)[1]
  total+=ceil(F(m*m,S)*u)
 bound=F(total,S)
 print('R',str(R),'terms',len(terms),'rows',len(rid),'iters',res[2],
       'float',res[3]**2,'cert',float(bound),flush=True)
 assert bound<=1
 return bound
def prodflt(xs):
 a=1.
 for x in xs:a*=x
 return a


K0,K1=F(5,3),F(42,25)
c=F(5,24);s0,s1=F('1.295'),F('1.414');H=F(1,2)
Rvals=[F(i,20) for i in range(21,41)]+[F(i,10) for i in range(21,31)]+[F(i,4) for i in range(13,17)]+[F(i) for i in [5,6,8,10]]
def run_table(maxord=3):
 # Always rebuild and verify; no unverified cache.
 return [(R,cert(R,maxord)) for R in Rvals]
def cells(a,b,step=F(1,20000)):
 while a<b:
  e=min(a+step,b);yield a,e;a=e
def expminus_lo(x):
 assert 0<=x<=F(1,2)
 return down(sum(((-x)**j/F(factorial(j)) for j in range(14)),F(0)))
def count_upper(R,table):
 if R<=1:return F(1)
 # Retain exact earlier forbidden-gap cap and forbidden-pair square.
 gl,gu=logb(R);ml,mu=logb(min(F(2),R));gl+=1;gu+=1
 ans=up(1/gl-ml**2/(gu**2*(mu**2+4*mu+2)))
 return min([ans]+[v for z,v in table if z<=R])
def integral(K,table):
 a,b=K-s1,K-s0;out=0
 for t,e in cells(c,b):
  x=max(a,t);R=(H-t)/(2*(b-t))
  u=min(2*logb((H-x)/(H-b))[1],count_upper(R,table))
  assert 0<=u<=1
  D=min(K-H,(K-H)*u+2*(H-x)*(1-expminus_lo(u/2)))
  assert 0<=D<=K-H
  out+=ceil(S*(e-t)*D/t)
 return F(out,S)
def smooth(K,theta):
 out=0
 for w,e in cells(K-s1,K-s0):
  v=2*(K-w)/(theta-e)*(1-logb(w/c)[0])
  out+=ceil(S*(e-w)*v)
 return F(out,S)
Q=6000000       # common exponent denominator, divisible by 3 and 1000
def ceildiv(a,b):return -(-a//b)
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def ix(x):
    n=F(x)*Q
    assert n.denominator==1
    return int(n)
def irawlog(x,n=14):
    assert 1<=x<=2
    z=(x-1)/(x+1)
    lo=2*sum((z**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
    return lo,lo+2*z**(2*n+1)/((2*n+1)*(1-z*z))
ln2=irawlog(F(2))
@lru_cache(None)
def log_bounds(x):
    assert x>=1
    k=0
    while x>2:x/=2;k+=1
    l,h=irawlog(x)
    return fl(S*(l+k*ln2[0])),ce(S*(h+k*ln2[1]))
# rho is decreasing on [0,3]. Right endpoint sum bounds J(z) above.
R=[S]*1001;J=0
for i in range(1001,3001):
    z=F(i,1000)
    l,h=log_bounds(z)
    if i>2000:
        lh=log_bounds(z-1)[1]
        J+=ce(F(lh,1000)/z)
    R.append(min(S,max(0,S-l+J)))
def rho_u(u,v):
    # u/v <=3. If u/v<=1 then exact value 1.
    if u<=v:return S
    i=1000*u//v
    assert i<=3000
    return R[i]
def icells(a,b,step):
    while a<b:
        h=min(a+step,b);yield a,h;a=h
k0,k1=ix(F(5,3)),ix(F(42,25))
si0,si1=ix('1.295'),ix('1.414')
ci0,ci1=ix('.13'),ix(F(5,24))
half=ix('.5')
tstep=ix('.00025'); sstep=ix('.00025')
def smooth_refined_cap(kl,kh,theta):
    # s is descending, w=K-s. All p-marked t<=ci1 have w>t.
    ss=list(icells(si0,si1,sstep))[::-1]
    bmax=kh-si0
    # very smooth portion: rho(w/ci0)
    un=0
    for l,h in ss:
        ru=rho_u(kl-h,ci0)
        # integral 2*s*rho/(theta-w) ds, all bounds outward
        un+=ceildiv(2*h*ru*(h-l),Q*(theta-kh+l))
    mid=0
    for tlo,thi in icells(ci0,ci1,tstep):
        alpha=min(bmax-tlo,thi);beta=F(half-thi,2)
        if alpha>=beta:f=S
        else:
            loglo=log_bounds(beta/alpha)[0]
            f=min(S,ceildiv(S*S,S+loglo))
        budget=f;weighted=0
        for l,h in ss:
            ru=rho_u(kl-h-thi,thi)
            cell=ceildiv(2*ru*(h-l),theta-kh+l)
            take=min(budget,cell)
            weighted+=ceildiv(h*take,Q)
            budget-=take
            if budget<=0:break
        weighted=min(weighted,ceildiv((kh-half)*S,Q))
        # dt/t upper bound, not just geometric area
        mid+=ceildiv(weighted*(thi-tlo),tlo)
    return mid,un

def refined_transfer(table):
 # Match each K cell rather than unrelated extrema.
 large=[integral(F(k0+(k1-k0)*(i+1)//20,Q),table) for i in range(20)]
 for theta in map(ix,['.645','.64','.637','.635']):
  mx=0
  for i in range(20):
   kl=k0+(k1-k0)*i//20;kh=k0+(k1-k0)*(i+1)//20
   mid,un=smooth_refined_cap(kl,kh,theta)
   big=large[i]
   mx=max(mx,F(mid+un,S)+big)
  print('REFINED conditional theta',float(F(theta,Q)),
        'upper',float(mx),flush=True)
  if theta==ix('.64'):assert mx<F('1.162') and mx<F(7,6)
def charlier_check():
 from math import comb
 from random import Random
 rng=Random(20261230)
 # Two independent formal Poisson variables, rational means.
 means=(F(3,7),F(5,11))
 keys=list(product(range(4),repeat=2))
 def wt(v):
  return means[0]**v[0]*means[1]**v[1]/(factorial(v[0])*factorial(v[1]))
 for _ in range(50):
  coefficients=[F(rng.randint(-5,5),rng.randint(1,12)) for _ in keys]
  # Factorial-product expectation via exact overlap count.
  direct=F(0)
  for c,a in zip(keys,coefficients):
   for d,b in zip(keys,coefficients):
    v=F(1)
    for i in (0,1):
     v*=sum((F(comb(c[i]+d[i]-r,c[i])*comb(c[i],r))
          *means[i]**(c[i]+d[i]-r)/factorial(c[i]+d[i]-r)
          for r in range(min(c[i],d[i])+1)),F(0))
    direct+=a*b*v
  orth=F(0)
  for j in keys:
   z=sum((a*wt(tuple(c[i]-j[i] for i in (0,1)))
          for c,a in zip(keys,coefficients) if all(c[i]>=j[i] for i in (0,1))),F(0))
   orth+=z*z*wt(j)
  assert direct==orth
 print('exact Charlier/overlap identity checks',50,flush=True)
def finite_check():
 from random import Random
 from sympy import nextprime, factorint
 from itertools import combinations
 rng=Random(2026123008);P=int(nextprime(10**8))
 hits=tests=0
 # Construct actual prime-labelled rows with a legal marked pair.
 for i in range(2000):
  ss=rng.uniform(1.298,1.411);K=rng.uniform(1.668,1.678)
  tt=rng.uniform(max(float(c)+.005,K-ss-.11),K-ss)
  q=int(nextprime(int(P**(ss/2)*rng.uniform(.8,.99))))
  r=int(nextprime(int(P**ss/q)));p=int(nextprime(int(P**tt)))
  u=max(1,2*int(P**(K-ss-tt)/2)+1)
  ell=int(nextprime(rng.randrange(100,1000000)));N=ell+p*u*q*r
  if not(N%2==0 and N**3>=P**5 and N**25<=P**42 and q*q>P and r*r>P and q!=r and max(q,r)<=P and ell<=P):continue
  if not((q*r)**200>=P**259 and (q*r)**500<=P**707 and p**24>P**5):continue
  n=N-ell;v=n//(q*r);assert p**2>v
  # All distinct other small factors of n must divide v/p.
  others=[int(j) for j in factorint(n) if j!=p and j*j<P]
  for k in (1,2,3):
   for js in combinations(others,k):
    d=1
    for j in js:d*=j
    assert (v//p)%d==0
    assert (p*d)**200*P**259<=N**200
    tests+=1
  hits+=1
 print('finite actual marked rows',hits,'small-prime subsets',tests,flush=True)
 assert hits>300 and tests>100
if __name__=='__main__':
 if len(sys.argv)>1:
  for r in sys.argv[1:]:cert(F(r))
 else:
  table=run_table()
  for K in (K0,K1):
   new=integral(K,table)
   print('K',str(K),'pair-square-only upper',float(integral(K,[])),
      'new polynomial upper',float(new),flush=True)
   assert new<({K0:F('.521'),K1:F('.58875')}[K])
  for theta in map(F,['.662','.655','.65','.645','.64','.635','.63']):
   assert 2-theta/(K1-s0)-logb((K1-s0)/c)[0]<0
   print('two-endpoint conditional theta',float(theta),
         'upper',float(integral(K1,table)+smooth(K0,theta)),flush=True)
  refined_transfer(table)
  charlier_check()
  finite_check()
